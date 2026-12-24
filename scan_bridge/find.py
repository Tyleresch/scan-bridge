"""Transform between two volumes of the same scroll, from small blocks read from the open data bucket.

Finds the same 60 small blocks in both volumes (normalised cross-correlation, peak to a fraction of a voxel) and fits one
affine map from the first volume (moving, here the new one) to the second (fixed, here the old one). A coarse level first, then
full resolution. Reads about 0.2 GB and needs one processor core for one to two minutes.
The result is a transform.json in the form of the open data bucket: a 3 x 4 matrix for x, y, z in full-resolution voxels.
"""
import json
import os
import re
import time
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
from scipy import fft
from scipy.ndimage import binary_erosion

from .volume import Volume

BUCKET = 'https://vesuvius-challenge-open-data.s3.amazonaws.com/'
# level, blocks wanted, block size, search radius, all in voxels of that level
PLAN = ((3, 14, 48, 12), (0, 60, 56, 10))
LEAST = .35                                  # smallest correlation that counts as a match


def folders(prefix):
    """Names of the folders under a prefix of the bucket."""
    out, more = [], ''
    while True:
        page = urlopen(f'{BUCKET}?list-type=2&delimiter=/&prefix={quote(prefix)}{more}', timeout=60).read().decode()
        out += [p.split('/')[-2] for p in re.findall(r'<CommonPrefixes><Prefix>([^<]+)</Prefix>', page)]
        token = re.search(r'<NextContinuationToken>([^<]+)<', page)
        if not token:
            return out
        more = '&continuation-token=' + quote(token.group(1), safe='')


def volume_name(sample, number):
    """Folder of a volume in the bucket, the compressed form if there is one."""
    names = [n for n in folders(sample + '/volumes/') if n.startswith(number)]
    if not names:
        raise SystemExit(f'{sample} has no volume {number}')
    return sorted(names, key=lambda n: 'vcd3d' not in n)[0]


def published_segments(sample, scan):
    """Addresses of the published surfaces on a volume, one per segment; the version marked -t2 is preferred, because it is newer."""
    out = {}
    for segment in folders(sample + '/segments/'):
        found = [n for n in folders(f'{sample}/segments/{segment}/mesh/') if f'-on-{scan}-' in n and n.endswith('.tifxyz')]
        if found:
            out[segment] = f'{BUCKET}{sample}/segments/{segment}/mesh/{sorted(found, key=lambda n: "-t2" not in n)[0]}'
    return out


def locate(block, region):
    """Where the block lies in the larger region: offset (z, y, x) to a fraction of a voxel, and the correlation there."""
    T, R = block.astype(np.float32), region.astype(np.float32)
    t = T - T.mean()
    size = [fft.next_fast_len(n, real=True) for n in R.shape]
    fR, one = fft.rfftn(R, size), np.conj(fft.rfftn(np.ones(T.shape, np.float32), size))
    score = fft.irfftn(fR * np.conj(fft.rfftn(t, size)), size)
    s1, s2 = fft.irfftn(fR * one, size), fft.irfftn(fft.rfftn(R * R, size) * one, size)
    s = tuple(slice(0, a - b + 1) for a, b in zip(R.shape, T.shape))
    c = score[s] / np.sqrt((t * t).sum() * np.maximum(s2[s] - s1[s] ** 2 / T.size, T.size))
    p = np.unravel_index(np.argmax(c), c.shape)
    if any(i == 0 or i == n - 1 for i, n in zip(p, c.shape)):
        return None, 0.                      # the peak lies on the border: the search radius was too small here
    at = []
    for axis in range(3):
        q = [list(p), list(p)]
        q[0][axis] -= 1
        q[1][axis] += 1
        l, m, r = c[tuple(q[0])], c[p], c[tuple(q[1])]
        at.append(p[axis] + .5 * (l - r) / min(l - 2 * m + r, -1e-9))
    return np.array(at), float(c[p])


def fit_affine(P, Q, rounds=30):
    """Affine map Q = P A + b, points far off count little. Returns the 4 x 3 matrix and the residuals."""
    X, w = np.c_[P, np.ones(len(P))], np.ones(len(P))
    for _ in range(rounds):
        M = np.linalg.lstsq(X * w[:, None], Q * w[:, None], rcond=None)[0]
        r = np.linalg.norm(X @ M - Q, axis=1)
        w = np.sqrt(1 / (1 + (r / (2.5 * max(1.4826 * np.median(r), .05))) ** 2))
    return M, r


def match(new, old, level, count, size, reach, M, inside, rng):
    """Matched points of both volumes at one level, in full-resolution voxels (z, y, x)."""
    A, B, f, P, Q = Volume(new, level), Volume(old, level), 2 ** level, [], []
    for _ in range(6 * count):
        if len(P) == count:
            break
        # a block in the middle of one chunk of the new volume, so that only one chunk is read
        n = np.array(A.chunk)
        chunk = np.clip((inside[rng.integers(len(inside))] / f) // n, 0, np.array(A.shape) // n - 1).astype(int)
        lo = chunk * n + (n - size) // 2
        block = A.block(lo, lo + size)
        if (block == 0).mean() > .02 or block.std() < 6:
            continue
        p = (lo + size / 2) * f - .5         # centre of the block; voxel centres are whole numbers
        q = np.r_[p, 1] @ M
        start = np.round((q + .5) / f - size / 2).astype(int) - reach
        region = B.block(start, start + size + 2 * reach)
        if (region == 0).mean() > .3:
            continue
        d, score = locate(block, region)
        if score >= LEAST:
            P.append(p)
            Q.append((start + d + size / 2) * f - .5)
        A.mem.clear()
        B.mem.clear()
    return np.array(P), np.array(Q), A.bytes + B.bytes


def find(new, old, names=('', ''), seed=1, plan=PLAN, inside_level=5, say=print):
    """The transform between two volumes (folders or addresses with the levels 0, 1, ...), as a dictionary for transform.json."""
    t0, rng = time.time(), np.random.default_rng(seed)
    coarse = Volume(new, inside_level)
    solid = np.argwhere(binary_erosion(coarse.block((0, 0, 0), coarse.shape) > 60, iterations=2))
    lo, hi = np.percentile(solid[:, 0], [4, 96])
    inside = (solid[(solid[:, 0] > lo) & (solid[:, 0] < hi)] + .5) * 2 ** inside_level
    M, read = np.r_[np.eye(3), np.zeros((1, 3))], coarse.bytes
    for level, count, size, reach in plan:
        P, Q, n = match(new, old, level, count, size, reach, M, inside, rng)
        read += n
        if len(P) < 10:
            raise SystemExit(f'only {len(P)} blocks matched at level {level}')
        M, r = fit_affine(P, Q)
        say(f'level {level}, {len(P)} blocks, residual median {np.median(r):.2f} voxels, {time.time() - t0:.0f} s')
    return record(P, Q, names, read_mb=round(read / 1e6), seconds=round(time.time() - t0))


def record(P, Q, names, **more):
    """Fit on all matched points (z, y, x), quality on a third that a second fit does not see, in the team's file format."""
    M, r = fit_affine(P, Q)
    third = np.arange(len(P)) % 3 == 0
    H, _ = fit_affine(P[~third], Q[~third])
    held = np.linalg.norm(np.c_[P[third], np.ones(third.sum())] @ H - Q[third], axis=1)
    fit = dict(method='block-matching', model='affine', parameters=12, selection='forced', landmark_pairs=len(P),
               in_sample_rms=round(float(np.sqrt((r ** 2).mean())), 3), held_out_rms=round(float(np.sqrt((held ** 2).mean())), 3),
               held_out_pairs=int(third.sum()), held_out_median=round(float(np.median(held)), 3), held_out_90_percent=round(float(np.percentile(held, 90)), 3),
               apart_without_transform=round(float(np.median(np.linalg.norm(P - Q, axis=1))), 1), moving_volume=names[0], **more)
    return dict(schema_version='1.1.0', fixed_volume=names[1], transformation_matrix=M.T[::-1][:, [2, 1, 0, 3]].tolist(),
                fixed_landmarks=np.round(Q[:, ::-1], 3).tolist(), moving_landmarks=np.round(P[:, ::-1], 3).tolist(), fit=fit)


def find_public(sample, new, old, out, seed=1):
    """The transform between two volumes of the open data bucket, written to out/<sample>/<new>-to-<old>/transform.json."""
    names = [volume_name(sample, s) for s in (new, old)]
    a, b = (f'{BUCKET}{sample}/volumes/{n}' for n in names)
    t = find(a, b, names, seed, say=lambda s: print(f'{sample}: {s}', flush=True))
    d = os.path.join(out, sample, f'{new}-to-{old}')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'transform.json'), 'w') as f:
        json.dump(t, f, indent=1)
    f = t['fit']
    print(f"{sample}: {f['landmark_pairs']} blocks, error on held-out blocks {f['held_out_median']:.2f} voxels (median), {f['held_out_90_percent']:.2f} (90%)", flush=True)
    if f['held_out_median'] > 1:
        print(f'{sample}: WARNING, one affine map does not describe this pair well; the volumes are bent against each other', flush=True)
    return t
