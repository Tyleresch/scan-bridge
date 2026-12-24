"""Do the published segments of the older volumes lie on their sheets in the new volumes?

  python evidence/segments.py measure evidence/data/segments.json [PHerc0139 ...]
  python evidence/segments.py table evidence/data/segments.json

For every published segment on the older volume of a pair: random points of the segment, around each a block of 48 x 48 x 48 voxels
of the older volume. The block is searched in the new one. Where it is found is where the segment should be. Compared with
that are the published coordinates, used as they are ("before"), and the carried ones ("after").
None of these places was used to compute the transforms.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from scan_bridge.carry import Transform, read_surface                                  # noqa: E402
from scan_bridge.find import BUCKET, LEAST, locate, published_segments, volume_name   # noqa: E402
from scan_bridge.volume import Volume                                                  # noqa: E402

SIZE, REACH, PLACES = 48, 10, 400


def pairs():
    with open(os.path.join(HERE, '..', 'pairs.txt')) as f:
        return [line.split()[:3] for line in f if line.strip() and not line.startswith('#')]


def normals(P):
    """Unit normals of a grid of points (rows, columns, 3); NaN beside missing points."""
    n = np.cross(np.gradient(P, axis=0), np.gradient(P, axis=1))
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


def alike(a, b):
    """Correlation of two blocks of the same shape, 0 if one of them is empty."""
    a, b = a.astype(float) - a.mean(), b.astype(float) - b.mean()
    return float((a * b).sum() / np.sqrt(max((a * a).sum() * (b * b).sum(), 1e-9))) if a.std() > 3 and b.std() > 3 else 0.


def measure(sample, new, old, t, say=print):
    names = {s: volume_name(sample, s) for s in (new, old)}
    A, B = (Volume(f'{BUCKET}{sample}/volumes/{names[s]}', 0) for s in (new, old))
    segments = published_segments(sample, old)
    if not segments:
        return None
    rng, rows, t0 = np.random.default_rng(int(sample[5:9])), [], time.time()
    each = max(8, -(-PLACES // len(segments)))
    for name, address in segments.items():
        P, meta = read_surface(address)
        N = normals(P)
        cells = np.argwhere(np.isfinite(N).all(-1))
        tried = 0
        if len(cells) == 0:
            continue
        for i in rng.permutation(len(cells))[:each]:
            tried += 1
            p, n = P[tuple(cells[i])], N[tuple(cells[i])]
            q = t.points(p)
            lo = np.round(p[::-1] - SIZE / 2 + .5).astype(int)                # block of the older volume, z y x
            old_block = B.block(lo, lo + SIZE)
            if old_block.std() < 6 or (old_block == 0).mean() > .1:
                continue                                                      # nothing to recognise here
            shift = q - p                                                     # what the transform does here
            to = lo + np.round(shift[::-1]).astype(int)                       # the same block, carried
            a, b = np.minimum(lo, to - REACH), np.maximum(lo, to - REACH) + SIZE + 2 * REACH
            box = A.block(a, b)
            cut = lambda s, k: box[tuple(slice(i - j, i - j + k) for i, j in zip(s, a))]
            at, score = locate(old_block, cut(to - REACH, SIZE + 2 * REACH))
            row = dict(segment=name, point=np.round(p, 1).tolist(), before_like=round(alike(old_block, cut(lo, SIZE)), 3), after_like=round(alike(old_block, cut(to, SIZE)), 3), score=round(score, 3))
            if score >= LEAST:
                found = p + (to - REACH + at - lo)[::-1]                      # where this piece of papyrus lies in the new volume
                before, after = found - p, found - q
                row.update(before=round(float(np.linalg.norm(before)), 2), after=round(float(np.linalg.norm(after)), 2),
                           before_off_sheet=round(float(abs(before @ n)), 2), after_off_sheet=round(float(abs(after @ n)), 2))
            rows.append(row)
            A.mem.clear()
            B.mem.clear()
        say(f'{sample} {name}: {tried} places, {time.time() - t0:.0f} s, {(A.bytes + B.bytes) / 1e6:.0f} MB', flush=True)
    return dict(new=new, old=old, voxel_um=float(names[old].split('-')[1][:-2]), segments=len(segments), places=rows)


def main():
    what, path, samples = sys.argv[1], sys.argv[2], sys.argv[3:]
    result = json.load(open(path)) if os.path.exists(path) else {}
    if what == 'measure':
        for sample, new, old in pairs():
            if sample in result or (samples and sample not in samples):
                continue
            t = Transform(os.path.join(HERE, '..', 'transforms', sample, f'{new}-to-{old}', 'transform.json'), backward=True)
            r = measure(sample, new, old, t)
            if r:
                result[sample] = r
                with open(path, 'w') as f:
                    json.dump(result, f, separators=(',', ':'))
    print('| scroll | segments | places | same piece found | off its sheet before, median | after, median | after, 90% | picture alike before | after |\n|---|---|---|---|---|---|---|---|---|')
    for sample, r in result.items():
        rows = r['places']
        hit = [p for p in rows if 'after' in p]
        b, a = (np.array([p[k] for p in hit]) * r['voxel_um'] for k in ('before_off_sheet', 'after_off_sheet'))
        print(f"| {sample} | {r['segments']} | {len(rows)} | {len(hit) / len(rows):.1%} | {np.median(b):.0f} µm | {np.median(a):.1f} µm | {np.percentile(a, 90):.0f} µm | {np.median([p['before_like'] for p in rows]):.2f} | {np.median([p['after_like'] for p in rows]):.2f} |")


if __name__ == '__main__':
    main()
