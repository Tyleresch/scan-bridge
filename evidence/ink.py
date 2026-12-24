"""Does an ink model read the letters in the new volumes?

  python evidence/ink.py picture pictures/letters.jpg
  python evidence/ink.py measure evidence/data/ink.json [PHerc0139 ...]
  python evidence/ink.py table evidence/data/ink.json

A public ink model reads the same stretch of a published segment three times: in the older volume, in the new volume with the
published numbers as they are, and in the new volume with the carried ones. The answer key is the team's own reading of a finer
scan of the same segment (2.2 to 2.4 micron), made with another model. "picture" does it for one line of text, "measure" for one
random place on every published segment that has such a key. Nothing was trained or tuned here.

The model is reader-v3 by domenicor046 (MIT), in the small version for ordinary processors by archie-fox (MIT). It is downloaded once.
Needs: pip install onnxruntime matplotlib
"""
import io
import json
import os
import re
import sys
import time
import zlib
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
import tifffile
from scipy.ndimage import map_coordinates, uniform_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from scan_bridge.carry import Transform, read_surface                          # noqa: E402
from scan_bridge.find import BUCKET, published_segments, volume_name           # noqa: E402
from scan_bridge.volume import Volume, fetch                                   # noqa: E402
from segments import normals, pairs                                            # noqa: E402

MODEL = ('https://huggingface.co/archie-fox/vesuvius-lite-onnx/resolve/main', 'reader-v3-int8.onnx')
DEEP, TILE, SIDE = 17, 256, 384           # layers and tile of the model; side of a random place, in voxels
# the line of text for the picture: scroll, segment, and first row, first column, rows and columns in voxels of the flat segment
LINE = ('PHerc0814', '20250925222237', 1100, 300, 768, 2048)
SHOWN = slice(50, 560)                    # rows of it that the picture shows


def layers(volume, P, step, y, x, h, w):
    """The volume on the surface, laid flat: 17 layers one voxel apart along the normal, h x w voxels from row y, column x."""
    N, out = normals(P), np.zeros((DEEP, h, w), np.uint8)
    for a in range(0, h, 128):
        for b in range(0, w, 128):
            c, d = min(a + 128, h), min(b + 128, w)
            R, C = np.meshgrid((np.arange(a, c) + y + .5) / step, (np.arange(b, d) + x + .5) / step, indexing='ij')
            S, M = (np.stack([map_coordinates(q[..., i], [R, C], order=1, mode='nearest') for i in range(3)], -1) for q in (P, N))
            M /= np.maximum(np.linalg.norm(M, axis=-1, keepdims=True), 1e-9)
            good = np.isfinite(S).all(-1) & np.isfinite(M).all(-1)
            if not good.any():
                continue
            Q = (S[good][None] + (np.arange(DEEP) - DEEP / 2)[:, None, None] * M[good][None])[..., ::-1]
            lo, hi = np.floor(Q.min((0, 1))).astype(int) - 1, np.ceil(Q.max((0, 1))).astype(int) + 2
            v = map_coordinates(volume.block(lo, hi).astype(np.float32), np.moveaxis(Q - lo, -1, 0), order=1)
            out[:, a:c, b:d][:, good] = np.clip(np.rint(v), 0, 255)
    return out


class Reader:
    """The ink model. Calling it with layers gives the probability of ink for every pixel."""

    def __init__(self, threads=None):
        import onnxruntime
        path = os.path.join(HERE, MODEL[1])
        if not os.path.exists(path):
            with open(path, 'wb') as f:
                f.write(fetch(*MODEL))
        o = onnxruntime.SessionOptions()
        if threads:
            o.intra_op_num_threads = threads
        self.run = onnxruntime.InferenceSession(path, o, providers=['CPUExecutionProvider'])

    def __call__(self, stack):
        """Tiles that overlap by half, each scaled to mean 0 and spread 1, blended with a bell-shaped weight."""
        name, (_, h, w) = self.run.get_inputs()[0].name, stack.shape
        weight = np.maximum(np.outer(np.hanning(TILE), np.hanning(TILE)), 1e-3).astype(np.float32)
        total, share = np.zeros((h, w), np.float32), np.zeros((h, w), np.float32)
        ys, xs = (sorted({*range(0, n - TILE + 1, TILE // 2), n - TILE}) for n in (h, w))
        for y in ys:
            for x in xs:
                a = stack[:, y:y + TILE, x:x + TILE].astype(np.float32)
                if a.max() > 0:
                    a = (a - a.mean()) / max(a.std(), 1e-6)
                    z = self.run.run(None, {name: a[None, None]})[0][0, 0]
                    total[y:y + TILE, x:x + TILE] += weight / (1 + np.exp(-z))
                    share[y:y + TILE, x:x + TILE] += weight
        return total / np.maximum(share, 1e-6)


class Key:
    """The team's reading of a scan of 2.2 to 2.4 micron, in the pixels of the flat segment at 9 micron."""

    def __init__(self, surface, shape):
        folder = surface.split('/mesh/')[0][len(BUCKET):] + '/ink-detection/'
        page = urlopen(f'{BUCKET}?list-type=2&prefix={quote(folder)}', timeout=60).read().decode()
        names = [n for n in re.findall(r'<Key>([^<]+)</Key>', page) if re.search(r'-2\.[234]\d*um-[^/]*\.tif$', n) and '/downsampled/' not in n]
        self.a = tifffile.imread(io.BytesIO(fetch(BUCKET, names[-1]))) if names else None
        self.shape = shape

    def at(self, y, x, h, w):
        k = [m / n for m, n in zip(self.a.shape, self.shape)]
        lo = [max(int(v * q) - 8, 0) for v, q in zip((y, x), k)]
        a = self.a[lo[0]:int((y + h) * k[0]) + 8, lo[1]:int((x + w) * k[1]) + 8].astype(np.float32) / 255
        at = np.meshgrid(*[(np.arange(n) + v + .5) * q - .5 - o for n, v, q, o in zip((h, w), (y, x), k, lo)], indexing='ij')
        return map_coordinates(uniform_filter(a, [round(q) for q in k]), at, order=1, mode='nearest')


def alike(a, b):
    """Correlation of two readings without their outermost 32 voxels, where the model sees only half of the picture."""
    a, b = (np.asarray(v, float)[32:-32, 32:-32].ravel() for v in (a, b))
    return float(np.corrcoef(a, b)[0, 1]) if a.std() > 1e-6 and b.std() > 1e-6 else 0.


def three(reader, volumes, transform, P, step, *place):
    """The readings in the older volume, in the new one with the same numbers, and in the new one with the carried segment."""
    new, old = volumes
    return [reader(layers(v, Q, step, *place)) for v, Q in ((old, P), (new, P), (new, transform.points(P)))]


def open_pair(sample, new, old):
    return [Volume(f'{BUCKET}{sample}/volumes/{volume_name(sample, s)}', 0) for s in (new, old)]


def picture(out):
    sample, segment, *place = LINE
    new, old = next(p[1:] for p in pairs() if p[0] == sample)
    surface = next(a for n, a in published_segments(sample, old).items() if segment in n)
    P, meta = read_surface(surface)
    step = 1 / meta['scale'][0]
    key = Key(surface, [n * step for n in P.shape[:2]]).at(*place)
    R = three(Reader(), open_pair(sample, new, old), Transform(sample, backward=True), P, step, *place)
    print('agreement with the key: older volume %.2f, new volume with the same numbers %.2f, carried %.2f' % tuple(alike(r, key) for r in R))
    draw(out, key, *R)


def draw(out, key, older, same, carried):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = ((key, 'black', "The answer key: the team's reading of the finer scan (2.4 µm)"), (older, 'black', f'Older volume (9.4 µm): agreement {alike(older, key):.2f}'),
            (carried, '#1c6fb8', f'New volume of 23 December through scan-bridge: agreement {alike(carried, key):.2f}'),
            (same, '#d1651a', f'New volume with the old numbers as they are: agreement {alike(same, key):.2f}'))
    h, w = key[SHOWN].shape
    fig, ax = plt.subplots(4, 1, figsize=(11, 4 * (11 * .98 * h / w + .36) + .05), dpi=130)
    fig.subplots_adjust(left=.01, right=.99, top=1 - .36 / fig.get_figheight(), bottom=.05 / fig.get_figheight(), hspace=.36 / (11 * .98 * h / w))
    for a, (r, color, title) in zip(ax, rows):
        a.imshow(r[SHOWN], cmap='gray', vmin=.15, vmax=.9, aspect='auto')
        a.set_title(title, fontsize=14, color=color, loc='left', pad=6)
        a.set_xticks([])
        a.set_yticks([])
        for s in a.spines.values():
            s.set_color(color)
            s.set_linewidth(2)
    mm = 1000 / 9.362
    ax[0].plot([w - 40 - 2 * mm, w - 40], [h - 30] * 2, color='white', lw=3)
    ax[0].text(w - 40 - mm, h - 42, '2 mm', color='white', fontsize=12, ha='center', va='bottom')
    fig.savefig(out, pil_kwargs=dict(quality=88))


def spot(P, step, key, rng):
    """A random place of the segment, SIDE x SIDE voxels without holes, where the key shows ink on at least 5% of it: row and column, or None."""
    k = int(np.ceil(SIDE / step)) + 1
    good = np.isfinite(P[..., 0])
    if good.shape[0] <= k or good.shape[1] <= k:
        return None
    s = np.pad(good.astype(int).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    whole = np.argwhere(s[k:, k:] - s[:-k, k:] - s[k:, :-k] + s[:-k, :-k] == k * k)
    for r, c in rng.permutation(whole)[:200]:
        y, x = int(np.ceil(r * step)), int(np.ceil(c * step))
        if (key.at(y, x, SIDE, SIDE) > .5).mean() >= .05:
            return y, x
    return None


def measure(out, wanted):
    rows, reader = [], Reader(int(os.environ.get('THREADS', 0)) or None)
    if os.path.exists(out):
        with open(out) as f:
            rows = json.load(f)
    done = {(r['sample'], r['segment']) for r in rows}
    for sample, new, old in pairs():
        if wanted and sample not in wanted:
            continue
        segments = published_segments(sample, old)
        if not segments:
            continue
        volumes, transform = open_pair(sample, new, old), Transform(sample, backward=True)
        for name, surface in segments.items():
            if (sample, name) in done:
                continue
            t, (P, meta) = time.time(), read_surface(surface)
            step = 1 / meta['scale'][0]
            key = Key(surface, [n * step for n in P.shape[:2]])
            if key.a is None:
                continue
            place = spot(P, step, key, np.random.default_rng([2026, zlib.crc32(name.encode())]))
            row = dict(sample=sample, segment=name, place=place)
            if place:
                answer = key.at(*place, SIDE, SIDE)
                R = three(reader, volumes, transform, P, step, *place, SIDE, SIDE)
                row.update({n: round(alike(r, answer), 4) for n, r in zip(('older', 'same', 'carried'), R)})
            rows.append(row)
            with open(out, 'w') as f:
                json.dump(rows, f, indent=0)
            print(row, f'{time.time() - t:.0f} s', flush=True)


def table(path):
    with open(path) as f:
        rows = json.load(f)
    seen = [r for r in rows if r['place']]
    middle = lambda q, n: np.median([r[n] for r in q])                         # noqa: E731
    print('| scroll | places | older volume | new volume, same numbers | new volume, carried |\n|---|---|---|---|---|')
    for s in dict.fromkeys(r['sample'] for r in seen):
        q = [r for r in seen if r['sample'] == s]
        print(f"| {s} | {len(q)} | {middle(q, 'older'):.2f} | {middle(q, 'same'):.2f} | **{middle(q, 'carried'):.2f}** |")
    print(f"\nall {len(seen)} places: {middle(seen, 'older'):.2f}, {middle(seen, 'same'):.2f}, {middle(seen, 'carried'):.2f}; carried better than the same numbers at {sum(r['carried'] > r['same'] for r in seen)}; "
          f"{len(rows) - len(seen)} segments without a whole place that has ink")


if __name__ == '__main__':
    if sys.argv[1] == 'picture':
        picture(sys.argv[2])
    elif sys.argv[1] == 'measure':
        measure(sys.argv[2], sys.argv[3:])
    else:
        table(sys.argv[2])
