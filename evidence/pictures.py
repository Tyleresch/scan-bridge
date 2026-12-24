"""Side by side: the older volume with a published segment, the new volume with the same numbers, the new volume with the carried segment.

  python evidence/pictures.py pictures/before_after.jpg [seed] [PHerc0139 ...]

One place per scroll, drawn at random from all published segments on its older volume; places where the segment does not lie on
papyrus in the older volume (margins, holes) are drawn again. Left: horizontal cross-sections, the segment as dots.
Right: the volume on the surface of the segment itself, laid flat (mean of 5 voxels in depth). Only fibres and layers are shown.
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                                # noqa: E402
import numpy as np                                                             # noqa: E402
from scipy.ndimage import map_coordinates                                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from scan_bridge.carry import Transform, read_surface                          # noqa: E402
from scan_bridge.find import BUCKET, published_segments, volume_name           # noqa: E402
from scan_bridge.volume import Volume                                          # noqa: E402
from segments import normals, pairs                                            # noqa: E402

HALF, FLAT = 90, 90                       # half width of a cross-section and of a flat view, in voxels


def crossing(P, z, r, c, step):
    """x, y where the edges of the grid cross the height z, near the grid point r, c, on a grid four times as fine."""
    k = np.arange(-1.6 * HALF, 1.6 * HALF, step / 4) / step
    R, C = np.meshgrid(r + k, c + k, indexing='ij')
    P = np.stack([map_coordinates(P[..., i], [R, C], order=1, cval=np.nan) for i in range(3)], -1)
    out = []
    for a, b in ((P[:-1], P[1:]), (P[:, :-1], P[:, 1:])):
        za, zb = a[..., 2] - z, b[..., 2] - z
        g = (za * zb <= 0) & (za != zb)
        w = (za[g] / (za[g] - zb[g]))[:, None]
        out.append(a[g][:, :2] * (1 - w) + b[g][:, :2] * w)
    return np.concatenate(out)


def fine(P, r, c, step):
    """Points of the segment one voxel apart around the grid point r, c, bilinear."""
    k = np.arange(-FLAT, FLAT + 1) / step
    R, C = np.meshgrid(r + k, c + k, indexing='ij')
    return np.stack([map_coordinates(P[..., i], [R, C], order=1, cval=np.nan) for i in range(3)], -1)


def flat(volume, S, N):
    """The volume at the points S, mean over 5 voxels along the normals N."""
    lo = np.floor(np.nanmin(S, (0, 1))[::-1]).astype(int) - 6
    hi = np.ceil(np.nanmax(S, (0, 1))[::-1]).astype(int) + 7
    box = volume.block(lo, hi).astype(np.float32)
    return np.mean([map_coordinates(box, np.moveaxis((S + d * N)[..., ::-1] - lo, -1, 0), order=1) for d in range(-2, 3)], 0)


def place(sample, old, rng, volume):
    """A random grid point of a random segment that has room for a flat view and lies on papyrus in the older volume."""
    addresses = list(published_segments(sample, old).values())
    for i in rng.permutation(len(addresses)):
        P, meta = read_surface(addresses[i])
        step = 1 / meta['scale'][0]
        k = int(np.ceil(FLAT / step)) + 1
        good = np.isfinite(P[..., 0])
        inner = [(r, c) for r, c in np.argwhere(good) if r >= k and c >= k and r + k < good.shape[0] and c + k < good.shape[1] and good[r - k:r + k + 1, c - k:c + k + 1].all()]
        for j in rng.permutation(len(inner))[:5]:
            r, c = inner[j]
            S = fine(P, r, c, step)
            if (flat(volume, S, normals(S)) > 50).mean() > .95:
                return addresses[i], P, step, r, c
    raise SystemExit(f'{sample}: no segment is large enough')


def main():
    out, seed, wanted = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2026, sys.argv[3:] or ['PHerc0009B', 'PHerc0139', 'PHerc0211', 'PHerc0343', 'PHerc0343P', 'PHerc0814', 'PHerc1447']
    rows = [p for p in pairs() if p[0] in wanted]
    fig, ax = plt.subplots(len(rows), 6, figsize=(18, 3.12 * len(rows)), dpi=110, squeeze=False, gridspec_kw=dict(wspace=.03, hspace=.03))
    for i, (a, (sample, new, old)) in enumerate(zip(ax, rows)):
        rng = np.random.default_rng([seed, int(sample[5:9])])
        A, B = (Volume(f'{BUCKET}{sample}/volumes/{volume_name(sample, s)}', 0) for s in (new, old))
        address, P, step, r, c = place(sample, old, rng, B)
        t = Transform(os.path.join(HERE, '..', 'transforms', sample, f'{new}-to-{old}', 'transform.json'), backward=True)
        Q = t.points(P)
        S, Sq = fine(P, r, c, step), fine(Q, r, c, step)
        views = ((B, P, S, 'older volume,\nas published'), (A, P, S, 'new volume,\nsame numbers'), (A, Q, Sq, 'new volume,\ncarried'))
        for j, (volume, G, F, title) in enumerate(views):
            x, y, z = np.round(G[r, c]).astype(int)
            cut = volume.block((z, y - HALF, x - HALF), (z + 1, y + HALF, x + HALF))[0]
            line = crossing(G, z, r, c, step)
            line = line[(np.abs(line - [x, y]) < HALF - 1).all(1)] - [x - HALF, y - HALF]
            color = ('#39a0ff', '#ff7a1a', '#39a0ff')[j]
            a[j].imshow(cut, cmap='gray', vmin=0, vmax=235)
            a[j].plot(line[:, 0], line[:, 1], '.', ms=4, color=color, mec='k', mew=.25)
            tex = flat(volume, F, normals(F))
            a[j + 3].imshow(tex, cmap='gray', vmin=20, vmax=220)
            for k in (j, j + 3):
                a[k].set_xticks([])
                a[k].set_yticks([])
                for s in a[k].spines.values():
                    s.set(color=color, lw=2.2)
            if i == 0:
                a[j].set_title(title, fontsize=12)
                a[j + 3].set_title('on the segment:\n' + title.replace('\n', ' '), fontsize=12)
        a[0].set_ylabel(sample, fontsize=13)
        um = float(volume_name(sample, old).split('-')[1][:-2])
        a[0].plot([8, 8 + 500 / um], [2 * HALF - 8] * 2, '-', color='w', lw=3)
        a[0].text(8, 2 * HALF - 13, '0.5 mm', color='w', fontsize=9)
        print(sample, address.split('/segments/')[1], 'point', np.round(P[r, c]).tolist(), 'moved by', np.round(Q[r, c] - P[r, c], 1).tolist(), flush=True)
    fig.savefig(out, bbox_inches='tight', pad_inches=.06, pil_kwargs=dict(quality=88))


if __name__ == '__main__':
    main()
