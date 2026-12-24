"""Takes a surface, an axis file, points or fibres from one volume of a scroll to another, with a transform.json.

Surfaces are tifxyz folders (x.tif, y.tif, z.tif, meta.json), points are the JSON files of VC3D: umbilicus.json, point collections
and fibres. The grid of a surface, its missing points, turn numbers, names and all other fields stay as they are; only the positions change.
"""
import glob
import io
import json
import os
import re
import shutil

import numpy as np
import tifffile

from .volume import fetch

# fields of VC3D files that hold one point or a list of points, and fields that hold a direction
POINTS = {'p', 'position', 'points', 'line_points', 'control_points', 'control_point_position', 'branch_control_point_position'}
DIRECTIONS = {'control_point_direction', 'branch_control_point_direction'}


def known(sample):
    """The transform.json for a scroll name: from a folder transforms/ where you work, or else the one that comes with this package."""
    here = os.path.dirname(os.path.abspath(__file__))
    for folder in ('transforms', os.path.join(here, 'transforms'), os.path.join(here, '..', 'transforms')):
        found = glob.glob(os.path.join(folder, sample, '*', 'transform.json'))
        if len(found) > 1:
            raise SystemExit(f'{len(found)} transforms in {os.path.join(folder, sample)}; name one with --transform')
        if found:
            return found[0]
    raise SystemExit(f'no transform for {sample} here; name one with --transform, or compute it with find')


class Transform:
    """The affine map of a transform.json, which leads from its moving to its fixed volume. backward=True turns it round.

    path is a file, a folder, an address, or just the name of a scroll, such as PHerc0139."""

    def __init__(self, path, backward=False):
        if re.fullmatch(r'PHerc\w+', path) and not os.path.exists(path):
            path = known(path)
        folder, name = os.path.split(path) if path.endswith('.json') else (path, 'transform.json')
        text = fetch(folder or '.', name)
        if text is None:
            raise SystemExit(f'no transform at {path}')
        t = json.loads(text)
        M = np.vstack([np.array(t['transformation_matrix'], float)[:3], [0, 0, 0, 1]])
        # the names of both volumes: from the file, or from the folder <moving>-to-<fixed>, as the bucket writes it
        pair = re.findall(r'(\d{14})-to-(\d{14})', path)
        moving = t.get('fit', {}).get('moving_volume') or (pair[-1][0] if pair else '')
        ends = [moving, t.get('fixed_volume', '')]
        self.matrix = np.linalg.inv(M) if backward else M
        self.source, self.target = ends[::-1] if backward else ends

    def points(self, p):
        p = np.asarray(p, float)
        return p @ self.matrix[:3, :3].T + self.matrix[:3, 3]

    def directions(self, d):
        q = np.asarray(d, float) @ self.matrix[:3, :3].T
        return q / np.maximum(np.linalg.norm(q, axis=-1, keepdims=True), 1e-12)

    def size(self):
        """How many voxels of the target one voxel of the source is long."""
        return abs(np.linalg.det(self.matrix[:3, :3])) ** (1 / 3)


def is_xyz(v):
    return isinstance(v, (list, tuple)) and len(v) == 3 and all(isinstance(a, (int, float)) and not isinstance(a, bool) for a in v)


def carry_json(value, transform, key=None, count=None):
    """The same JSON value with every point in it moved. count[0] counts the points."""
    count = [0] if count is None else count
    if isinstance(value, dict):
        if all(isinstance(value.get(a), (int, float)) for a in 'xyz'):
            count[0] += 1
            return {**value, **dict(zip('xyz', transform.points([value[a] for a in 'xyz']).tolist()))}
        return {k: carry_json(v, transform, k, count) for k, v in value.items()}
    if key in POINTS and is_xyz(value):
        count[0] += 1
        return transform.points(value).tolist()
    if key in DIRECTIONS and is_xyz(value):
        return transform.directions(value).tolist()
    if isinstance(value, list):
        return [carry_json(v, transform, key, count) for v in value]
    return value


def read_surface(folder):
    """x, y, z of a tifxyz folder or address as one array (rows, columns, 3), missing points as NaN, and its meta.json."""
    files = [fetch(folder, n) for n in ('x.tif', 'y.tif', 'z.tif', 'meta.json')]
    if any(f is None for f in files):
        raise SystemExit(f'{folder} is not a tifxyz surface (x.tif, y.tif, z.tif, meta.json)')
    P = np.stack([tifffile.imread(io.BytesIO(f)) for f in files[:3]], -1).astype(float)
    P[~(np.isfinite(P).all(-1) & (P >= 0).all(-1))] = np.nan      # the rule of VC3D
    return P, json.loads(files[3])


def new_name(name, transform):
    """20250108000000-on-<old volume>-9.362um.tifxyz becomes 20250108000000-on-<new volume>-9.362um.tifxyz."""
    old, new = transform.source[:14], transform.target[:14]
    if old and new and old in name:
        return name.replace(old, new)
    stem, ending = os.path.splitext(name)
    return stem + '-on-' + new + ending if new else name


def carry_surface(folder, transform, out):
    """Write the surface in the coordinates of the other volume to out/<name>. Returns the new folder and the number of points."""
    P, meta = read_surface(folder)
    Q = transform.points(P)
    lost = ~(Q >= 0).all(-1) & np.isfinite(P[..., 0])
    Q[lost] = np.nan                         # outside the new volume: such points cannot be written in this format
    good = np.isfinite(Q[..., 0])
    if not good.any():
        raise SystemExit(f'{folder}: no point lies in the other volume')
    name = new_name(os.path.basename(folder.rstrip('/')), transform)
    target = os.path.join(out, name)
    os.makedirs(target, exist_ok=True)
    for i, a in enumerate('xyz'):
        tifffile.imwrite(os.path.join(target, a + '.tif'), np.where(good, Q[..., i], -1).astype(np.float32), compression='zlib')
    if '://' not in folder:                  # maps with one value per grid point (mask.tif and the like) stay valid
        for f in sorted(os.listdir(folder)):
            if f.endswith('.tif') and f not in ('x.tif', 'y.tif', 'z.tif'):
                shutil.copy2(os.path.join(folder, f), target)
    k = transform.size()
    meta = {**meta, 'bbox': [Q[good].min(0).tolist(), Q[good].max(0).tolist()], 'uuid': os.path.splitext(name)[0]}
    if abs(k - 1) > .01:                     # another voxel size: the grid step has another length in voxels
        meta['scale'] = [s / k for s in meta['scale']]
    if 'area_vx2' in meta:
        meta['area_vx2'] = meta['area_vx2'] * k ** 2
    meta['carried'] = {'from_volume': transform.source, 'to_volume': transform.target, 'matrix': transform.matrix[:3].tolist()}
    with open(os.path.join(target, 'meta.json'), 'w') as f:
        json.dump(meta, f, indent=1)
    return target, int(good.sum()), int(lost.sum())


def surfaces_in(folder):
    """The folder itself if it is a surface, else the surfaces directly inside it."""
    if '://' in folder or os.path.exists(os.path.join(folder, 'x.tif')):
        return [folder]
    return [os.path.join(folder, d) for d in sorted(os.listdir(folder)) if os.path.exists(os.path.join(folder, d, 'x.tif'))]


def carry(what, transform, out):
    """Carry one surface, a folder of surfaces or one JSON file with points."""
    if what.endswith('.json'):
        text = fetch(*(os.path.split(what) if os.path.dirname(what) else ('.', what)))
        if text is None:
            raise SystemExit(f'{what} does not exist')
        count = [0]
        value = carry_json(json.loads(text), transform, count=count)
        if not count[0]:
            raise SystemExit(f'{what} holds no points that this program knows (umbilicus.json, VC3D point collections, VC3D fibres)')
        os.makedirs(out, exist_ok=True)
        target = os.path.join(out, new_name(os.path.basename(what), transform))
        if '://' not in what and os.path.exists(target) and os.path.samefile(what, target):
            raise SystemExit('the output would replace the input; choose another --out')
        with open(target, 'w') as f:
            json.dump(value, f, indent=1)
        print(f'{target}: {count[0]} points')
        return [target]
    found = surfaces_in(what)
    if not found:
        raise SystemExit(f'no surface in {what}')
    done = []
    for folder in found:
        target, n, lost = carry_surface(folder, transform, out)
        print(f'{target}: {n} points' + (f', {lost} outside the other volume' if lost else ''))
        done.append(target)
    return done
