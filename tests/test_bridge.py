import json
import os

import numpy as np
import pytest
import tifffile
from scipy.ndimage import gaussian_filter, map_coordinates

from scan_bridge.__main__ import main
from scan_bridge.carry import Transform, carry_json, read_surface
from scan_bridge.find import find, fit_affine, locate

OLD, NEW = '20250728140407', '20261223220525'
# x, y, z of the new volume to x, y, z of the old one: another height scale, a shift and a slight tilt
TRUE = np.array([[1.0002, 0, .0008, 1.7], [0, .9999, -.0005, -2.4], [.0004, 0, .985, 3.1]])


def write_volume(folder, a, chunk=32):
    """A minimal zarr v2 volume with the levels 0, 1 and 2."""
    for level in range(3):
        d = os.path.join(folder, str(level))
        os.makedirs(d)
        with open(d + '/.zarray', 'w') as f:
            json.dump(dict(zarr_format=2, shape=a.shape, chunks=[chunk] * 3, dtype='|u1', compressor=None, fill_value=0, order='C', filters=None), f)
        for i in np.ndindex(*[-(-n // chunk) for n in a.shape]):
            b = np.zeros([chunk] * 3, np.uint8)
            c = a[tuple(slice(k * chunk, (k + 1) * chunk) for k in i)]
            b[tuple(slice(0, n) for n in c.shape)] = c
            b.tofile(d + '/' + '.'.join(map(str, i)))
        a = a.reshape(*[v for n in a.shape for v in (n // 2, 2)]).mean((1, 3, 5)).astype(np.uint8)


@pytest.fixture(scope='module')
def volumes(tmp_path_factory):
    n, rng = 160, np.random.default_rng(5)
    old = gaussian_filter(rng.standard_normal((n,) * 3), 1.5)
    old = np.clip(120 + old / old.std() * 35, 1, 255)
    z, y, x = np.mgrid[:n, :n, :n].astype(float)
    X, Y, Z = (TRUE[i, 0] * x + TRUE[i, 1] * y + TRUE[i, 2] * z + TRUE[i, 3] for i in range(3))
    new = map_coordinates(old, [Z, Y, X], order=1, mode='nearest')
    d = str(tmp_path_factory.mktemp('volumes'))
    write_volume(d + '/old', np.round(old).astype(np.uint8))
    write_volume(d + '/new', np.round(new).astype(np.uint8))
    return d


@pytest.fixture
def transform(tmp_path):
    d = tmp_path / 'transforms' / 'PHerc0139' / f'{NEW}-to-{OLD}'
    d.mkdir(parents=True)
    t = dict(schema_version='1.1.0', fixed_volume=OLD + '-9.362um.zarr', transformation_matrix=TRUE.tolist(), fixed_landmarks=[], moving_landmarks=[])
    (d / 'transform.json').write_text(json.dumps(t))
    return str(d / 'transform.json')


def surface(folder, name=f'20250108000000-on-{OLD}-9.362um.tifxyz'):
    r, c = np.mgrid[:20, :30].astype(np.float32)
    a = np.stack([500 + 20 * c, 700 + 3 * c, 1000 + 20 * r], -1)
    a[3:6, 4:9] = -1
    d = os.path.join(folder, name)
    os.makedirs(d)
    for i, k in enumerate('xyz'):
        tifffile.imwrite(f'{d}/{k}.tif', a[..., i])
    tifffile.imwrite(f'{d}/mask.tif', np.full((20, 30), 255, np.uint8))
    with open(d + '/meta.json', 'w') as f:
        json.dump(dict(format='tifxyz', type='seg', uuid='x', scale=[.05, .05], bbox=[[0] * 3, [1] * 3], author='someone'), f)
    return d, a


def test_a_block_is_found_to_a_fraction_of_a_voxel():
    a = gaussian_filter(np.random.default_rng(0).standard_normal((70, 70, 70)), 1.5) * 200 + 128
    shift = np.array([.3, -.4, .2])
    b = map_coordinates(a, np.mgrid[20:50, 20:50, 20:50] + shift[:, None, None, None], order=3)
    at, score = locate(b, a[10:60, 10:60, 10:60])
    assert np.abs(at - (10 + shift)).max() < .08 and score > .95


def test_outliers_do_not_pull_the_fit():
    rng = np.random.default_rng(1)
    P = rng.uniform(0, 5000, (60, 3))
    M = np.r_[np.eye(3) + rng.normal(0, 1e-3, (3, 3)), [[10, -20, 5]]]
    Q = np.c_[P, np.ones(60)] @ M + rng.normal(0, .2, (60, 3))
    Q[::9] += 60
    got, _ = fit_affine(P, Q)
    corners = np.array([[a, b, c, 1] for a in (0, 5000) for b in (0, 5000) for c in (0, 5000)])
    assert np.linalg.norm(corners @ (got - M), axis=1).max() < .5


def test_the_map_between_two_volumes(volumes):
    t = find(volumes + '/new', volumes + '/old', ('new', 'old'), plan=((1, 14, 20, 6), (0, 40, 26, 5)), inside_level=2, say=lambda s: None)
    M = np.array(t['transformation_matrix'])
    p = np.array([[a, b, c, 1] for a in (30, 130) for b in (30, 130) for c in (30, 130)])
    assert np.linalg.norm(p @ (M - TRUE).T, axis=1).max() < .3
    assert t['fit']['held_out_median'] < .3 and t['fit']['landmark_pairs'] == 40
    # the fields that the schema of the registration pipeline allows, and no others
    assert set(t) <= {'schema_version', 'fixed_volume', 'transformation_matrix', 'fixed_landmarks', 'moving_landmarks', 'fit', 'deformation'}


def test_a_surface_is_carried_and_comes_back(tmp_path, transform):
    folder, a = surface(str(tmp_path / 'segments'))
    main(['carry', folder, '--transform', transform, '--out', str(tmp_path / 'new')])
    new = tmp_path / 'new' / f'20250108000000-on-{NEW}-9.362um.tifxyz'
    Q, meta = read_surface(str(new))
    gone = (a == -1).all(-1)
    assert (np.isnan(Q[..., 0]) == gone).all() and gone.any()
    # a carried point, taken through the matrix of the file, is the old point again
    assert np.abs(Q[~gone] @ TRUE[:, :3].T + TRUE[:, 3] - a[~gone]).max() < 1e-3
    assert np.allclose(meta['bbox'], [Q[~gone].min(0), Q[~gone].max(0)], atol=1e-3)
    assert meta['scale'] == [.05, .05] and meta['author'] == 'someone' and meta['carried']['to_volume'] == NEW
    assert (tifffile.imread(new / 'mask.tif') == 255).all() and (tifffile.imread(new / 'x.tif')[gone] == -1).all()
    main(['carry', str(new), '--transform', transform, '--out', str(tmp_path / 'back'), '--forward'])
    R, _ = read_surface(str(tmp_path / 'back' / os.path.basename(folder)))
    assert np.abs(R[~gone] - a[~gone]).max() < 1e-3


def test_another_voxel_size_changes_the_grid_scale(tmp_path):
    M = np.c_[np.eye(3) * .25, [0, 0, 0]]
    (tmp_path / 't.json').write_text(json.dumps(dict(fixed_volume=OLD, transformation_matrix=M.tolist())))
    folder, a = surface(str(tmp_path / 's'))
    main(['carry', str(tmp_path / 's'), '--transform', str(tmp_path / 't.json'), '--out', str(tmp_path / 'o')])   # a folder of surfaces
    Q, meta = read_surface(str(tmp_path / 'o' / os.path.basename(folder)))
    assert np.allclose(meta['scale'], .0125) and np.nanmax(np.abs(Q[0, 0] - 4 * a[0, 0])) < 1e-3


def test_points_axis_and_fibres(tmp_path, transform):
    t = Transform(transform, backward=True)
    move = lambda p: t.points(p).tolist()
    axis = dict(control_points=[dict(x=100, y=200, z=300, score=90), dict(x=110, y=205, z=400, score=100)])
    got = carry_json(axis, t)
    assert np.allclose([[c[a] for a in 'xyz'] for c in got['control_points']], [move([100, 200, 300]), move([110, 205, 400])]) and got['control_points'][0]['score'] == 90
    points = dict(vc_pointcollections_json_version='1', collections={'7': dict(name='turn', color=[.1, .2, .3], points={'1': dict(p=[1000, 2000, 3000], wind_a=12.0, creation_time=5)})})
    got = carry_json(points, t)
    point = got['collections']['7']['points']['1']
    assert np.allclose(point['p'], move([1000, 2000, 3000])) and point['wind_a'] == 12 and got['collections']['7']['color'] == [.1, .2, .3]
    fibre = dict(type='vc3d_fiber', version=4, control_points=[dict(position=[10, 20, 30])], line_points=[[10, 20, 30], [11, 20, 30], [12, 20, 30]],
                 branches=[dict(control_point_position=[10, 20, 30], control_point_direction=[0, 0, 1], control_point_index=0)])
    got = carry_json(fibre, t)
    assert np.allclose(got['line_points'], [move(p) for p in fibre['line_points']]) and np.allclose(got['control_points'][0]['position'], move([10, 20, 30]))
    assert np.isclose(np.linalg.norm(got['branches'][0]['control_point_direction']), 1) and got['branches'][0]['control_point_index'] == 0
    (tmp_path / 'umbilicus.json').write_text(json.dumps(axis))
    main(['carry', str(tmp_path / 'umbilicus.json'), '--transform', transform, '--out', str(tmp_path / 'o')])
    assert len(json.loads((tmp_path / 'o' / f'umbilicus-on-{NEW}.json').read_text())['control_points']) == 2
    (tmp_path / 'other.json').write_text('{"a": [1, 2, 3]}')
    with pytest.raises(SystemExit):          # a file without points is refused, not copied
        main(['carry', str(tmp_path / 'other.json'), '--transform', transform, '--out', str(tmp_path / 'o')])


def test_a_scroll_name_is_enough_from_any_folder(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'umbilicus.json').write_text(json.dumps(dict(control_points=[dict(x=2000., y=2000., z=10000.)])))
    main(['carry', 'umbilicus.json', '--transform', 'PHerc0139', '--out', 'o'])
    p = json.loads((tmp_path / 'o' / f'umbilicus-on-{NEW}.json').read_text())['control_points'][0]
    assert 8 < np.linalg.norm([p['x'] - 2000, p['y'] - 2000, p['z'] - 10000]) < 60
    with pytest.raises(SystemExit):
        main(['carry', 'umbilicus.json', '--transform', 'PHerc9999', '--out', 'o'])


def test_the_published_transforms():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    with open(os.path.join(root, 'pairs.txt')) as f:
        pairs = [line.split()[:3] for line in f if line.strip() and not line.startswith('#')]
    assert len(pairs) == 19
    for sample, new, old in pairs:
        with open(os.path.join(root, 'transforms', sample, f'{new}-to-{old}', 'transform.json')) as f:
            t = json.load(f)
        M = np.array(t['transformation_matrix'])
        P, Q = np.array(t['moving_landmarks']), np.array(t['fixed_landmarks'])
        assert t['fixed_volume'].startswith(old) and t['fit']['moving_volume'].startswith(new)
        assert np.median(np.linalg.norm(P @ M[:, :3].T + M[:, 3] - Q, axis=1)) < 1
        assert np.abs(M[:, :3] - np.eye(3)).max() < .01
