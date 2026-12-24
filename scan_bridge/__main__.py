"""Command line: python -m scan_bridge carry | segments | find"""
import argparse
import glob
import os


def main(argv=None):
    p = argparse.ArgumentParser(prog='python -m scan_bridge', description='Transforms between two volumes of the same scroll, and surfaces carried from one to the other.')
    sub = p.add_subparsers(dest='command', required=True)
    c = sub.add_parser('carry', help='write surfaces, axis files, points or fibres in the coordinates of the other volume')
    c.add_argument('what', nargs='+', help='tifxyz folders or addresses, folders full of them, or JSON files with points')
    c.add_argument('--transform', required=True, help='transform.json (file, folder or address)')
    c.add_argument('--out', required=True, help='folder for the results')
    c.add_argument('--forward', action='store_true', help='from the moving volume of the file to the fixed one, here from the new volume to the old one; without it from old to new')
    g = sub.add_parser('segments', help='carry all published segments of a scroll from the older volume to the new one')
    g.add_argument('sample', help='for example PHerc0139')
    g.add_argument('--transform', help='transform.json; without it the one in transforms/<sample>')
    g.add_argument('--out', required=True, help='folder for the results')
    f = sub.add_parser('find', help='compute the transform between two public volumes')
    f.add_argument('sample', nargs='?', help='for example PHerc0139')
    f.add_argument('new', nargs='?', help='number of the volume the points come from, for example 20261223220525')
    f.add_argument('old', nargs='?', help='number of the volume the points go to')
    f.add_argument('--pairs', help='text file with one "sample new old" per line; pairs that have a result are skipped')
    f.add_argument('--out', default='transforms', help='folder for <sample>/<new>-to-<old>/transform.json')
    a = p.parse_args(argv)
    if a.command == 'carry':
        from .carry import Transform, carry
        t = Transform(a.transform, backward=not a.forward)
        print(f'from {t.source or "a volume the file does not name"} to {t.target or "a volume the file does not name"}')
        for w in a.what:
            carry(w, t, a.out)
        return
    from .find import find_public, published_segments
    if a.command == 'segments':
        from .carry import Transform, carry
        if not a.transform:
            found = glob.glob(os.path.join('transforms', a.sample, '*', 'transform.json'))
            if len(found) != 1:
                raise SystemExit(f'{len(found)} transforms in transforms/{a.sample}; name one with --transform')
            a.transform = found[0]
        t = Transform(a.transform, backward=True)
        print(f'from {t.source} to {t.target}')
        segments = published_segments(a.sample, t.source[:14])
        for address in segments.values():
            carry(address, t, a.out)
        print(f'{len(segments)} segments')
        return
    if a.pairs:
        with open(a.pairs) as g:
            pairs = [line.split()[:3] for line in g if line.strip() and not line.startswith('#')]
    elif a.old:
        pairs = [(a.sample, a.new, a.old)]
    else:
        p.error('give a sample and two volume numbers, or --pairs')
    failed = 0
    for sample, new, old in pairs:
        if a.pairs and os.path.exists(os.path.join(a.out, sample, f'{new}-to-{old}', 'transform.json')):
            continue
        try:
            find_public(sample, new, old, a.out)
        except (SystemExit, OSError) as e:
            failed += 1
            print(f'{sample} {new} to {old}: no result, {e}', flush=True)
    if failed:
        raise SystemExit(f'{failed} pairs without a result')


if __name__ == '__main__':
    main()
