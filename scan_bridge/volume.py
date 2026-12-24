"""Read-only access to scan volumes: OME-Zarr folders, local or over HTTPS.

Reads zarr v2 (raw, blosc, zstd) and zarr v3 with or without shards, including
the "vc-delta3d" compression used by the open data bucket. Neighbouring chunks
that lie back to back in a shard are fetched with one request.
"""
import json
import os
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numpy as np

EMPTY = 2 ** 64 - 1


def fetch(base, name, span=None, tries=6):
    """Bytes of one file, or None if it does not exist. span = (first, last) or (-n,) for the last n bytes."""
    if '://' not in base:
        p = os.path.join(base, name)
        if not os.path.exists(p):
            return None
        with open(p, 'rb') as f:
            if span is None:
                return f.read()
            if len(span) == 1:
                f.seek(span[0], 2)
                return f.read()
            f.seek(span[0])
            return f.read(span[1] - span[0] + 1)
    url = base.rstrip('/') + '/' + urllib.parse.quote(name)
    head = {} if span is None else {'Range': f'bytes={span[0]}' if len(span) == 1 else f'bytes={span[0]}-{span[1]}'}
    for t in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=head), timeout=120) as f:
                return f.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
            err = e
        except Exception as e:  # dropped connection, timeout
            err = e
        time.sleep(1.5 * (t + 1))
    raise IOError(f'{url}: {err}')


class Volume:
    """One resolution level of a scan. Coordinates are (z, y, x) in voxels of this level."""

    def __init__(self, base, level=None, threads=8, keep=4000):
        self.base = base.rstrip('/') + ('' if level is None else f'/{level}')
        self.pool = ThreadPoolExecutor(threads)
        self.keep = keep
        self.mem = OrderedDict()
        self.index = {}
        self.lock = threading.Lock()
        self.bytes = 0
        a = fetch(self.base, '.zarray')
        if a is not None:
            m = json.loads(a)
            if m['order'] != 'C' or m.get('filters'):
                raise ValueError('unsupported zarr v2 layout')
            self.version, self.shape, self.chunk = 2, tuple(m['shape']), tuple(m['chunks'])
            self.dtype, self.sep, self.comp = np.dtype(m['dtype']), m.get('dimension_separator', '.'), m['compressor']
            self.shard, self.fill = None, m['fill_value'] or 0
            return
        a = fetch(self.base, 'zarr.json')
        if a is None:
            raise FileNotFoundError('no zarr array at ' + self.base)
        m = json.loads(a)
        self.version, self.shape, self.dtype = 3, tuple(m['shape']), np.dtype(m['data_type'])
        self.sep, self.fill = m['chunk_key_encoding']['configuration']['separator'], m['fill_value'] or 0
        outer, codecs = tuple(m['chunk_grid']['configuration']['chunk_shape']), m['codecs']
        if codecs[0]['name'] == 'sharding_indexed':
            c = codecs[0]['configuration']
            if c['index_location'] != 'end':
                raise ValueError('unsupported shard layout')
            self.shard, self.chunk, self.comp = outer, tuple(c['chunk_shape']), c['codecs']
            self.per = tuple(a // b for a, b in zip(self.shard, self.chunk))
        else:
            self.shard, self.chunk, self.comp = None, outer, codecs

    def _decode(self, b):
        n = int(np.prod(self.chunk))
        if self.version == 2:
            if self.comp is not None:
                import numcodecs
                b = numcodecs.get_codec(self.comp).decode(b)
            return np.frombuffer(b, self.dtype).reshape(self.chunk)
        for c in reversed(self.comp):
            if c['name'] == 'vc-delta3d':
                import vc_delta3d
                b = vc_delta3d.decompress(b, n * self.dtype.itemsize)
            elif c['name'] in ('zstd', 'blosc'):
                import numcodecs
                b = numcodecs.get_codec({'id': c['name']}).decode(b)
            elif c['name'] == 'crc32c':
                b = b[:-4]
            elif c['name'] != 'bytes':
                raise ValueError('unknown codec ' + c['name'])
        return np.frombuffer(b, self.dtype).reshape(self.chunk)

    def _name(self, c):
        return ('' if self.version == 2 else 'c' + self.sep) + self.sep.join(map(str, c))

    def _index(self, s):
        if s not in self.index:
            n = int(np.prod(self.per))
            b = fetch(self.base, self._name(s), (-(n * 16 + 4),))
            self.index[s] = None if b is None else np.frombuffer(b[-(n * 16 + 4):-4], '<u8').reshape(self.per + (2,)).astype(np.int64, copy=False).view(np.uint64)
        return self.index[s]

    def _store(self, c, a):
        with self.lock:
            self.mem[c] = a
            self.mem.move_to_end(c)
            while len(self.mem) > self.keep:
                self.mem.popitem(last=False)

    def load(self, chunks):
        """Bring the given chunks (z, y, x indices) into memory, many at a time."""
        want = [c for c in dict.fromkeys(chunks) if c not in self.mem and all(0 <= i * n < s for i, n, s in zip(c, self.chunk, self.shape))]
        if not want:
            return
        if self.shard is None:
            def one(c):
                b = fetch(self.base, self._name(c))
                self._store(c, None if b is None else self._decode(b))
                self.bytes += len(b or b'')
            list(self.pool.map(one, want))
            return
        groups = {}
        for c in want:
            groups.setdefault(tuple(a // b for a, b in zip(c, self.per)), []).append(c)
        list(self.pool.map(self._index, groups))
        jobs = []
        for s, cs in groups.items():
            ix, spans = self.index[s], []
            for c in cs:
                o, n = (EMPTY, 0) if ix is None else map(int, ix[tuple(a % b for a, b in zip(c, self.per))])
                if o == EMPTY:
                    self._store(c, None)
                else:
                    spans.append((o, n, c))
            spans.sort()
            i = 0
            while i < len(spans):
                j = i
                while j + 1 < len(spans) and spans[j + 1][0] - spans[j][0] - spans[j][1] < 200000 and spans[j + 1][0] - spans[i][0] < 8 << 20:
                    j += 1
                jobs.append((s, spans[i:j + 1]))
                i = j + 1

        def many(job):
            s, sp = job
            a, e = sp[0][0], sp[-1][0] + sp[-1][1]
            b = fetch(self.base, self._name(s), (a, e - 1))
            self.bytes += len(b)
            for o, n, c in sp:
                self._store(c, self._decode(b[o - a:o - a + n]))
        list(self.pool.map(many, jobs))

    def covering(self, lo, hi):
        """Chunk indices that touch the box lo..hi."""
        r = [range(max(a, 0) // n, (min(b, s) - 1) // n + 1) for a, b, n, s in zip(lo, hi, self.chunk, self.shape)]
        return [(z, y, x) for z in r[0] for y in r[1] for x in r[2]]

    def block(self, lo, hi):
        """Dense array of the box lo..hi (hi excluded); outside the scan it is the fill value."""
        lo, hi = [int(v) for v in lo], [int(v) for v in hi]
        out = np.full([b - a for a, b in zip(lo, hi)], self.fill, self.dtype)
        cs = self.covering(lo, hi)
        self.load(cs)
        for c in cs:
            d = self.mem.get(c)
            if d is None:
                continue
            o = [i * n for i, n in zip(c, self.chunk)]
            a = [max(l, p) for l, p in zip(lo, o)]
            b = [min(h, p + n, s) for h, p, n, s in zip(hi, o, self.chunk, self.shape)]
            out[tuple(slice(p - l, q - l) for p, q, l in zip(a, b, lo))] = d[tuple(slice(p - l, q - l) for p, q, l in zip(a, b, o))]
        return out
