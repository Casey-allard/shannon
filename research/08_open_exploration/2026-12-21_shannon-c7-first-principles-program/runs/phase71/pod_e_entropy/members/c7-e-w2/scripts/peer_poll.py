"""peer_poll.py -- read-only polling of sibling Phase71 member outputs.

Discovers JSON artifacts under sibling member directories (all members except the
owning member) and extracts n18 (6x18 rank-6) or n15 (5x15 rank-5) generator
candidates.  Files are cached by (mtime_ns, size); parse failures and partial
writes are ignored.  Candidate signatures are deduplicated per poller instance.
"""
import json
import os


def _shape(mat, rows, cols):
    return (isinstance(mat, list) and len(mat) == rows
            and all(isinstance(r, list) and len(r) == cols for r in mat))


def _as_list(v):
    if isinstance(v, str):
        try:
            return json.loads(v)
        except Exception:
            return None
    return v


def _scan(obj, out, kind, depth=0):
    if depth > 10:
        return
    if isinstance(obj, dict):
        if kind == 'n18':
            K = _as_list(obj.get('K'))
            R = obj.get('R_phi', obj.get('Rphi'))
            if _shape(K, 6, 18) and isinstance(R, (int, float)):
                out.append({'K': [[int(x) % 7 for x in r] for r in K],
                            'R_phi': float(R), 'raw': obj})
        elif kind == 'n15':
            order = obj.get('order')
            for kn in ('key', 'K', 'K15'):
                kk = _as_list(obj.get(kn))
                if _shape(kk, 5, 15):
                    if not (isinstance(order, list) and len(order) == 15):
                        order = list(range(15))
                    out.append({'K': [[int(x) % 7 for x in r] for r in kk],
                                'order': [int(x) for x in order],
                                'R_phi_reported': obj.get('R_phi'),
                                'D_reported': obj.get('D'),
                                'tag': obj.get('tag')})
                    break
        for v in obj.values():
            _scan(v, out, kind, depth + 1)
    elif isinstance(obj, list):
        for v in obj:
            _scan(v, out, kind, depth + 1)


class PeerPoller:
    def __init__(self, members_dir, own_name, max_file_bytes=12 * 1024 * 1024):
        self.members_dir = members_dir
        self.own_name = own_name
        self.max_file_bytes = max_file_bytes
        self._cache = {}
        self.seen = set()

    def _files(self):
        paths = []
        try:
            names = sorted(os.listdir(self.members_dir))
        except OSError:
            return paths
        for d in names:
            if d == self.own_name:
                continue
            base = os.path.join(self.members_dir, d)
            if not os.path.isdir(base):
                continue
            for root, dirs, files in os.walk(base):
                rel = os.path.relpath(root, base)
                if rel.count(os.sep) > 3:
                    dirs[:] = []
                    continue
                for fn in sorted(files):
                    if fn.endswith('.json'):
                        paths.append(os.path.join(root, fn))
        return paths

    def _load(self, path):
        try:
            st = os.stat(path)
        except OSError:
            return None
        if st.st_size == 0 or st.st_size > self.max_file_bytes:
            return None
        key = (st.st_mtime_ns, st.st_size)
        ent = self._cache.get(path)
        if ent is not None and ent[0] == key:
            return ent[1]
        try:
            with open(path) as f:
                obj = json.load(f)
        except Exception:
            return None
        self._cache[path] = (key, obj)
        return obj

    def poll(self, kind='n18'):
        out = []
        for path in self._files():
            obj = self._load(path)
            if obj is None:
                continue
            cands = []
            _scan(obj, cands, kind)
            for c in cands:
                sig = (kind,) + tuple(tuple(r) for r in c['K'])
                if kind == 'n15':
                    sig = sig + (tuple(c.get('order', [])),)
                if sig in self.seen:
                    continue
                self.seen.add(sig)
                c['_path'] = path
                out.append(c)
        return out
