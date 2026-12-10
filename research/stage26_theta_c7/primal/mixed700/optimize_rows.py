"""Search two physical inventories using exact weighted bipartite min-cuts.

Optimizes a specified linear score in J,Q at one width. Rates are accepted
only after evaluating the ordinary, nonlinear terminal-volume function.
The two passes share one chosen book across the roles at a given width.
Role-specific min-cuts and additional source inventories remain open tests.
"""
import argparse
from collections import deque
import importlib
import importlib.util
import json
from math import prod
from pathlib import Path
import sys

def load_replay():
    # The external certificate also contains a module named verify.
    path = Path(__file__).with_name("verify.py")
    spec = importlib.util.spec_from_file_location("widths_replay", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


replay = load_replay()


class Flow:
    def __init__(self, n):
        self.adj = [[] for _ in range(n)]

    def edge(self, u, v, cap):
        forward = [v, cap, None]
        reverse = [u, 0, forward]
        forward[2] = reverse
        self.adj[u].append(forward)
        self.adj[v].append(reverse)

    def levels(self, source):
        level = [-1] * len(self.adj)
        level[source] = 0
        queue = deque([source])
        while queue:
            u = queue.popleft()
            for v, cap, _ in self.adj[u]:
                if cap > 0 and level[v] < 0:
                    level[v] = level[u] + 1
                    queue.append(v)
        return level

    def cut(self, source, sink, bound):
        while True:
            level = self.levels(source)
            if level[sink] < 0:
                return level
            cursor = [0] * len(level)

            def push(u, amount):
                if u == sink:
                    return amount
                edges = self.adj[u]
                while cursor[u] < len(edges):
                    e = edges[cursor[u]]
                    if e[1] > 0 and level[e[0]] == level[u] + 1:
                        sent = push(e[0], min(amount, e[1]))
                        if sent:
                            e[1] -= sent
                            e[2][1] += sent
                            return sent
                    cursor[u] += 1
                return 0

            while push(source, bound):
                pass


def build_width(left_book, right_book, separated, weight):
    left_set, right_set = set(left_book), set(right_book)
    shared = left_set & right_set
    left, right = sorted(left_set - shared), sorted(right_set - shared)
    columns = [{} for _ in range(len(left_book[0]))]
    for i, row in enumerate(right):
        for j, factor in enumerate(row):
            columns[j][factor] = columns[j].get(factor, 0) | (1 << i)
    conflicts = [{x: sum(bits for y, bits in col.items() if y not in others)
                  for x, others in separated.items()} for col in columns]
    edges = []
    for i, row in enumerate(left):
        bits = (1 << len(right)) - 1
        for j, x in enumerate(row):
            bits &= conflicts[j][x]
        while bits:
            one = bits & -bits
            edges.append((i, one.bit_length() - 1))
            bits -= one
    w = {row: weight(row) for row in shared.union(left, right)}
    return shared, left, right, edges, w


def best_cut(width, a, b):
    shared, left, right, edges, w = width
    weights = [a * w[row][0] + b * w[row][1] for row in left + right]
    # A negative-weight vertex can be dropped. Zero-score rows may still
    # matter to the nonlinear objective, so retain a consistent cut choice.
    n, m = len(left), len(right)
    source, sink = n + m, n + m + 1
    graph = Flow(sink + 1)
    inf = 1 + sum(max(0, x) for x in weights)
    for i in range(n):
        graph.edge(source, i, max(0, weights[i]))
    for j in range(m):
        graph.edge(n + j, sink, max(0, weights[n + j]))
    for i, j in edges:
        graph.edge(i, n + j, inf)
    level = graph.cut(source, sink, inf)
    chosen = {r for r in shared if a * w[r][0] + b * w[r][1] >= 0}
    chosen.update(r for i, r in enumerate(left) if level[i] >= 0 and weights[i] >= 0)
    chosen.update(r for j, r in enumerate(right)
                  if level[n + j] < 0 and weights[n + j] >= 0)
    return chosen


def to_masks(chosen, books):
    masks = []
    remaining = set(chosen)
    for book in books:
        bits = 0
        for i, row in enumerate(book):
            if row in remaining:
                bits |= 1 << i
                remaining.remove(row)
        masks.append(format(bits, "x"))
    assert not remaining
    return masks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed", type=Path)
    parser.add_argument("sparks", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    a, s = args.ahmed.resolve(), args.sparks.resolve()
    replay.pin(a, replay.AHMED_REV)
    replay.pin(s, replay.SPARKS_REV)
    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    ahmed = replay.parse_books(a / "data/improved-books.json", replay.AHMED_BOOK_HASH)
    sparks = replay.parse_books(s / "updates/2026-12-07/certificate.json", replay.X002_HASH)
    base = api.read(api.DATA / "bpz_seed.json")
    rect = api.read(api.DATA / "rectangles.json.gz")
    foundation = api.F.audit(api.DATA)
    regions, balls, _, _ = api.F.seed_families(base)
    banks = [ahmed["factors"], [regions[c] for c in "BNADOHVZ"] + sparks["factors"]]
    names, physical, seen = [{}, {}], {}, {}
    for i, bank in enumerate(banks):
        for j, factor in enumerate(bank):
            pts = frozenset(factor)
            label = seen.setdefault(pts, chr(256 + len(seen)))
            physical[label] = pts
            names[i][j] = label
    halos = {x: api.F.neighborhood(points) for x, points in physical.items()}
    sep = {x: {y for y, pts in physical.items() if halo.isdisjoint(pts)}
           for x, halo in halos.items()}
    hist = api.F.mask_histograms(physical, balls["N"], balls["A"] | balls["D"])
    moments = {x: (z + e + o + t, e + o + t, e + o, e - o)
               for x, (z, e, o, t) in hist.items()}

    def weight(row):
        j, u, v, d = (prod(moments[x][i] for x in row) for i in range(4))
        return j, j - u + (v - d) // 2

    def volume(sides):
        return replay.terminal_volume(api, rect, foundation["seed"],
                                      foundation["rules"]["S3b"], sides)

    selected = json.loads((here / "component_masks.json").read_text())
    baseline = json.loads((here / "component_result.json").read_text())
    sides = replay.side_profiles(baseline["sideCounts"])
    best = volume(sides)
    assert best == int(baseline["M"])
    books, widths = {}, {}
    for k in range(3, 10):
        books[k] = [["".join(names[i][x] for x in row) for row in book[str(k)]]
                    for i, book in enumerate((ahmed["books"], sparks["rows"]))]
        widths[k] = build_width(*books[k], sep, weight)
    for cycle in range(2):
        before = best
        for k, width in widths.items():
            j0, q0 = sides[k]
            dj = volume(sides | {k: (j0 + 1, q0)}) - best
            dq = volume(sides | {k: (j0, q0 + 1)}) - best
            scores = [(dj, dq), (2*dj, dq), (dj, 2*dq), (1, 1), (1, 0), (0, 1)]
            profiles = {}
            for ca, cb in scores:
                choice = best_cut(width, ca, cb)
                sw = width[-1]
                pair = tuple(sum(sw[row][i] for row in choice) for i in range(2))
                profiles[pair] = choice
            top = max(profiles, key=lambda p: volume(sides | {k: p}))
            m = volume(sides | {k: top})
            if m > best:
                sides[k] = top
                best = m
                selected["selection"][str(k)] = to_masks(profiles[top], books[k])
            print(f"pass {cycle+1}, width {k}, {len(width[3])} edges, "
                  f"{len(profiles)} candidate profiles, root {api.X.checked_floor(best,700,30)}",
                  flush=True)
        if best == before:
            break
    args.output.write_text(json.dumps(selected, indent=2) + "\n")
    print("Final mass", best)


if __name__ == "__main__":
    main()
