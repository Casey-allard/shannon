"""Small exact graph library (bitmask adjacency, stdlib only).

Vertex sets are {0,...,n-1}; adj[i] is an int bitmask of neighbours of i.
No loops, symmetric adjacency, validated at construction.
"""
from __future__ import annotations


class Graph:
    __slots__ = ("adj", "name")

    def __init__(self, adj, name: str | None = None):
        adj = tuple(int(m) for m in adj)
        n = len(adj)
        for i, m in enumerate(adj):
            if m < 0 or m >> n:
                raise ValueError("adjacency bit outside vertex range")
            if (m >> i) & 1:
                raise ValueError("self-loop present")
            for j in range(n):
                if ((adj[j] >> i) & 1) != ((m >> j) & 1):
                    raise ValueError("adjacency not symmetric")
        self.adj = adj
        self.name = name if name is not None else f"G{n}"

    # --- basic descriptors ------------------------------------------------
    @property
    def n(self) -> int:
        return len(self.adj)

    @property
    def m(self) -> int:
        return sum(bin(x).count("1") for x in self.adj) // 2

    def degree(self, i: int) -> int:
        return bin(self.adj[i]).count("1")

    @property
    def degrees(self):
        return tuple(self.degree(i) for i in range(self.n))

    @property
    def is_regular(self) -> bool:
        return len(set(self.degrees)) == 1

    def has_edge(self, i: int, j: int) -> bool:
        return i != j and bool((self.adj[i] >> j) & 1)

    def neighbors(self, i: int):
        out = []
        m = self.adj[i]
        while m:
            b = m & -m
            out.append(b.bit_length() - 1)
            m ^= b
        return out

    def edges(self):
        return [(i, j) for i in range(self.n) for j in range(i + 1, self.n)
                if (self.adj[i] >> j) & 1]

    def __eq__(self, o):
        return isinstance(o, Graph) and self.adj == o.adj

    def __hash__(self):
        return hash(self.adj)

    def __repr__(self):
        return f"Graph(name={self.name!r}, n={self.n}, m={self.m})"

    def copy(self, name=None) -> "Graph":
        return Graph(self.adj, name if name is not None else self.name)

    def to_json(self):
        return {"name": self.name, "n": self.n, "m": self.m,
                "adj_bitmasks": list(self.adj)}

    # --- constructions ----------------------------------------------------
    def complement(self, name=None) -> "Graph":
        n = self.n
        full = (1 << n) - 1
        return Graph([full & ~(self.adj[i] | (1 << i)) for i in range(n)],
                     name or (self.name + "bar"))

    def relabel(self, perm, name=None) -> "Graph":
        """perm maps old vertex i -> new vertex perm[i]."""
        n = self.n
        if sorted(perm) != list(range(n)):
            raise ValueError("perm must be a permutation of range(n)")
        new_adj = [0] * n
        for i in range(n):
            pi = perm[i]
            m = self.adj[i]
            while m:
                b = m & -m
                j = b.bit_length() - 1
                new_adj[pi] |= 1 << perm[j]
                m ^= b
        return Graph(new_adj, name or self.name)

    def induced(self, subset, name=None) -> "Graph":
        subset = sorted(set(int(v) for v in subset))
        idx = {v: k for k, v in enumerate(subset)}
        new_adj = [0] * len(subset)
        for a, v in enumerate(subset):
            for w in self.neighbors(v):
                if w in idx:
                    new_adj[a] |= 1 << idx[w]
        return Graph(new_adj, name or f"{self.name}[{len(subset)}]")

    def strong_product(self, other: "Graph", name=None) -> "Graph":
        na, nb = self.n, other.n
        adj = [0] * (na * nb)
        for i in range(na):
            for j in range(nb):
                u = i * nb + j
                m = 0
                for i2 in range(na):
                    same_i = (i2 == i)
                    if not same_i and not ((self.adj[i] >> i2) & 1):
                        continue
                    for j2 in range(nb):
                        if i2 == i and j2 == j:
                            continue
                        if j2 == j or ((other.adj[j] >> j2) & 1):
                            m |= 1 << (i2 * nb + j2)
                adj[u] = m
        return Graph(adj, name or f"{self.name} x {other.name}")

    def strong_power(self, k: int, name=None) -> "Graph":
        if k < 1:
            raise ValueError("strong power k >= 1")
        out = Graph(self.adj, self.name)
        for _ in range(k - 1):
            out = out.strong_product(self, name=name)
        if name:
            out.name = name
        else:
            out.name = f"{self.name}^{k}"
        return out

    def tensor_product(self, other: "Graph", name=None) -> "Graph":
        """Categorical (direct/tensor) product: (i,j)~(i',j') iff i~i' and j~j'."""
        na, nb = self.n, other.n
        adj = [0] * (na * nb)
        for i in range(na):
            ni = self.neighbors(i)
            for j in range(nb):
                nj = other.neighbors(j)
                m = 0
                for i2 in ni:
                    for j2 in nj:
                        m |= 1 << (i2 * nb + j2)
                adj[i * nb + j] = m
        return Graph(adj, name or f"{self.name} x_t {other.name}")

    def or_product(self, other: "Graph", name=None) -> "Graph":
        """Disjunctive (OR) product: (i,j)~(i',j') iff i~i' or j~j' (distinct pairs)."""
        na, nb = self.n, other.n
        adj = [0] * (na * nb)
        for i in range(na):
            for j in range(nb):
                m = 0
                for i2 in range(na):
                    for j2 in range(nb):
                        if (i2, j2) == (i, j):
                            continue
                        e1 = (self.adj[i] >> i2) & 1
                        e2 = (other.adj[j] >> j2) & 1
                        if e1 or e2:
                            m |= 1 << (i2 * nb + j2)
                adj[i * nb + j] = m
        return Graph(adj, name or f"{self.name} OR {other.name}")

    # --- certificates ------------------------------------------------------
    def verify_independent(self, vertices) -> dict:
        vertices = [int(v) for v in vertices]
        if len(set(vertices)) != len(vertices):
            return {"ok": False, "reason": "duplicate vertices", "size": len(vertices)}
        if any(v < 0 or v >= self.n for v in vertices):
            return {"ok": False, "reason": "vertex out of range", "size": len(vertices)}
        conflicts = []
        for a in range(len(vertices)):
            for b in range(a + 1, len(vertices)):
                if self.has_edge(vertices[a], vertices[b]):
                    conflicts.append([vertices[a], vertices[b]])
        return {"ok": len(conflicts) == 0, "size": len(vertices),
                "conflicts": len(conflicts), "sample": conflicts[:3]}

    def verify_homomorphism_to(self, other: "Graph", mapping) -> dict:
        """Check a strict edge-preserving map G -> H (no folding)."""
        mapping = [int(x) for x in mapping]
        n = self.n
        if len(mapping) != n:
            return {"ok": False, "reason": "mapping length != |V(G)|"}
        if any(x < 0 or x >= other.n for x in mapping):
            return {"ok": False, "reason": "image out of range"}
        bad = []
        for (i, j) in self.edges():
            if not other.has_edge(mapping[i], mapping[j]):
                bad.append([i, j, mapping[i], mapping[j]])
                if len(bad) >= 5:
                    break
        return {"ok": len(bad) == 0, "n_edges_checked": self.m,
                "violations_sample": bad, "surjective": len(set(mapping)) == other.n}


# ---------------------------------------------------------------------------
# Standard graphs
# ---------------------------------------------------------------------------

def complete(n: int, name=None) -> Graph:
    if n < 1:
        raise ValueError("n >= 1")
    full = (1 << n) - 1
    return Graph([full ^ (1 << i) for i in range(n)], name or f"K{n}")


def cycle(n: int, name=None) -> Graph:
    if n < 3:
        raise ValueError("simple cycle needs n >= 3")
    adj = [0] * n
    for i in range(n):
        adj[i] |= 1 << ((i + 1) % n)
        adj[i] |= 1 << ((i - 1) % n)
    return Graph(adj, name or f"C{n}")


def build_g27(return_vertices: bool = False):
    """G27 = intersection graph of the 27 lines = SRG(27,10,1,5).

    This is the graph called G27 in scripts/calibration_suite.py and is the
    COMPLEMENT of the SRG(27,16,10,8) (often named the Schlafli graph).
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u, v) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    adj = [0] * 27
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                adj[i] |= 1 << j
    G = Graph(adj, "G27")
    # exact SRG(27,10,1,5) verification
    assert G.n == 27 and all(G.degree(i) == 10 for i in range(27))
    for i in range(27):
        for j in range(i, 27):
            common = bin(G.adj[i] & G.adj[j]).count("1")
            if i == j:
                assert common == 10
            elif (G.adj[i] >> j) & 1:
                assert common == 1
            else:
                assert common == 5
    if return_vertices:
        return G, verts
    return G


def schlafli() -> Graph:
    """Complement of G27: SRG(27,16,10,8) (16-regular Schlafli intersection graph)."""
    return build_g27().complement("Schlafli")


def library() -> dict:
    G27 = build_g27()
    lib = {
        "K1": complete(1),
        "K2": complete(2),
        "K3": complete(3),
        "K4": complete(4),
        "C4": cycle(4),
        "C5": cycle(5),
        "C6": cycle(6),
        "C7": cycle(7),
        "C7bar": cycle(7).complement("C7bar"),
        "G27": G27,
        "Schlafli": G27.complement("Schlafli"),
    }
    return lib


def homomorphism_examples() -> list:
    """Verified strict homomorphisms (G -> H, mapping) for monotonicity tests."""
    lib = library()
    K2, K3 = lib["K2"], lib["K3"]
    C4, C5, C6, C7 = lib["C4"], lib["C5"], lib["C6"], lib["C7"]
    pairs = [
        (C7, C5, [0, 1, 2, 3, 4, 0, 1], "C7 -> C5"),
        (C5, K3, [0, 1, 0, 1, 2], "C5 -> K3 (3-colouring)"),
        (K2, C5, [0, 1], "K2 -> C5"),
        (K2, K3, [0, 1], "K2 -> K3"),
        (C6, K3, [0, 1, 2, 0, 1, 2], "C6 -> K3"),
        (C4, K2, [0, 1, 0, 1], "C4 -> K2"),
    ]
    out = []
    for G, H, mp, note in pairs:
        chk = G.verify_homomorphism_to(H, mp)
        assert chk["ok"], (note, chk)
        out.append({"G": G, "H": H, "mapping": mp, "note": note})
    return out


def find_homomorphism(G: Graph, H: Graph):
    """Backtracking search for a strict edge-preserving map G -> H (small graphs)."""
    n = G.n
    mapping = [-1] * n
    order = sorted(range(n), key=lambda v: -G.degree(v))

    def rec(k: int) -> bool:
        if k == n:
            return True
        v = order[k]
        placed_nbrs = [u for u in G.neighbors(v) if mapping[u] != -1]
        if placed_nbrs:
            cand = set(H.neighbors(mapping[placed_nbrs[0]]))
            for u in placed_nbrs[1:]:
                cand &= set(H.neighbors(mapping[u]))
        else:
            cand = set(range(H.n))
        for w in sorted(cand):
            mapping[v] = w
            if rec(k + 1):
                return True
            mapping[v] = -1
        return False

    if rec(0):
        return mapping
    return None
