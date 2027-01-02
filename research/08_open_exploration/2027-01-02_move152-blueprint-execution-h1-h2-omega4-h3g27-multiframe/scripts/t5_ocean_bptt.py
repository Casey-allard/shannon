#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5A): Fast float64 Ocean simulator + exact reverse-mode adjoint (BPTT)
for optimizing deterministic private splits and full R^81 public completions.

Strictly single-threaded by default; reads pinned Ocean blobs read-only.
"""
import argparse
import json
import lzma
import sys
import time
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import numpy as np


SIGNS = list(product((-1, 0, 1), repeat=4))
IDX = {x: i for i, x in enumerate(SIGNS)}
ZERO_IDX = IDX[(0, 0, 0, 0)]
ONE_IDX = IDX[(1, 1, 1, 1)]
# Multiplication table: MUL_TBL[x, y] = idx(x * y)
MUL_TBL = np.zeros((81, 81), dtype=np.int32)
for i, x in enumerate(SIGNS):
    for j, y in enumerate(SIGNS):
        MUL_TBL[i, j] = IDX[tuple(a * b for a, b in zip(x, y))]

# Rotation permutation tables: ROT_PERM[q, old_idx] = new_idx where new_sign = old[q:] + old[:q]
ROT_PERM = np.zeros((4, 81), dtype=np.int32)
ROT_INV = np.zeros((4, 81), dtype=np.int32)
for q in range(4):
    for i, x in enumerate(SIGNS):
        ni = IDX[x[q:] + x[:q]]
        ROT_PERM[q, i] = ni
        ROT_INV[q, ni] = i

NEG0_MASK = np.array([x[0] < 0 for x in SIGNS], dtype=np.float64)
NEGL_MASK = np.array([x[-1] < 0 for x in SIGNS], dtype=np.float64)
NEGI_MASKS = np.array([[x[i] < 0 for x in SIGNS] for i in range(4)], dtype=np.float64)
FILTER_MASKS = np.zeros((4, 81), dtype=np.float64)
for v in range(4):
    for i, x in enumerate(SIGNS):
        if (x[0] == 1 if v < 2 else x[0] != 0) == (v % 2):
            FILTER_MASKS[v, i] = 1.0

PAIRS = ("pq", "rs", "uv")
FULL_LETTERS = sorted(set("BHVTIGXLRJKYZWADN*pqrsuv"))
L_IDX = {c: i for i, c in enumerate(FULL_LETTERS)}
N_LETTERS = len(FULL_LETTERS)


def freeze(t):
    return tuple(map(freeze, t)) if isinstance(t, list) else t


def build_join_table():
    cache_j = {}
    def get_join(modes, spine):
        key = (modes, spine)
        if key in cache_j:
            return cache_j[key]
        def side(j, second):
            if not modes:
                return ["IG", "GG"] if second else ["TG"]
            if modes[j]:
                return [PAIRS[j][second] + ("I" if j == 1 else "G")]
            return [letter + ("I" if j == 1 else "G") for letter in ("AD" if second else "N")]
        g, h = side(0, False), side(0, True)
        if modes:
            p, q = side(1, False), side(1, True)
            y, l = side(2, False), side(2, True)
        else:
            p, q, y, l = ["TI"], ["II", "GI"], g, h
        terms = {
            "B": ["BB", "HG", "VI", "DV", "AH"],
            "H": ["HT", "NV"],
            "V": ["VT", "NH"],
            "T": ["TT"] + h + q,
            "I": ["IT"] + g,
            "G": ["GT"] + p,
            "X": ["XT", "*I"] + h,
            "L": ["LT"] + h,
            "R": ["RT", "*I"],
            "J": ["JT", "*G"],
            "K": ["KT", "*I"],
            "Y": ["YT"] + y,
            "Z": ["ZT"] + l,
        }
        terms["W"] = terms["Z"] + terms["K"]
        if not modes:
            terms = {a: [b.translate(str.maketrans("NAD", "TIG")) for b in lst] for a, lst in terms.items()}
        if spine:
            terms.update(N=["NN", "AA", "AD", "DA", "DD"], A=["AN", "ND"], D=["DN", "NA"])
        # Compile as list of (out_idx, left_idx, right_idx)
        triples = []
        for a, lst in terms.items():
            ai = L_IDX[a]
            for li_c, ri_c in lst:
                triples.append((ai, L_IDX[li_c], L_IDX[ri_c]))
        cache_j[key] = triples
        return triples
    return get_join


class OceanEngine:
    def __init__(self, scratch_base: Path, repo_root: Path):
        self.doc = json.loads((scratch_base / "ocean/pairpass3/strongest.json").read_bytes())
        self.book = json.loads((scratch_base / "ocean/witness/schedule.json").read_bytes())
        self.wild, self.nodes, self.leaves, self.plans = json.loads((scratch_base / "atoms.json").read_bytes())
        m100 = repo_root / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard"
        self.ocean_terminal = json.loads((m100 / "data/ocean_terminal.json").read_bytes())
        keys, streams = json.loads(lzma.decompress((m100 / "artifacts/ocean_slots.json.xz").read_bytes()))
        self.series = {freeze(k): bytes(v) for k, v in zip(keys, streams, strict=True)}
        self.P = {(k, j): p for k, j, p in self.plans}
        self.sizes = [len(r) for r in self.book["routes"][0]]  # length 11 (last is 0)
        self.routes_last = self.book["routes"][-1]
        self.terminal_words = self.doc["inner"][0]
        self.get_join = build_join_table()
        self._init_static_geometry()
        self._compile_route_last_dag()

    def _init_static_geometry(self):
        exit_words = {700, 11554}
        base = {a: set(b) - exit_words for a, b in self.doc["seed"].items()}
        hits = Counter()
        for i in set.union(*base.values()):
            for p in product(*[[(i // u + e) % 7 * u for e in range(2)] for u in (1, 7, 49, 343, 2401)]):
                hits[sum(p)] += 1
        overlap_cells = {p for p, x in hits.items() if x > 1}
        def box_cells(i):
            cells = [0]
            for p in (1, 7, 49, 343, 2401):
                cells = [a + (i // p + b) % 7 * p for b in range(2) for a in cells]
            return cells
        escape = {i for i in set.union(*base.values()) if not (overlap_cells & set(box_cells(i)))}
        self.reference = base["N"] | base["A"] | base["D"]
        E_cells = set()
        for i in base["N"]:
            E_cells.update(box_cells(i))
        O_cells = set()
        for i in (base["A"] | base["D"]):
            O_cells.update(box_cells(i))
        prof_cache = {}
        def profile(i):
            if i in prof_cache:
                return prof_cache[i]
            x = i
            r = []
            for _ in range(4):
                bc = set(box_cells(x))
                r.append(int(bool(bc & E_cells)) - int(bool(bc & O_cells)))
                a, b, c, d, e = [x // p % 7 for p in (1, 7, 49, 343, 2401)]
                x = sum(p * (s % 7) for p, s in zip((1, 7, 49, 343, 2401), (4 - a, c + 5, 4 - e, -b, d + 2)))
            res = IDX[tuple(r)]
            prof_cache[i] = res
            return res

        # Atom counts (independent of rate)
        self.atom_counts = {}
        for a_ch in "ab":
            for enc in (False, True):
                x = {k: v - escape if enc else v for k, v in base.items()}
                if a_ch == "b":
                    x.update(A=x["D"], D=x["A"], H=x["V"], V=x["H"])
                x.update(
                    L=x["N"], T=x["N"], Z=x["N"], R=x["D"], G=x["D"], K=x["D"],
                    I=x["A"], Y=x["A"], W=x["N"] | x["D"], X=x["N"] | x["D"], J=x["N"] | x["A"]
                )
                arr = np.zeros(N_LETTERS, dtype=np.float64)
                for k, v in x.items():
                    arr[L_IDX[k]] = len(v)
                self.atom_counts[(a_ch, enc)] = arr

        # Leaf profile histograms (counts, multiplied by z later)
        self.leaf_counts = {}
        for i_str, L in self.leaves.items():
            vec = np.zeros(81, dtype=np.float64)
            for v in L:
                vec[profile(v)] += 1.0
            self.leaf_counts[int(i_str)] = vec
        self.ref_leaf_counts = np.zeros(81, dtype=np.float64)
        for v in self.reference:
            self.ref_leaf_counts[profile(v)] += 1.0

    def specs(self, k, j):
        tag, t = self.book["tables"][k - 1][j]
        if tag.split(".")[0] in ("base", "small"):
            return freeze(t)
        return (freeze(t[0][1]) if tag == "p" else None, freeze(t[1]), freeze(t[2]))

    def _compile_route_last_dag(self):
        """Compile topological DAGs for tree nodes and public nodes used in route[-1] + terminal."""
        # 1. Active (k, j) plans in routes[-1]
        self.active_plans = []
        self.plan_to_idx = {}
        self.slot_to_plan = {}  # k -> list of plan_idx for each slot in routes[-1][k-1]
        for k, js in enumerate(self.routes_last, 1):
            if not js:
                continue
            lst = []
            for j in js:
                if (k, j) not in self.plan_to_idx:
                    self.plan_to_idx[(k, j)] = len(self.active_plans)
                    self.active_plans.append((k, j))
                lst.append(self.plan_to_idx[(k, j)])
            self.slot_to_plan[k] = lst

        # 2. Width helper
        width_c = {}
        def get_w(t):
            if t not in width_c:
                width_c[t] = 1 if isinstance(t, str) else get_w(t[0]) + get_w(t[1])
            return width_c[t]
        self.get_w = get_w

        # 3. Compile tree DAG for all templates in active_plans + terminal (both original & ocean_terminal)
        self.tree_nodes = []  # list of (t, mode, enc)
        self.tree_id = {}
        self.tree_ops = []    # compiled ops
        self.split_keys = []  # ordered list of (t, mode, enc, p_char)
        self.split_key_id = {}
        self.split_key_width = []

        def reg_tree(t, mode="main", enc=True):
            key = (t, mode, enc)
            if key in self.tree_id:
                return self.tree_id[key]
            if isinstance(t, str):
                tid = len(self.tree_nodes)
                self.tree_nodes.append(key)
                self.tree_id[key] = tid
                self.tree_ops.append(("leaf", t, enc))
                return tid
            a, b, *slots = t
            if slots:
                la = reg_tree(a, "plain" if mode == "plain" else "spine", False)
                rb = reg_tree(b, "main" if mode == "main" else "plain", enc)
                wa = get_w(a)
                s_entries = []
                for (p_ch, q_ch), j_def in zip(PAIRS, slots):
                    if j_def != -1:
                        sk = (t, mode, enc, p_ch)
                        if sk not in self.split_key_id:
                            self.split_key_id[sk] = len(self.split_keys)
                            self.split_keys.append(sk)
                            self.split_key_width.append(wa)
                        s_entries.append((L_IDX[p_ch], L_IDX[q_ch], self.split_key_id[sk], j_def))
                modes_t = tuple(j != -1 for j in slots)
                triples = self.get_join(modes_t, mode != "main")
                tid = len(self.tree_nodes)
                self.tree_nodes.append(key)
                self.tree_id[key] = tid
                self.tree_ops.append(("join_slot", la, rb, wa, s_entries, triples))
                return tid
            else:
                la = reg_tree(a, "main", True)
                rb = reg_tree(b, "main", True)
                triples = self.get_join((), False)
                tid = len(self.tree_nodes)
                self.tree_nodes.append(key)
                self.tree_id[key] = tid
                self.tree_ops.append(("join_plain", la, rb, triples))
                return tid

        self.plan_tree_ids = []
        for k, j in self.active_plans:
            sp = self.specs(k, j)
            self.plan_tree_ids.append([reg_tree(t) if t is not None else -1 for t in sp])

        self.term_frozen = freeze(self.ocean_terminal)
        self.term_tree_ids = [reg_tree(t) for t in self.term_frozen]
        # Track which split keys appear in terminal vs plan
        self.term_tid_set = set()
        def mark_sub(tid):
            if tid in self.term_tid_set:
                return
            self.term_tid_set.add(tid)
            op = self.tree_ops[tid]
            if op[0] in ("join_slot", "join_plain"):
                mark_sub(op[1]); mark_sub(op[2])
        for tid in self.term_tree_ids:
            mark_sub(tid)

        # 4. Compile public node DAG for all rows in active_plans
        self.pub_nodes = []  # original node id
        self.pub_id = {}
        self.pub_ops = []    # compiled ops
        def reg_node(orig_i):
            if orig_i in self.pub_id:
                return self.pub_id[orig_i]
            if orig_i == self.wild:
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("wild",))
                return pid
            if orig_i in self.leaf_counts:
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("leaf", orig_i))
                return pid
            op, t = self.nodes[orig_i]
            if op == "sum":
                ch = [reg_node(j) for j in t]
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("sum", ch))
                return pid
            elif op == "product":
                c0, c1 = reg_node(t[0]), reg_node(t[1])
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("product", c0, c1))
                return pid
            elif op == "filter":
                c0 = reg_node(t[0])
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("filter", c0, t[1]))
                return pid
            else:
                k_c, j_c, q_c = t
                pid = len(self.pub_nodes); self.pub_nodes.append(orig_i); self.pub_id[orig_i] = pid
                self.pub_ops.append(("call", k_c, j_c, int(op == "call"), q_c))
                return pid

        self.plan_rows = []
        for k, j in self.active_plans:
            rows = []
            for w, orig_i in self.P[(k, j)]:
                rows.append((tuple(L_IDX[c] for c in w), reg_node(orig_i)))
            self.plan_rows.append(rows)

        # Compile baseline continuations table for active_plans: dict[(p_idx, n, x_idx)] -> (a, q)
        self.base_cont = []
        for p_idx, (k, j) in enumerate(self.active_plans):
            pol = self.book["continuations"][k - 1][j]
            arr = {}
            for n in range(1, k + 1):
                opts = pol.get(str(n), {})
                aq_n = []
                for xi, x in enumerate(SIGNS):
                    j0 = self.book["fill"][n - 1] if x[0] == 1 else (-1 if x[0] == -1 else -2)
                    a, q = opts.get(str(xi), (j0, 0))
                    aq_n.append((a, q))
                arr[n] = aq_n
            self.base_cont.append(arr)

        # Map ocean_slots series into array (n_split_keys, 1182)
        self.series_arr = np.zeros((len(self.split_keys), 1182), dtype=np.int16)
        for sid, sk in enumerate(self.split_keys):
            self.series_arr[sid] = np.frombuffer(self.series[sk], dtype=np.uint8)

        # Terminal word letter indices
        self.term_word_idx = [tuple(L_IDX[c] for c in w) for w in self.terminal_words]
        print(f"[OceanEngine] Compiled: {len(self.active_plans)} active plans, {len(self.tree_nodes)} tree nodes, "
              f"{len(self.split_keys)} split keys, {len(self.pub_nodes)} pub nodes.", flush=True)

    def set_rate(self, rate_float: float):
        unit = rate_float ** (-5)
        def prefix_f(price, n, cap):
            v = price
            for _ in range(cap):
                v = price + price * n * v
            return v
        z = prefix_f(unit, 2, 12)
        extra = prefix_f(z, 30, 20)
        self.rate = rate_float
        self.z = z
        self.extra = extra
        self.atom_vals = {}
        for (a_ch, enc), cnts in self.atom_counts.items():
            v = cnts * (extra if enc else z)
            v[L_IDX["*"]] = 1.0
            self.atom_vals[(a_ch, enc)] = v
        self.leaf_vals = {i: vec * z for i, vec in self.leaf_counts.items()}
        self.ref_leaf = self.ref_leaf_counts * z
        self.initial = {}
        v = np.zeros(81, dtype=np.float64); v[ONE_IDX] = 1.0
        self.initial[0] = v
        for k in range(1, 12):
            self.initial[k] = self.combine(self.initial[k - 1], self.ref_leaf)

    @staticmethod
    def combine(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        nzA = np.nonzero(A)[0]
        nzB = np.nonzero(B)[0]
        out = np.zeros(81, dtype=np.float64)
        if len(nzA) == 0 or len(nzB) == 0:
            return out
        # Outer product into MUL_TBL
        vals = np.outer(A[nzA], B[nzB]).ravel()
        idxs = MUL_TBL[np.ix_(nzA, nzB)].ravel()
        np.add.at(out, idxs, vals)
        return out

    def compute_round_0_to_99(self):
        """Run exact rounds 0..99 using book['routes'][i] and original book['tables']/continuations."""
        # Use direct cached dict simulation (only 100 rounds, fast)
        current = {k: [self.initial[k].copy() for _ in range(self.sizes[k - 1])] for k in range(1, 11)}
        for r in range(100):
            routes = self.book["routes"][r]
            tree_cache = {}
            def eval_tree(t, mode="main", enc=True):
                key = (t, mode, enc)
                if key in tree_cache:
                    return tree_cache[key]
                if isinstance(t, str):
                    res = self.atom_vals[(t, enc)]
                    tree_cache[key] = res
                    return res
                a, b, *slots = t
                if slots:
                    left = eval_tree(a, "plain" if mode == "plain" else "spine", False).copy()
                    right = eval_tree(b, "main" if mode == "main" else "plain", enc)
                    wa = self.get_w(a)
                    for (p_ch, q_ch), j in zip(PAIRS, slots):
                        if j != -1:
                            h = current[wa][j]
                            tot = float(h.sum())
                            v = float(np.dot(h, NEG0_MASK))
                            left[L_IDX[p_ch]] = tot - v
                            left[L_IDX[q_ch]] = v
                    triples = self.get_join(tuple(j != -1 for j in slots), mode != "main")
                else:
                    left = eval_tree(a, "main", True)
                    right = eval_tree(b, "main", True)
                    triples = self.get_join((), False)
                out = np.zeros(N_LETTERS, dtype=np.float64)
                out[L_IDX["*"]] = 1.0
                for ai, li, ri in triples:
                    out[ai] += left[li] * right[ri]
                tree_cache[key] = out
                return out

            node_cache = {}
            def eval_node(orig_i):
                if orig_i in node_cache:
                    return node_cache[orig_i]
                if orig_i == self.wild:
                    v = np.zeros(81, dtype=np.float64); v[ONE_IDX] = 1.0
                    res = {0: v}
                    node_cache[orig_i] = res; return res
                if orig_i in self.leaf_vals:
                    res = {1: self.leaf_vals[orig_i]}
                    node_cache[orig_i] = res; return res
                op, t = self.nodes[orig_i]
                out = {}
                if op == "sum":
                    for j in t:
                        for d, h in eval_node(j).items():
                            if d in out: out[d] = out[d] + h
                            else: out[d] = h.copy()
                elif op == "product":
                    A_d = eval_node(t[0]); B_d = eval_node(t[1])
                    for d, A in A_d.items():
                        for e, B in B_d.items():
                            c = self.combine(A, B)
                            if d + e in out: out[d + e] = out[d + e] + c
                            else: out[d + e] = c
                elif op == "filter":
                    j, v_f = t
                    m = FILTER_MASKS[v_f]
                    for d, h in eval_node(j).items():
                        out[d] = h * m
                else:
                    k_c, j_c, q_c = t
                    h = current[k_c][j_c]
                    if op == "call":
                        h = h[ROT_INV[1]]
                    mask = NEGL_MASK if q_c == 1 else (1.0 - NEGL_MASK)
                    out[k_c] = h * mask
                node_cache[orig_i] = out
                return out

            slot_cache = {}
            def eval_slot(k, j):
                if (k, j) in slot_cache:
                    return slot_cache[(k, j)]
                sp = self.specs(k, j)
                star_col = np.zeros(N_LETTERS, dtype=np.float64); star_col[L_IDX["*"]] = 1.0
                cols = [eval_tree(t) if t is not None else star_col for t in sp]
                pol = self.book["continuations"][k - 1][j]
                raw = {}
                for w, orig_i in self.P[(k, j)]:
                    a = 1.0
                    for col, ch in zip(cols, w):
                        a *= col[L_IDX[ch]]
                    for d, h in eval_node(orig_i).items():
                        n = k - d
                        if n in raw: raw[n] = raw[n] + a * h
                        else: raw[n] = a * h
                out = np.zeros(81, dtype=np.float64)
                for n, R in raw.items():
                    if n == 0:
                        out += R; continue
                    opts = pol.get(str(n), {})
                    groups = {}
                    nz = np.nonzero(R)[0]
                    for xi in nz:
                        x = SIGNS[xi]
                        j0 = self.book["fill"][n - 1] if x[0] == 1 else (-1 if x[0] == -1 else -2)
                        a_c, q_c = opts.get(str(xi), (j0, 0))
                        g = groups.get((a_c, q_c))
                        if g is None:
                            g = np.zeros(81, dtype=np.float64)
                            groups[(a_c, q_c)] = g
                        g[xi] = R[xi]
                    for (a_c, q_c), part in groups.items():
                        if a_c == -2:
                            out[ZERO_IDX] += part.sum()
                        else:
                            src = self.initial[n] if a_c == -1 else current[n][a_c]
                            if q_c: src = src[ROT_INV[q_c]]
                            out += self.combine(part, src)
                slot_cache[(k, j)] = out
                return out

            current = {k: [eval_slot(k, j) for j in js] for k, js in enumerate(routes, 1) if js}
        return current

    def _split_tables(self, current, use_hull=False):
        """Return tot_arr[k], neg0_arr[k] for k=1..10 (with optional hull)."""
        tot = {}
        neg0 = {}
        for k in range(1, 11):
            H = np.stack(current[k], axis=0)  # (S_k, 81)
            t_k = H.sum(axis=1)
            all_negs = H @ NEGI_MASKS.T  # (S_k, 4)
            v_k = all_negs[:, 0]
            if use_hull:
                # Upper concave envelope of (max_i neg_i, tot)
                xs = all_negs.max(axis=1)
                pts = {}
                for x, y in zip(xs, t_k):
                    pts[x] = max(pts.get(x, 0.0), y)
                hull = []
                for x, y in sorted(pts.items()):
                    while len(hull) >= 2:
                        (c, d), (a, b) = hull[-2:]
                        if (b - d) * (x - a) > (y - b) * (a - c):
                            break
                        hull.pop()
                    hull.append((x, y))
                new_t = t_k.copy()
                for idx_s, v in enumerate(v_k):
                    best = max((y for x, y in hull if x >= v), default=t_k[idx_s])
                    for (a, b), (x, y) in zip(hull, hull[1:]):
                        if a < v < x:
                            best = max(best, b + (y - b) * (v - a) / (x - a))
                    new_t[idx_s] = max(t_k[idx_s], best)
                t_k = new_t
            tot[k] = t_k
            neg0[k] = v_k
        return tot, neg0

    def forward_step(self, current, split_choice, cont_table, use_hull=False, save_cache=False):
        """Execute ONE compiled round on routes[-1] using split_choice[sid] and cont_table[p_idx][n][xi]=(a,q)."""
        tot, neg0 = self._split_tables(current, use_hull=use_hull)
        # 1. Evaluate all tree nodes
        n_t = len(self.tree_nodes)
        T_vals = [None] * n_t
        for tid, op in enumerate(self.tree_ops):
            kind = op[0]
            if kind == "leaf":
                T_vals[tid] = self.atom_vals[(op[1], op[2])]
            elif kind == "join_plain":
                L = T_vals[op[1]]; R = T_vals[op[2]]
                out = np.zeros(N_LETTERS, dtype=np.float64); out[L_IDX["*"]] = 1.0
                for ai, li, ri in op[3]:
                    out[ai] += L[li] * R[ri]
                T_vals[tid] = out
            else:  # join_slot
                _, la, rb, wa, s_entries, triples = op
                L = T_vals[la].copy()
                R = T_vals[rb]
                tw, vw = tot[wa], neg0[wa]
                for pi, qi, sid, _ in s_entries:
                    j = int(split_choice[sid])
                    L[pi] = tw[j] - vw[j]
                    L[qi] = vw[j]
                out = np.zeros(N_LETTERS, dtype=np.float64); out[L_IDX["*"]] = 1.0
                for ai, li, ri in triples:
                    out[ai] += L[li] * R[ri]
                T_vals[tid] = out

        # 2. Evaluate all public nodes
        n_p = len(self.pub_nodes)
        N_vals = [None] * n_p
        for pid, op in enumerate(self.pub_ops):
            kind = op[0]
            if kind == "wild":
                v = np.zeros(81, dtype=np.float64); v[ONE_IDX] = 1.0
                N_vals[pid] = {0: v}
            elif kind == "leaf":
                N_vals[pid] = {1: self.leaf_vals[op[1]]}
            elif kind == "sum":
                out = {}
                for cid in op[1]:
                    for d, h in N_vals[cid].items():
                        if d in out: out[d] = out[d] + h
                        else: out[d] = h.copy()
                N_vals[pid] = out
            elif kind == "product":
                A_d = N_vals[op[1]]; B_d = N_vals[op[2]]
                out = {}
                for d, A in A_d.items():
                    for e, B in B_d.items():
                        c = self.combine(A, B)
                        if d + e in out: out[d + e] = out[d + e] + c
                        else: out[d + e] = c
                N_vals[pid] = out
            elif kind == "filter":
                m = FILTER_MASKS[op[2]]
                N_vals[pid] = {d: h * m for d, h in N_vals[op[1]].items()}
            else:  # call
                _, k_c, j_c, is_rot, q_c = op
                h = current[k_c][j_c]
                if is_rot:
                    h = h[ROT_INV[1]]
                mask = NEGL_MASK if q_c == 1 else (1.0 - NEGL_MASK)
                N_vals[pid] = {k_c: h * mask}

        # 3. Evaluate all 262 active plans
        star_col = np.zeros(N_LETTERS, dtype=np.float64); star_col[L_IDX["*"]] = 1.0
        plan_out = [None] * len(self.active_plans)
        raw_saved = [None] * len(self.active_plans) if save_cache else None
        for p_idx, (k, j) in enumerate(self.active_plans):
            tids = self.plan_tree_ids[p_idx]
            cols = [T_vals[tid] if tid >= 0 else star_col for tid in tids]
            raw = {}
            for w_idx, pid in self.plan_rows[p_idx]:
                a = 1.0
                for col, li in zip(cols, w_idx):
                    a *= col[li]
                for d, h in N_vals[pid].items():
                    n = k - d
                    if n in raw: raw[n] = raw[n] + a * h
                    else: raw[n] = a * h
            if save_cache:
                raw_saved[p_idx] = raw
            out = np.zeros(81, dtype=np.float64)
            pol = cont_table[p_idx]
            for n, R in raw.items():
                if n == 0:
                    out += R; continue
                aq_n = pol[n]
                groups = {}
                nz = np.nonzero(R)[0]
                for xi in nz:
                    aq = aq_n[xi]
                    g = groups.get(aq)
                    if g is None:
                        g = np.zeros(81, dtype=np.float64)
                        groups[aq] = g
                    g[xi] = R[xi]
                for (a_c, q_c), part in groups.items():
                    if a_c == -2:
                        out[ZERO_IDX] += part.sum()
                    else:
                        src = self.initial[n] if a_c == -1 else current[n][a_c]
                        if q_c: src = src[ROT_INV[q_c]]
                        out += self.combine(part, src)
            plan_out[p_idx] = out

        nxt = {k: [plan_out[p_idx] for p_idx in self.slot_to_plan[k]] for k in range(1, 11)}
        if save_cache:
            return nxt, (current, tot, neg0, T_vals, N_vals, raw_saved)
        return nxt

    def eval_terminal(self, current, split_choice, use_hull=False, want_grad=False):
        """Evaluate terminal forest value (and optionally exact adjoint wrt current & optimal terminal split_choice)."""
        tot, neg0 = self._split_tables(current, use_hull=use_hull)
        n_t = len(self.tree_nodes)
        T_vals = [None] * n_t
        for tid in range(n_t):
            if tid not in self.term_tid_set:
                continue
            op = self.tree_ops[tid]
            kind = op[0]
            if kind == "leaf":
                T_vals[tid] = self.atom_vals[(op[1], op[2])]
            elif kind == "join_plain":
                L = T_vals[op[1]]; R = T_vals[op[2]]
                out = np.zeros(N_LETTERS, dtype=np.float64); out[L_IDX["*"]] = 1.0
                for ai, li, ri in op[3]:
                    out[ai] += L[li] * R[ri]
                T_vals[tid] = out
            else:
                _, la, rb, wa, s_entries, triples = op
                L = T_vals[la].copy(); R = T_vals[rb]
                tw, vw = tot[wa], neg0[wa]
                for pi, qi, sid, _ in s_entries:
                    j = int(split_choice[sid])
                    L[pi] = tw[j] - vw[j]
                    L[qi] = vw[j]
                out = np.zeros(N_LETTERS, dtype=np.float64); out[L_IDX["*"]] = 1.0
                for ai, li, ri in triples:
                    out[ai] += L[li] * R[ri]
                T_vals[tid] = out

        C = [T_vals[tid] for tid in self.term_tree_ids]
        val = 0.0
        for w0, w1, w2 in self.term_word_idx:
            val += C[0][w0] * C[1][w1] * C[2][w2]
        if not want_grad:
            return val - 1.0

        # Backprop through terminal forest
        gT = [None] * n_t
        for tid in self.term_tid_set:
            gT[tid] = np.zeros(N_LETTERS, dtype=np.float64)
        t0, t1, t2 = self.term_tree_ids
        for w0, w1, w2 in self.term_word_idx:
            v0, v1, v2 = C[0][w0], C[1][w1], C[2][w2]
            gT[t0][w0] += v1 * v2
            gT[t1][w1] += v0 * v2
            gT[t2][w2] += v0 * v1

        g_curr = {k: [np.zeros(81, dtype=np.float64) for _ in range(self.sizes[k - 1])] for k in range(1, 11)}
        split_grads = {}  # sid -> (gp, gq)
        for tid in range(n_t - 1, -1, -1):
            if tid not in self.term_tid_set:
                continue
            g_out = gT[tid]
            op = self.tree_ops[tid]
            kind = op[0]
            if kind == "leaf":
                continue
            elif kind == "join_plain":
                la, rb, triples = op[1], op[2], op[3]
                L, R = T_vals[la], T_vals[rb]
                gL, gR = gT[la], gT[rb]
                for ai, li, ri in triples:
                    go = g_out[ai]
                    if go != 0.0:
                        gL[li] += go * R[ri]
                        gR[ri] += go * L[li]
            else:
                _, la, rb, wa, s_entries, triples = op
                L = T_vals[la].copy(); R = T_vals[rb]
                tw, vw = tot[wa], neg0[wa]
                for pi, qi, sid, _ in s_entries:
                    j = int(split_choice[sid])
                    L[pi] = tw[j] - vw[j]
                    L[qi] = vw[j]
                gL_loc = np.zeros(N_LETTERS, dtype=np.float64)
                gR = gT[rb]
                for ai, li, ri in triples:
                    go = g_out[ai]
                    if go != 0.0:
                        gL_loc[li] += go * R[ri]
                        gR[ri] += go * L[li]
                for pi, qi, sid, _ in s_entries:
                    gp, gq = gL_loc[pi], gL_loc[qi]
                    gL_loc[pi] = 0.0; gL_loc[qi] = 0.0
                    prev_g = split_grads.get(sid)
                    split_grads[sid] = (gp, gq) if prev_g is None else (prev_g[0] + gp, prev_g[1] + gq)
                    j = int(split_choice[sid])
                    # d(tot - neg0)/dh = 1 - NEG0_MASK; d(neg0)/dh = NEG0_MASK
                    g_curr[wa][j] += gp * (1.0 - NEG0_MASK) + gq * NEG0_MASK
                gT[la] += gL_loc
        return val - 1.0, g_curr, split_grads

    def backward_step(self, cache_tuple, split_choice, cont_table, g_next):
        """Exact reverse-mode adjoint of one deterministic (no-hull) forward_step.
        Returns (g_prev, split_grads, best_cont_updates)."""
        current, tot, neg0, T_vals, N_vals, raw_saved = cache_tuple
        # Sum g_next into g_plan (262 vectors)
        g_plan = [np.zeros(81, dtype=np.float64) for _ in range(len(self.active_plans))]
        for k in range(1, 11):
            for p_idx, g_vec in zip(self.slot_to_plan[k], g_next[k]):
                g_plan[p_idx] += g_vec

        g_prev = {k: [np.zeros(81, dtype=np.float64) for _ in range(self.sizes[k - 1])] for k in range(1, 11)}
        # Prebuild rotated candidate banks for exact R^81 argmax per width n=1..10
        # cand_H[n] has shape (4*(S_n+1), 81): index 4*(a+1)+q for a in -1..S_n-1, q in 0..3
        cand_H = {}
        for n in range(1, 11):
            rows = []
            for a in range(-1, self.sizes[n - 1]):
                src = self.initial[n] if a == -1 else current[n][a]
                for q in range(4):
                    rows.append(src if q == 0 else src[ROT_INV[q]])
            cand_H[n] = np.stack(rows, axis=0)  # (4*(S_n+1), 81)

        gT = [np.zeros(N_LETTERS, dtype=np.float64) for _ in range(len(self.tree_nodes))]
        gN = [{d: np.zeros(81, dtype=np.float64) for d in N_vals[pid]} for pid in range(len(self.pub_nodes))]
        star_col = np.zeros(N_LETTERS, dtype=np.float64); star_col[L_IDX["*"]] = 1.0

        best_cont = [None] * len(self.active_plans)
        for p_idx, (k, j) in enumerate(self.active_plans):
            gp = g_plan[p_idx]
            if not np.any(gp):
                best_cont[p_idx] = cont_table[p_idx]
                continue
            # Build S_mat[x, y] = gp[MUL_TBL[x, y]]  (81 x 81)
            S_mat = gp[MUL_TBL]
            raw = raw_saved[p_idx]
            pol = cont_table[p_idx]
            new_pol = {n: list(pol[n]) for n in range(1, k + 1)}
            g_raw = {}
            for n, R in raw.items():
                if n == 0:
                    g_raw[0] = gp
                    continue
                # Score ALL (a, q) for ALL 81 sign classes (even when R[xi]==0, dL/dR[xi] != 0!)
                scores_all = S_mat @ cand_H[n].T  # (81, 4*(S_n+1))
                zero_score = gp[ZERO_IDX]
                best_idx = scores_all.argmax(axis=1)
                best_val = scores_all[np.arange(81), best_idx]
                aq_n = pol[n]
                gr = np.empty(81, dtype=np.float64)
                for xi in range(81):
                    # Record exact R^81 argmax
                    if zero_score >= best_val[xi]:
                        new_pol[n][xi] = (-2, 0)
                    else:
                        bi = int(best_idx[xi])
                        new_pol[n][xi] = (bi // 4 - 1, bi % 4)
                    # Backprop through CURRENT choice (a_c, q_c)
                    a_c, q_c = aq_n[xi]
                    if a_c == -2:
                        gr[xi] = zero_score
                    else:
                        ci = 4 * (a_c + 1) + q_c
                        gr[xi] = scores_all[xi, ci]
                        r_val = R[xi]
                        if a_c >= 0 and r_val != 0.0:
                            g_rot = r_val * S_mat[xi]
                            if q_c == 0:
                                g_prev[n][a_c] += g_rot
                            else:
                                g_prev[n][a_c] += g_rot[ROT_PERM[q_c]]
                g_raw[n] = gr
            best_cont[p_idx] = new_pol

            # Backprop through P[k, j] rows
            tids = self.plan_tree_ids[p_idx]
            cols = [T_vals[tid] if tid >= 0 else star_col for tid in tids]
            for w_idx, pid in self.plan_rows[p_idx]:
                # Forward scalar a
                m = len(w_idx)
                vals_w = [cols[c_i][li] for c_i, li in enumerate(w_idx)]
                a = 1.0
                for v in vals_w:
                    a *= v
                g_a = 0.0
                for d, h in N_vals[pid].items():
                    gr = g_raw[k - d]
                    g_a += float(np.dot(h, gr))
                    if a != 0.0:
                        gN[pid][d] += a * gr
                if g_a != 0.0:
                    for c_i, li in enumerate(w_idx):
                        tid = tids[c_i]
                        if tid >= 0:
                            prod_other = 1.0
                            for c_j in range(m):
                                if c_j != c_i:
                                    prod_other *= vals_w[c_j]
                            gT[tid][li] += g_a * prod_other

        # Backprop through public node DAG
        for pid in range(len(self.pub_nodes) - 1, -1, -1):
            g_dict = gN[pid]
            if not any(np.any(v) for v in g_dict.values()):
                continue
            op = self.pub_ops[pid]
            kind = op[0]
            if kind in ("wild", "leaf"):
                continue
            elif kind == "sum":
                for cid in op[1]:
                    for d, gv in g_dict.items():
                        if d in gN[cid]:
                            gN[cid][d] += gv
            elif kind == "product":
                c0, c1 = op[1], op[2]
                A_d, B_d = N_vals[c0], N_vals[c1]
                for d, A in A_d.items():
                    nzA = np.nonzero(A)[0]
                    if len(nzA) == 0: continue
                    for e, B in B_d.items():
                        nzB = np.nonzero(B)[0]
                        if len(nzB) == 0: continue
                        gv = g_dict[d + e]
                        if not np.any(gv): continue
                        # gv[MUL_TBL[i, j]]
                        M_sub = gv[MUL_TBL[np.ix_(nzA, nzB)]]
                        gN[c0][d][nzA] += M_sub @ B[nzB]
                        gN[c1][e][nzB] += A[nzA] @ M_sub
            elif kind == "filter":
                m = FILTER_MASKS[op[2]]
                cid = op[1]
                for d, gv in g_dict.items():
                    gN[cid][d] += gv * m
            else:  # call
                _, k_c, j_c, is_rot, q_c = op
                gv = g_dict[k_c]
                mask = NEGL_MASK if q_c == 1 else (1.0 - NEGL_MASK)
                gm = gv * mask
                if is_rot:
                    gm = gm[ROT_PERM[1]]
                g_prev[k_c][j_c] += gm

        # Backprop through tree DAG
        split_grads = {}
        for tid in range(len(self.tree_nodes) - 1, -1, -1):
            g_out = gT[tid]
            if not np.any(g_out):
                continue
            op = self.tree_ops[tid]
            kind = op[0]
            if kind == "leaf":
                continue
            elif kind == "join_plain":
                la, rb, triples = op[1], op[2], op[3]
                L, R = T_vals[la], T_vals[rb]
                gL, gR = gT[la], gT[rb]
                for ai, li, ri in triples:
                    go = g_out[ai]
                    if go != 0.0:
                        gL[li] += go * R[ri]
                        gR[ri] += go * L[li]
            else:
                _, la, rb, wa, s_entries, triples = op
                L = T_vals[la].copy(); R = T_vals[rb]
                tw, vw = tot[wa], neg0[wa]
                for pi, qi, sid, _ in s_entries:
                    j = int(split_choice[sid])
                    L[pi] = tw[j] - vw[j]
                    L[qi] = vw[j]
                gL_loc = np.zeros(N_LETTERS, dtype=np.float64)
                gR = gT[rb]
                for ai, li, ri in triples:
                    go = g_out[ai]
                    if go != 0.0:
                        gL_loc[li] += go * R[ri]
                        gR[ri] += go * L[li]
                for pi, qi, sid, _ in s_entries:
                    gp_s, gq_s = gL_loc[pi], gL_loc[qi]
                    gL_loc[pi] = 0.0; gL_loc[qi] = 0.0
                    prev_g = split_grads.get(sid)
                    split_grads[sid] = (gp_s, gq_s) if prev_g is None else (prev_g[0] + gp_s, prev_g[1] + gq_s)
                    j = int(split_choice[sid])
                    g_prev[wa][j] += gp_s * (1.0 - NEG0_MASK) + gq_s * NEG0_MASK
                gT[la] += gL_loc

        return g_prev, split_grads, best_cont

    def best_splits_from_grads(self, current, split_grads, default_splits):
        tot, neg0 = self._split_tables(current, use_hull=False)
        out = default_splits.copy()
        for sid, (gp, gq) in split_grads.items():
            wa = self.split_key_width[sid]
            scores = gp * (tot[wa] - neg0[wa]) + gq * neg0[wa]
            out[sid] = int(np.argmax(scores))
        return out


    def export_dag(self, out_path: Path, rate0: float, dr: float = 1e-8):
        """Export compiled routes[-1] DAG + cur100(rate0) + d(cur100)/dr for ultra-fast C++17 BPTT."""
        self.set_rate(rate0)
        cur0 = self.compute_round_0_to_99()
        self.set_rate(rate0 + dr)
        cur1 = self.compute_round_0_to_99()
        self.set_rate(rate0)
        # Collect compact binary/text representation
        with open(out_path, "w") as f:
            f.write(f"{rate0:.17g} {dr:.17g}\n")
            # Sizes for k=1..10
            f.write(" ".join(str(self.sizes[k - 1]) for k in range(1, 11)) + "\n")
            # MUL_TBL (81x81)
            for i in range(81):
                f.write(" ".join(str(int(MUL_TBL[i, j])) for j in range(81)) + "\n")
            # ROT_INV (4x81) and ROT_PERM (4x81)
            for q in range(4):
                f.write(" ".join(str(int(ROT_INV[q, i])) for i in range(81)) + "\n")
            for q in range(4):
                f.write(" ".join(str(int(ROT_PERM[q, i])) for i in range(81)) + "\n")
            # NEGI_MASKS (4x81) and NEGL_MASK (81) and FILTER_MASKS (4x81)
            for q in range(4):
                f.write(" ".join(str(int(NEGI_MASKS[q, i])) for i in range(81)) + "\n")
            f.write(" ".join(str(int(NEGL_MASK[i])) for i in range(81)) + "\n")
            for v in range(4):
                f.write(" ".join(str(int(FILTER_MASKS[v, i])) for i in range(81)) + "\n")
            f.write(f"{ZERO_IDX} {ONE_IDX} {N_LETTERS} {L_IDX['*']}\n")
            # Atom counts (4 arrays: (a,0), (a,1), (b,0), (b,1))
            for a_ch in ("a", "b"):
                for enc in (False, True):
                    f.write(" ".join(str(int(x)) for x in self.atom_counts[(a_ch, enc)]) + "\n")
            # Leaf counts
            leaf_ids = sorted(self.leaf_counts.keys())
            leaf_id_map = {oid: idx_l for idx_l, oid in enumerate(leaf_ids)}
            f.write(f"{len(leaf_ids)}\n")
            for oid in leaf_ids:
                f.write(" ".join(str(int(x)) for x in self.leaf_counts[oid]) + "\n")
            f.write(" ".join(str(int(x)) for x in self.ref_leaf_counts) + "\n")
            # Tree ops
            f.write(f"{len(self.tree_ops)}\n")
            for tid, op in enumerate(self.tree_ops):
                in_term = 1 if tid in self.term_tid_set else 0
                if op[0] == "leaf":
                    aid = (0 if op[1] == "a" else 2) + (1 if op[2] else 0)
                    f.write(f"0 {in_term} {aid}\n")
                elif op[0] == "join_plain":
                    _, la, rb, triples = op
                    f.write(f"1 {in_term} {la} {rb} {len(triples)}")
                    for ai, li, ri in triples:
                        f.write(f" {ai} {li} {ri}")
                    f.write("\n")
                else:
                    _, la, rb, wa, s_entries, triples = op
                    f.write(f"2 {in_term} {la} {rb} {wa} {len(s_entries)}")
                    for pi, qi, sid, jdef in s_entries:
                        f.write(f" {pi} {qi} {sid} {jdef}")
                    f.write(f" {len(triples)}")
                    for ai, li, ri in triples:
                        f.write(f" {ai} {li} {ri}")
                    f.write("\n")
            # Split keys widths & series_arr (n_sk x 1182)
            f.write(f"{len(self.split_keys)} 1182\n")
            f.write(" ".join(str(w) for w in self.split_key_width) + "\n")
            for sid in range(len(self.split_keys)):
                f.write(" ".join(str(int(x)) for x in self.series_arr[sid]) + "\n")
            # Pub ops
            f.write(f"{len(self.pub_ops)}\n")
            for op in self.pub_ops:
                if op[0] == "wild":
                    f.write("0\n")
                elif op[0] == "leaf":
                    f.write(f"1 {leaf_id_map[op[1]]}\n")
                elif op[0] == "sum":
                    f.write(f"2 {len(op[1])} " + " ".join(str(c) for c in op[1]) + "\n")
                elif op[0] == "product":
                    f.write(f"3 {op[1]} {op[2]}\n")
                elif op[0] == "filter":
                    f.write(f"4 {op[1]} {op[2]}\n")
                else:  # call
                    f.write(f"5 {op[1]} {op[2]} {op[3]} {op[4]}\n")
            # Active plans (262)
            f.write(f"{len(self.active_plans)}\n")
            for p_idx, (k, j) in enumerate(self.active_plans):
                tids = self.plan_tree_ids[p_idx]
                rows = self.plan_rows[p_idx]
                f.write(f"{k} {j} {len(tids)} " + " ".join(str(t) for t in tids) + f" {len(rows)}\n")
                for w_idx, pid in rows:
                    f.write(f"{len(w_idx)} " + " ".join(str(c) for c in w_idx) + f" {pid}\n")
                # Base continuations for n=1..k, xi=0..80
                pol = self.base_cont[p_idx]
                for n in range(1, k + 1):
                    f.write(" ".join(f"{a} {q}" for a, q in pol[n]) + "\n")
            # slot_to_plan for k=1..10
            for k in range(1, 11):
                f.write(" ".join(str(p) for p in self.slot_to_plan[k]) + "\n")
            # Terminal tree ids & terminal words
            f.write(" ".join(str(t) for t in self.term_tree_ids) + "\n")
            f.write(f"{len(self.term_word_idx)}\n")
            for w0, w1, w2 in self.term_word_idx:
                f.write(f"{w0} {w1} {w2}\n")
            # cur100 at rate0 and rate0 + dr
            for cur_obj in (cur0, cur1):
                for k in range(1, 11):
                    for s in range(self.sizes[k - 1]):
                        f.write(" ".join(f"{x:.17g}" for x in cur_obj[k][s]) + "\n")
        print(f"Exported DAG to {out_path} ({out_path.stat().st_size / (1024*1024):.2f} MB)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", default="/home/callard/shannon/scratch/phase.GYOdWJKI")
    ap.add_argument("--repo", default="/home/callard/shannon")
    ap.add_argument("--rate", type=float, default=3.258858884021)
    ap.add_argument("--mode", choices=["sanity", "export_dag"], default="sanity")
    ap.add_argument("--out", default="/home/callard/shannon/scratch/move152_t5/ocean_dag.txt")
    args = ap.parse_args()

    t0 = time.monotonic()
    eng = OceanEngine(Path(args.scratch), Path(args.repo))
    if args.mode == "export_dag":
        eng.export_dag(Path(args.out), args.rate)
        return
    eng.set_rate(args.rate)
    cur100 = eng.compute_round_0_to_99()
    print(f"Round 0..99 computed in {time.monotonic()-t0:.2f}s", flush=True)

    if args.mode == "sanity":
        # 1. Verify exact reproduction of Move 101 OCEAN_HULL at depth=1250
        cur = {k: [v.copy() for v in lst] for k, lst in cur100.items()}
        for turn in range(1150):
            cur = eng.forward_step(cur, eng.series_arr[:, turn], eng.base_cont, use_hull=True)
        m_hull_1250 = eng.eval_terminal(cur, eng.series_arr[:, 1149], use_hull=True)
        print(f"[SANITY] M101 hull depth=1250 margin = {m_hull_1250:.15e} (ref +2.071994088406e-05, diff={abs(m_hull_1250-2.071994088406361e-5):.3e})", flush=True)

        # 2. Check terminal optimal split on cur_1249
        m_nohull, g_cur, t_grads = eng.eval_terminal(cur, eng.series_arr[:, 1149], use_hull=False, want_grad=True)
        opt_term_splits = eng.best_splits_from_grads(cur, t_grads, eng.series_arr[:, 1149])
        m_opt_term = eng.eval_terminal(cur, opt_term_splits, use_hull=False)
        print(f"[SANITY] depth=1250 no-hull={m_nohull:.15e}, opt-term-splits={m_opt_term:.15e} (ref +3.891026e-5)", flush=True)

        # 3. Finite-difference gradient verification on 1 step backward_step!
        cur_next, cache_step = eng.forward_step(cur, opt_term_splits, eng.base_cont, use_hull=False, save_cache=True)
        m1, g1, tg1 = eng.eval_terminal(cur_next, opt_term_splits, use_hull=False, want_grad=True)
        g0, sgrads, bcont = eng.backward_step(cache_step, opt_term_splits, eng.base_cont, g1)
        eps = 1e-8
        max_rel = 0.0
        for (k_t, s_t, xi_t) in [(1, 0, ZERO_IDX), (3, 5, ONE_IDX), (5, 2, 13), (8, 1, 40)]:
            cur_p = {k: [v.copy() for v in lst] for k, lst in cur.items()}
            cur_p[k_t][s_t][xi_t] += eps
            cn_p = eng.forward_step(cur_p, opt_term_splits, eng.base_cont, use_hull=False)
            fd = (eng.eval_terminal(cn_p, opt_term_splits, use_hull=False) - m1) / eps
            an = g0[k_t][s_t][xi_t]
            rel = abs(fd - an) / max(1e-12, abs(fd), abs(an))
            max_rel = max(max_rel, rel)
            print(f"  [FD check ({k_t},{s_t},{xi_t})] fd={fd:.10e} an={an:.10e} rel={rel:.2e}", flush=True)
        print(f"[SANITY] Max FD rel err = {max_rel:.2e}; total time = {time.monotonic()-t0:.2f}s", flush=True)
        assert max_rel < 1e-5, f"Adjoint mismatch {max_rel}"

        # 4. Also check existing series up to depth=1282 (with hull & with opt terminal)!
        for turn in range(1150, 1182):
            cur = eng.forward_step(cur, eng.series_arr[:, turn], eng.base_cont, use_hull=True)
        m_hull_1282 = eng.eval_terminal(cur, eng.series_arr[:, 1181], use_hull=True)
        _, _, tg82 = eng.eval_terminal(cur, eng.series_arr[:, 1181], use_hull=False, want_grad=True)
        opt82 = eng.best_splits_from_grads(cur, tg82, eng.series_arr[:, 1181])
        m_opt_1282 = eng.eval_terminal(cur, opt82, use_hull=False)
        print(f"[DEPTH 1282 at t={args.rate}] hull={m_hull_1282:.12e}, opt_term(no_hull)={m_opt_1282:.12e}", flush=True)


if __name__ == "__main__":
    main()
