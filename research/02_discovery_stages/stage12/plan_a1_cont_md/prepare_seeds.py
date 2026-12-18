#!/usr/bin/env python3
"""Prepare and verify discrete baseline seeds (d=4..7) with zero-float checks."""
import json
import os
import re

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
os.makedirs(OUT_DIR, exist_ok=True)


def verify_zero_float(pts, d, name):
    n = len(pts)
    edges = 0
    for i in range(n):
        pi = pts[i]
        assert len(pi) == d
        for k in range(d):
            assert 0 <= pi[k] < 7
        for j in range(i + 1, n):
            pj = pts[j]
            ok = False
            for k in range(d):
                diff = abs(pi[k] - pj[k])
                cd = diff if diff <= 3 else 7 - diff
                if cd >= 2:
                    ok = True
                    break
            if not ok:
                edges += 1
    print(f"[SEED VERIFY] {name}: d={d}, M={n}, discrete_edges={edges}")
    assert edges == 0, f"{name} failed zero-float check: {edges} edges!"


def save_seed(pts, path):
    with open(path, "w") as f:
        for p in pts:
            f.write(" ".join(str(x) for x in p) + "\n")


def load_base7(path, d):
    vals = [int(x) for x in open(path).read().split()]
    pts = []
    for v in vals:
        c = []
        t = v
        for _ in range(d):
            c.append(t % 7)
            t //= 7
        pts.append(c[::-1])
    return pts


def parse_trie7(expr, prefix, out):
    # Recursive descent parser for Lean Trie7 expression (.node c0..c6 | .empty | .leaf)
    # Use iterative explicit stack over token stream
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", expr)
    idx = 0
    n_tok = len(tokens)

    def parse_node(depth, pref):
        nonlocal idx
        tok = tokens[idx]
        if tok == "(":
            idx += 1
            parse_node(depth, pref)
            assert tokens[idx] == ")", f"Expected ) at {idx}, got {tokens[idx]}"
            idx += 1
            return
        if tok == ".empty":
            idx += 1
            return
        if tok == ".leaf":
            idx += 1
            out.append(list(pref))
            return
        if tok == ".node":
            idx += 1
            for digit in range(7):
                pref.append(digit)
                parse_node(depth + 1, pref)
                pref.pop()
            return
        raise ValueError(f"Unexpected token {tok} at {idx}")

    parse_node(0, prefix)
    assert idx == n_tok


# 1. d=4, M=108
pts4 = load_base7(
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt", 4
)
verify_zero_float(pts4, 4, "cal4_108")
save_seed(pts4, os.path.join(OUT_DIR, "seed_d4_108.txt"))

# 2. d=5, M=367
pts5 = load_base7(
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt", 5
)
verify_zero_float(pts5, 5, "cal5_367")
save_seed(pts5, os.path.join(OUT_DIR, "seed_d5_367.txt"))

# 3. d=6, M=1109 from Pow6Lower.lean
lean_src = open("/home/callard/shannon/ShannonC7/Pow6Lower.lean").read()
pts6 = []
for s in range(7):
    m = re.search(rf"private def d6_1109_Slice{s} : Trie7 5 := (.+)", lean_src)
    assert m, f"Missing slice {s}"
    parse_trie7(m.group(1).strip(), [s], pts6)
verify_zero_float(pts6, 6, "pow6_1109")
save_seed(pts6, os.path.join(OUT_DIR, "seed_d6_1109.txt"))

# 4. d=7, M=3686 from witness_k7_3686.json
j7 = json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json"))
pts7 = j7["words"]
verify_zero_float(pts7, 7, "witness_k7_3686")
save_seed(pts7, os.path.join(OUT_DIR, "seed_d7_3686.txt"))
print("All seeds prepared cleanly.")
