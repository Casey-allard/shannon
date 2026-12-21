#!/usr/bin/env python3
"""Independently decode the canonical 8-private-pair Polak-Schrijver 367 set and
the BPZ base gadget coordinates stored as Tries in the read-only public repo
files ShannonC7/{SmallPowers,TandonDataLower}.lean, verify every Gao/BPZ gadget
axiom with raw Python set computations, compute the private pairs ourselves,
and analyse the campaign's own d5 seed (which turns out to be a DIFFERENT
367-word independent set with only 7 private pairs).

Outputs base_data.json.
"""
import hashlib
import itertools
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def find_repo_root():
    cur = HERE
    while True:
        if os.path.isfile(os.path.join(cur, "ShannonC7", "TandonDataLower.lean")):
            return cur
        nxt = os.path.dirname(cur)
        if nxt == cur:
            raise RuntimeError("repo root not found")
        cur = nxt


ROOT = find_repo_root()
CAMPAIGN = os.path.join(ROOT, "research", "08_open_exploration",
                        "2026-12-21_144agent-lower-and-quantum-breakthrough")
SEED5 = os.path.join(CAMPAIGN, "seeds", "d5_M367.txt")


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def extract_def(fn, name):
    lines = read_text(os.path.join(ROOT, fn)).splitlines()
    for idx, l in enumerate(lines):
        if l.startswith("def " + name + " ") or l.startswith("def " + name + ":"):
            body = []
            k = idx
            s = l
            if ":=" in s:
                body.append(s.split(":=", 1)[1])
            else:
                k += 1
                while k < len(lines):
                    s = lines[k]
                    if ":=" in s:
                        body.append(s.split(":=", 1)[1])
                        break
                    k += 1
            k += 1
            while k < len(lines):
                nxt = lines[k]
                if nxt.strip() == "" or nxt.startswith(" ") or nxt.startswith("\t"):
                    body.append(nxt)
                    k += 1
                else:
                    break
            return "\n".join(body)
    raise KeyError((fn, name))


def tokenize(s):
    s = "\n".join(x.split("--", 1)[0] for x in s.splitlines())
    return re.findall(r"\(|\)|\.node|\.empty|\.leaf|[A-Za-z_][A-Za-z0-9_]*", s)


def eval_trie(s, depth, symtab):
    toks = tokenize(s)
    pos = 0

    def rec(d):
        nonlocal pos
        par = False
        if toks[pos] == "(":
            par = True
            pos += 1
        t = toks[pos]
        if t == ".empty":
            pos += 1
            out = frozenset()
        elif t == ".leaf":
            pos += 1
            assert d == 0
            out = frozenset([()])
        elif t == ".node":
            pos += 1
            ch = [rec(d - 1) for _ in range(7)]
            out = frozenset((i,) + suf for i in range(7) for suf in ch[i])
        else:
            pos += 1
            out = symtab[t]
        if par:
            assert toks[pos] == ")"
            pos += 1
        return out

    out = rec(depth)
    assert pos == len(toks)
    return set(out)


D3 = [(-1, -1, -1), (-1, -1, 0), (-1, -1, 1), (-1, 0, -1), (-1, 0, 0), (-1, 0, 1), (-1, 1, -1), (-1, 1, 0), (-1, 1, 1),
      (0, -1, -1), (0, -1, 0), (0, -1, 1), (0, 0, -1), (0, 0, 0), (0, 0, 1), (0, 1, -1), (0, 1, 0), (0, 1, 1),
      (1, -1, -1), (1, -1, 0), (1, -1, 1), (1, 0, -1), (1, 0, 0), (1, 0, 1), (1, 1, -1), (1, 1, 0), (1, 1, 1)]
DD = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 0), (0, 1), (1, -1), (1, 0), (1, 1)]
NEI = {3: D3, 2: DD}


def neigh(v):
    d = len(v)
    if d == 5:
        from itertools import product
        return [tuple((v[k] + dd[k]) % 7 for k in range(5)) for dd in product((-1, 0, 1), repeat=5)]
    if d == 10:
        # 3^10 = 59049 neighbors
        from itertools import product
        return [tuple((v[k] + dd[k]) % 7 for k in range(10)) for dd in product((-1, 0, 1), repeat=10)]
    if d == 2:
        return [tuple((v[k] + dd[k]) % 7 for k in range(2)) for dd in DD]
    raise ValueError(d)


def is_indep(S):
    """Exact pairwise independence via hash of closed neighborhoods."""
    S = set(S)
    for p in S:
        for q in neigh(p):
            if q != p and q in S:
                return False, (p, q)
    return True, None


def nbr_set(S):
    out = set()
    for p in S:
        out.update(neigh(p))
    return out


def dec_tuples(S, d):
    return [list(p) for p in sorted(S)]


def T5(w):
    w0, w1, w2, w3, w4 = w
    return ((2 - w1) % 7, w3, w0, (2 - w2) % 7, w4)


def decode_pairs_5(S):
    """Compute all private pairs (r,q) of S in C7^5 ourselves."""
    from collections import defaultdict
    qmap = defaultdict(list)
    S = set(S)
    for r in S:
        for q in neigh(r):
            qmap[q].append(r)
    priv = [(rs[0], q) for q, rs in qmap.items() if len(rs) == 1 and q not in S]
    return sorted(priv)


def all_separations(fam, perp):
    bad = []
    for a in perp:
        for b in perp[a]:
            A, B = fam[a], fam[b]
            # separation: no closed-neighborhood intersection
            for x in A:
                for y in neigh(x):
                    if y in B:
                        bad.append((a, b, x, y))
                        break
    return bad


def main():
    symtab = {}
    for k in range(7):
        name = f"ps367Slice{k}"
        symtab[name] = frozenset(eval_trie(extract_def("ShannonC7/SmallPowers.lean", name), 4, symtab))
    PS = set(eval_trie(extract_def("ShannonC7/SmallPowers.lean", "polakSchrijver367Trie"), 5, symtab))
    base_names = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    raw = {}
    for name in base_names:
        raw[name] = set(eval_trie(extract_def("ShannonC7/TandonDataLower.lean", name), 5, {}))

    B5, R5, PH5, PV5 = raw["tB5"], raw["tS5"], raw["tPH5"], raw["tPV5"]
    X05, XH5, XV5 = raw["tX05"], raw["tXH5"], raw["tXV5"]
    X5 = X05 | XH5 | XV5
    I5 = B5 | R5

    report = {}
    report["ps_size"] = len(PS)
    report["I5_equals_PS"] = (I5 == PS)
    assert I5 == PS and len(PS) == 367

    # --- independence ---
    for label, S in [("I5", I5), ("B5", B5), ("R5", R5), ("PH5", PH5), ("PV5", PV5),
                     ("X05", X05), ("XH5", XH5), ("XV5", XV5), ("X5", X5)]:
        ok, witness = is_indep(S)
        report[f"indep_{label}"] = {"ok": ok, "witness": witness, "size": len(S)}
        assert ok, (label, witness)

    # --- private pairs computed from raw I5 ---
    priv = decode_pairs_5(I5)
    report["private_pairs_count"] = len(priv)
    report["private_pairs"] = [{"center": list(r), "private_neighbor": list(q)} for r, q in priv]
    assert len(priv) == 8
    centers = {r for r, q in priv}
    qs = {q for r, q in priv}
    assert len(centers) == 8 and len(qs) == 8
    assert centers == R5, (centers ^ R5)
    assert all(q not in I5 for r, q in priv)
    for r, q in priv:
        assert len((nbr_set({q}) & I5)) == 1 and r in (nbr_set({q}) & I5)

    # endpoints / complementary transversals
    assert PH5 | PV5 == centers | qs
    assert PH5 & PV5 == set()
    for r, q in priv:
        assert ((r in PH5 and q in PV5) or (q in PH5 and r in PV5))
    report["transversals_complementary"] = True
    report["PH_centers"] = sorted([list(r) for r in (PH5 & centers)])
    report["PV_centers"] = sorted([list(r) for r in (PV5 & centers)])

    # --- X and its decomposition relative to the transversals ---
    assert len(X05 & XH5) == len(X05 & XV5) == len(XH5 & XV5) == 0
    NPH, NPV = nbr_set(PH5), nbr_set(PV5)
    X0_calc = X5 - (NPH | NPV)
    XH_calc = X5 & NPH
    XV_calc = X5 & NPV
    report["X_decomposition_matches"] = {
        "X0": X0_calc == X05, "XH": XH_calc == XH5, "XV": XV_calc == XV5,
        "X_minus_NPH_union_NPV": len(X0_calc), "X_cap_NPH": len(XH_calc), "X_cap_NPV": len(XV_calc),
    }
    assert X0_calc == X05 and XH_calc == XH5 and XV_calc == XV5
    assert len(X5 & NPH & NPV) == 0
    report["profile"] = {"a": len(I5), "t": len(priv), "s": len(X5),
                         "o": len(X05), "h": len(XH5), "v": len(XV5)}
    assert report["profile"] == {"a": 367, "t": 8, "s": 367, "o": 322, "h": 26, "v": 19}

    # --- X versus T(I5): the BPZ strengthened base uses TWO exchanges ---
    # The paper's Sec. 2.4.1 describes Gao's original X as T(I0) with the single
    # exchange (2,4,6,3,5)->(1,5,6,3,5).  The decoded BPZ strengthened base X
    # (profile 322/26/19) equals T(I5) with that exchange PLUS
    # (5,3,6,4,2)->(4,3,6,4,1).  We verify both facts here.
    TPS = {T5(w) for w in I5}
    rem1, ins1 = (2, 4, 6, 3, 5), (1, 5, 6, 3, 5)
    rem2, ins2 = (5, 3, 6, 4, 2), (4, 3, 6, 4, 1)
    single = (TPS - {rem1}) | {ins1}
    double = (TPS - {rem1, rem2}) | {ins1, ins2}
    report["X_equals_TI5_replacement"] = {
        "single_paper_exchange_equality": X5 == single,
        "single_paper_exchange_symdiff": len(X5 ^ single),
        "double_exchange_equality": X5 == double,
        "double_exchange_symdiff": len(X5 ^ double),
        "removed_in_TI5": [rem1 in TPS, rem2 in TPS],
        "removed_in_X": [rem1 in X5, rem2 in X5],
        "inserted_in_X": [ins1 in X5, ins2 in X5],
        "inserted_in_TI5": [ins1 in TPS, ins2 in TPS],
    }
    assert report["X_equals_TI5_replacement"]["double_exchange_equality"]
    # T(I5) itself has the Gao-ish class counts 321/26/21 and violates the
    # neutral separation condition relative to the BPZ transversals; the second
    # exchange repairs both.
    report["TI5_raw_classes_vs_BPZ_transversals"] = {
        "o": len(TPS - (NPH | NPV)), "h": len(TPS & NPH), "v": len(TPS & NPV),
        "separation_ok": len(TPS & NPH & NPV) == 0,
    }

    # --- BPZ seven-family representation and all required separations ---
    PERP = {"B": {"O", "H", "V"}, "N": {"A", "D", "O", "H", "V"}, "A": {"N", "D", "H"},
            "D": {"N", "A", "V"}, "O": {"B", "N"}, "H": {"B", "N", "A"}, "V": {"B", "N", "D"}}
    # Table 2(a): F_B=B, F_N=X^0, F_A=X^V, F_D=X^H, F_O=R, F_H=P^H, F_V=P^V
    fam = {"B": B5, "N": X05, "A": XV5, "D": XH5, "O": R5, "H": PH5, "V": PV5}
    report["bpz_family_sizes"] = {k: len(v) for k, v in fam.items()}
    bad = all_separations(fam, PERP)
    report["bpz_required_separations_bad"] = bad[:10]
    report["bpz_required_separations_ok"] = (len(bad) == 0)
    assert not bad
    # Also check no forbidden extra: all pairs separated iff lambda perp mu
    extra = all_separations(fam, {k: set("BNADOHV") - {k} - PERP[k] for k in PERP})
    report["bpz_extra_separations_count"] = len(extra)

    # --- campaign seed analysis ---
    with open(SEED5, encoding="utf-8") as fh:
        seed_lines = fh.readlines()
    seed = set()
    for ln in seed_lines:
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        seed.add(tuple(int(x) for x in ln.split()))
    report["campaign_seed"] = {
        "path": os.path.relpath(SEED5, ROOT),
        "size": len(seed),
        "equals_canonical_PS_used_by_paper": seed == PS,
        "overlap_with_canonical_PS": len(seed & PS),
        "independent": is_indep(seed)[0],
        "private_pairs_computed": [
            {"center": list(r), "private_neighbor": list(q)} for r, q in decode_pairs_5(seed)
        ],
    }
    report["campaign_seed"]["private_pairs_count"] = len(report["campaign_seed"]["private_pairs_computed"])
    assert report["campaign_seed"]["independent"]
    # Try best-effort gadget on the campaign seed with its 7 private pairs.
    spriv = decode_pairs_5(seed)
    if spriv:
        oriented = []
        found = None
        for bits in itertools.product([0, 1], repeat=len(spriv)):
            H = set()
            V = set()
            for b, (r, q) in zip(bits, spriv):
                if b == 0:
                    H.add(r); V.add(q)
                else:
                    H.add(q); V.add(r)
            okH, _ = is_indep(H)
            okV, _ = is_indep(V)
            if okH and okV:
                found = (bits, H, V)
                break
        if found is not None:
            bits, H, V = found
            Xs = {T5(w) for w in seed}
            NH, NV = nbr_set(H), nbr_set(V)
            report["campaign_seed"]["orientation_found"] = True
            report["campaign_seed"]["oriented_transversals_independent"] = True
            report["campaign_seed"]["Xsel_T_of_seed_profile_with_t7"] = {
                "a": len(seed), "t": len(spriv), "s": len(Xs),
                "o": len(Xs - (NH | NV)), "h": len(Xs & NH), "v": len(Xs & NV),
                "separation_condition_ok": len(Xs & NH & NV) == 0,
            }
        else:
            report["campaign_seed"]["orientation_found"] = False

    # hashes of source Lean files
    report["source_lean_sha256"] = {}
    for fn in ["ShannonC7/SmallPowers.lean", "ShannonC7/TandonDataLower.lean", "ShannonC7/ValidTuple.lean"]:
        h = hashlib.sha256()
        with open(os.path.join(ROOT, fn), "rb") as fh:
            h.update(fh.read())
        report["source_lean_sha256"][fn] = h.hexdigest()

    out = {
        "source": report["source_lean_sha256"],
        "canonical_PS_I5": dec_tuples(I5, 5),
        "B5": dec_tuples(B5, 5),
        "R5_centers": dec_tuples(R5, 5),
        "PH5": dec_tuples(PH5, 5),
        "PV5": dec_tuples(PV5, 5),
        "X05": dec_tuples(X05, 5),
        "XH5": dec_tuples(XH5, 5),
        "XV5": dec_tuples(XV5, 5),
        "X5": dec_tuples(X5, 5),
        "private_pairs": report["private_pairs"],
        "report": report,
    }
    with open(os.path.join(HERE, "base_data.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(HERE, "base_decode_report.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    print("decoded canonical PS I5:", len(I5), " B5:", len(B5), " R5:", len(R5),
          " PH5:", len(PH5), " PV5:", len(PV5), " X0/XH/XV:", len(X05), len(XH5), len(XV5))
    print("profile:", report["profile"])
    print("private pairs:", len(priv), "  X = T(I5) with replacement:", report["X_equals_TI5_replacement"]["double_exchange_equality"])
    print("BPZ separations ok:", report["bpz_required_separations_ok"])
    print("campaign seed == canonical PS:", report["campaign_seed"]["equals_canonical_PS_used_by_paper"],
          " overlap:", report["campaign_seed"]["overlap_with_canonical_PS"],
          " private pairs:", report["campaign_seed"]["private_pairs_count"])
    print("campaign seed t=7 profile:", report["campaign_seed"].get("Xsel_T_of_seed_profile_with_t7"))


if __name__ == "__main__":
    main()
