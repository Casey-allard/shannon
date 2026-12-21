#!/usr/bin/env python3
"""Round-2 independent generator / Python-side verifier for qd-p5-w09.

Target: d=10 M=134753 witness
  runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json
  sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94

Reuses the Round-1 base-13 bit-mask reflection library, upgraded with a linear
sorted-key disjointness checker (disjSorted) and projection helpers, and a
9-atom / 9-fiber decomposition:
  atoms C0..C8 (sizes 32,327,5,3,3,5,290,26,19) partition the 710 row words;
  fibers F0..F8 are unions of atoms:
    F0=C0+C1+C2+C3, F1=C0+C1, F2=C0+C6+C7, F3=C0+C6+C8,
    F4=C7, F5=C8, F6=C2+C3, F7=C2+C4, F8=C3+C5.
  Blocks: C_{perm[p]} x F_p with perm=(0,1,3,2,5,4,6,7,8).

Six independent-union mask checks (cliques of the atom compatibility graph)
cover all atom packings and all needed atom/fiber cross-independence facts.
All 36 atom-pair disjointness facts use the linear sorted checker. The block
union equals the witness point set exactly.
"""
import collections
import itertools
import json
import hashlib
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]  # shannon repository root
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
WIT_SHA = "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"


def enc5(p):
    return sum(x * (13 ** i) for i, x in enumerate(p))


def conf(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(5))


def indep(S):
    S = list(S)
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if conf(S[i], S[j]):
                return False
    return True


def cross(A, B):
    for a in A:
        for b in B:
            if conf(a, b):
                return False
    return True


def app_expr(names):
    if len(names) == 1:
        return names[0]
    s = "(" + names[0] + " ++ " + names[1] + ")"
    for nm in names[2:]:
        s = "(" + s + " ++ " + nm + ")"
    return s


def gen_mem_in(names, target, hx="hx"):
    if len(names) == 1:
        assert names[0] == target
        return hx
    if target == names[-1]:
        return "mem_append_right' (" + hx + ")"
    return "mem_append_left' (" + gen_mem_in(names[:-1], target, hx) + ")"


def gen_cross_left(atoms, right):
    """term : CrossNoConf 5 (append atoms left-assoc) C_right"""
    if len(atoms) == 1:
        return f"cxC_{atoms[0]}_{right}"
    return f"(crossNoConf_append_left ({gen_cross_left(atoms[:-1], right)}) cxC_{atoms[-1]}_{right})"


def gen_disj_left(atoms, right):
    if len(atoms) == 1:
        return f"dj_C{atoms[0]}_C{right}"
    return f"(disj_append_left ({gen_disj_left(atoms[:-1], right)}) dj_C{atoms[-1]}_C{right})"


def gen_cross_matrix(lefts, rights):
    """term : CrossNoConf 5 (append lefts) (append rights), both left-assoc"""
    if len(lefts) == 1:
        if len(rights) == 1:
            return f"cxC_{lefts[0]}_{rights[0]}"
        return (f"(crossNoConf_append_right_both ({gen_cross_matrix(lefts, rights[:-1])}) "
                f"cxC_{lefts[0]}_{rights[-1]})")
    left_part = gen_cross_matrix(lefts[:-1], rights)
    last_part = gen_cross_matrix([lefts[-1]], rights)
    return f"(crossNoConf_append_left ({left_part}) ({last_part}))"


def gen_pack(atoms):
    """term : Packing 5 (append atoms left-assoc)"""
    if len(atoms) == 1:
        return f"packC{atoms[0]}"
    prev = gen_pack(atoms[:-1])
    last = atoms[-1]
    return (f"(packing_append ({prev}) packC{last} "
            f"({gen_cross_left(atoms[:-1], last)}) ({gen_disj_left(atoms[:-1], last)}))")


def main():
    raw = WIT.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == WIT_SHA, sha
    d = json.loads(raw.decode())
    pts = [tuple(x) for x in d["points"]]
    assert len(pts) == len(set(pts)) == 134753

    rows = collections.defaultdict(set)
    for p in pts:
        rows[p[:5]].add(p[5:])
    assert len(rows) == 710
    groups = collections.defaultdict(list)
    for r, fb in rows.items():
        groups[frozenset(fb)].append(r)
    items = [(sorted(rs, key=enc5), sorted(fb, key=enc5)) for fb, rs in groups.items()]
    spec = [(32, 367), (327, 359), (3, 348), (5, 341), (5, 26), (3, 19), (290, 8), (26, 8), (19, 8)]
    RC = []
    for rs_sz, fb_sz in spec:
        cand = [t for t in items if len(t[0]) == rs_sz and len(t[1]) == fb_sz]
        assert len(cand) == 1, (rs_sz, fb_sz, len(cand))
        RC.append(cand[0][0])
    perm = [0, 1, 3, 2, 5, 4, 6, 7, 8]
    C = [RC[perm[i]] for i in range(9)]
    Fdef = [[0, 1, 2, 3], [0, 1], [0, 6, 7], [0, 6, 8], [7], [8], [2, 3], [2, 4], [3, 5]]
    print("atom sizes", [len(x) for x in C])
    # verify atoms are pairwise disjoint and their union equals all rows
    allc = [x for S in C for x in S]
    assert len(allc) == len(set(allc)) == 710
    assert set(allc) == set(rows)
    # verify blocks reconstruct the witness points exactly
    S2 = set()
    for p in range(9):
        rowa = C[perm[p]]
        fib = sorted(set().union(*[set(C[j]) for j in Fdef[p]]), key=enc5)
        assert len(fib) == sum(len(C[j]) for j in Fdef[p])
        for a in rowa:
            for b in fib:
                S2.add(a + b)
    assert S2 == set(pts) and len(S2) == 134753
    print("9-block union equals witness point set:", len(S2))

    # atom compatibility
    M = [[False] * 9 for _ in range(9)]
    for i in range(9):
        assert indep(C[i])
        for j in range(9):
            if i != j:
                M[i][j] = cross(C[i], C[j])
    for i in range(9):
        print("atom", i, "size", len(C[i]), "compatible", [j for j in range(9) if M[i][j]])
    # fibers are cliques
    for i in range(9):
        assert all(M[a][b] for a, b in itertools.combinations(Fdef[i], 2)), i

    cliques = [(0, 2, 4, 6, 7), (0, 3, 5, 6, 8), (0, 1, 2, 3), (0, 1, 2, 4), (0, 1, 3, 5), (0, 6, 7, 8)]
    for K in cliques:
        assert all(M[a][b] for a, b in itertools.combinations(K, 2)), K
    # pair -> first clique containing it
    pair_clique = {}
    for ki, K in enumerate(cliques):
        for a, b in itertools.combinations(sorted(K), 2):
            pair_clique.setdefault((a, b), ki + 1)

    def clique_containing(atoms):
        for ki, K in enumerate(cliques):
            if set(atoms) <= set(K):
                return ki + 1
        return None

    # fiber internal pairs covered by some clique
    for i in range(9):
        for a, b in itertools.combinations(sorted(Fdef[i]), 2):
            assert (a, b) in pair_clique, ("fiber pair not covered", i, a, b)
            assert M[a][b]
    # choose block-pair separations
    sep_choice = {}
    for p in range(9):
        for q in range(p + 1, 9):
            ra, rb = perm[p], perm[q]
            row_ok = M[ra][rb] and (min(ra, rb), max(ra, rb)) in pair_clique
            colset = sorted(set(Fdef[p]) | set(Fdef[q]))
            col_ok = (len(set(Fdef[p]) & set(Fdef[q])) == 0
                      and all(M[a][b] for a, b in itertools.combinations(colset, 2))
                      and clique_containing(colset) is not None)
            assert row_ok or col_ok, (p, q)
            sep_choice[(p, q)] = "col" if col_ok else "row"
    print("separations: col", sum(1 for v in sep_choice.values() if v == "col"),
          "row", sum(1 for v in sep_choice.values() if v == "row"))
    # required col-cross pairs
    col_pairs = sorted({(p, q) for (p, q), v in sep_choice.items() if v == "col"})
    print("col-separated block pairs:", len(col_pairs), col_pairs)

    # base-13 offset list
    Svals = [-6, -1, 0, 1, 5 + 1]
    Dpos_lit = []
    for tup in itertools.product(Svals, repeat=5):
        v = sum(c * (13 ** i) for i, c in enumerate(tup))
        if v > 0:
            Dpos_lit.append(v)
    assert len(Dpos_lit) == 1562

    def mask_of(ptlist):
        m = 0
        for p in ptlist:
            m |= 1 << enc5(p)
        return m

    for ki, K in enumerate(cliques):
        U = []
        for a in K:
            U += C[a]
        assert len(U) == len(set(U))
        m = mask_of(U)
        bad = [dd for dd in Dpos_lit if (m & (m >> dd)) != 0]
        assert not bad, (ki, bad[:5])
        print(f"python checkMask K{ki+1}: atoms={K} size={len(U)} ok")
    for a in range(9):
        for b in range(a + 1, 9):
            assert set(enc5(x) for x in C[a]).isdisjoint(set(enc5(x) for x in C[b]))
    print("python atom pairwise key-disjointness ok")

    # ---------------- emit Lean ----------------
    lib = (HERE / "dev.lean").read_text()
    assert lib.rstrip().endswith("end W09")
    marker = "namespace W09\n"
    lib = lib[lib.index(marker) + len(marker):]
    lib = lib.rstrip()[: -len("end W09")].rstrip() + "\n"

    def lit(p):
        return "mk5 " + " ".join(str(v) for v in p)

    out = []
    out.append("""import Init
import Init.Omega

/-!
qd-p5-w09.lean — Round-2 independent pure-Lean 4.32.2 (`Init` only) kernel certificate
for the d=10, M=134753 canonical-PS-Gao packing (Round-1 witness qd-p3-w02).

Structure (namespace W09):
  * generic reflection library: base-13 encoding enc5, bit-mask offset checks
    (checkAux / noConf_of_check), sorted-key Nodup, linear sorted-key
    disjointness (disjSorted), product/rectangle packing composition;
  * 9 atoms C0..C8 (partitioning the 710 row words of Z7^5) and 9 fibers
    F0..F8 (unions of atoms);
  * six kernel bit-mask checks chk_K1..chk_K6 on cliques of the atom
    compatibility graph (1562 positive base-13 offsets each);
  * `w09_d10_packing` : Packing 10 d10Points
    and `w09_d10_length` : d10Points.length = 134753.
-/

set_option maxHeartbeats 0
set_option maxRecDepth 1000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false

namespace W09
""")
    out.append(lib)
    out.append("\n/-! ## concrete data -/\n")
    out.append("""def mk5 (a b c d e : Fin 7) : Z7Point 5 := fun i =>
  match i.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | _ => e

def Dpos : List Nat :=
  [""" + ",\n   ".join(str(x) for x in Dpos_lit) + """]

theorem Dpos_eq : Dpos = DposEnum := by rfl

""")
    for i, S in enumerate(C):
        out.append(f"abbrev C{i} : List (Z7Point 5) :=\n  [" +
                   ",\n   ".join(lit(p) for p in S) + "]\n")
    out.append("\n")
    for i, atom_list in enumerate(Fdef):
        names = [f"C{a}" for a in atom_list]
        out.append(f"abbrev F{i} : List (Z7Point 5) := {app_expr(names)}\n")
    out.append("\n")
    for ki, K in enumerate(cliques):
        names = [f"C{a}" for a in K]
        out.append(f"abbrev K{ki+1} : List (Z7Point 5) := {app_expr(names)}\n")
    out.append("\n")

    out.append("/-! ## kernel checks -/\n\n")
    SCOPED = os.environ.get("SCOPED") == "1"
    if not SCOPED:
        for ki in range(len(cliques)):
            out.append(f"theorem chk_K{ki+1} : checkAux (maskOf (K{ki+1}.map enc5)) Dpos = true := by decide\n")
    for i in range(9):
        out.append(f"theorem sb_C{i} : sortedB (C{i}.map enc5) = true := by decide\n")
    for i in range(9):
        for j in range(i + 1, 9):
            out.append(f"theorem ds_C{i}_C{j} : disjSorted (C{i}.map enc5) (C{j}.map enc5) = true := by decide\n")
    out.append("\n")

    if SCOPED:
        out.append("section CertificateHypotheses\n")
        out.append("variable (Dpos_eq : Dpos = DposEnum)\n")
        for ki in range(len(cliques)):
            out.append(f"variable (chk_K{ki+1} : checkAux (maskOf (K{ki+1}.map enc5)) Dpos = true)\n")
        out.append("include Dpos_eq " + " ".join(f"chk_K{ki+1}" for ki in range(len(cliques))) + "\n\n")
    for ki in range(len(cliques)):
        out.append(f"theorem nc_K{ki+1} : NoConf 5 K{ki+1} := by\n"
                   f"  apply noConf_of_check\n"
                   f"  have h := chk_K{ki+1}\n"
                   f"  rw [Dpos_eq] at h\n"
                   f"  exact h\n")
    out.append("\n")
    for i in range(9):
        out.append(f"theorem nd_C{i} : C{i}.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_C{i})\n")
    for i in range(9):
        for j in range(i + 1, 9):
            out.append(f"theorem dj_C{i}_C{j} : Disj C{i} C{j} := disj_of_disjSorted C{i} C{j} sb_C{i} sb_C{j} ds_C{i}_C{j}\n")
            out.append(f"theorem dj_C{j}_C{i} : Disj C{j} C{i} := disj_symm dj_C{i}_C{j}\n")
    out.append("\n")

    # atom membership in cliques, packC_i, cxC facts
    member_clique = {}
    for ki, K in enumerate(cliques):
        for a in K:
            member_clique.setdefault(a, ki + 1)
    for ki, K in enumerate(cliques):
        names = [f"C{a}" for a in K]
        for a in K:
            out.append(f"theorem memK_{ki+1}_{a} : ∀ x ∈ C{a}, x ∈ K{ki+1} := by\n"
                       f"  intro x hx\n  exact {gen_mem_in(names, f'C{a}')}\n")
    out.append("\n")
    for a in range(9):
        k = member_clique[a]
        out.append(f"theorem nc_C{a} : NoConf 5 C{a} := noConf_of_mem nc_K{k} memK_{k}_{a}\n")
        out.append(f"theorem packC{a} : Packing 5 C{a} := ⟨nd_C{a}, nc_C{a}⟩\n")
    out.append("\n")
    # cross atom facts for every canonical pair covered in some clique
    cx_defined = set()
    for (a, b), k in sorted(pair_clique.items()):
        assert a in cliques[k - 1] and b in cliques[k - 1]
        out.append(f"theorem cxC_{a}_{b} : CrossNoConf 5 C{a} C{b} := "
                   f"crossNoConf_of_noConf_mem nc_K{k} memK_{k}_{a} memK_{k}_{b} dj_C{a}_C{b}\n")
        out.append(f"theorem cxC_{b}_{a} : CrossNoConf 5 C{b} C{a} := crossNoConf_symm cxC_{a}_{b}\n")
        cx_defined.add((a, b)); cx_defined.add((b, a))
    out.append("\n")

    # fiber packings
    for i, atom_list in enumerate(Fdef):
        out.append(f"theorem packF{i} : Packing 5 F{i} := {gen_pack(atom_list)}\n")
    out.append("\n")

    # block definitions
    for p in range(9):
        out.append(f"abbrev blk{p} : List (Z7Point 10) := prodList C{perm[p]} F{p}\n")
        out.append(f"theorem pk_blk{p} : Packing 10 blk{p} := prodList_packing packC{perm[p]} packF{p}\n")
    out.append("\n")

    # block cross facts
    for p in range(9):
        for q in range(p + 1, 9):
            ra, rb = perm[p], perm[q]
            if sep_choice[(p, q)] == "col":
                atoms_l = Fdef[p]
                atoms_r = Fdef[q]
                for a in atoms_l:
                    for b in atoms_r:
                        assert (a, b) in cx_defined, ("missing cx", a, b, p, q)
                cterm = gen_cross_matrix(atoms_l, atoms_r)
                out.append(f"theorem cx_blk{p}_{q} : CrossNoConf 10 blk{p} blk{q} := "
                           f"prodList_cross (d1 := 5) (d2 := 5) (Or.inr ({cterm}))\n")
            else:
                assert (ra, rb) in cx_defined, ("missing row cx", p, q, ra, rb)
                out.append(f"theorem cx_blk{p}_{q} : CrossNoConf 10 blk{p} blk{q} := "
                           f"prodList_cross (d1 := 5) (d2 := 5) (Or.inl cxC_{ra}_{rb})\n")
            out.append(f"theorem dj_blk{p}_{q} : Disj blk{p} blk{q} := "
                       f"prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_C{ra}_C{rb})\n")
    out.append("\n")

    # accumulation
    out.append("abbrev acc1 : List (Z7Point 10) := blk0\n")
    out.append("theorem pk_acc1 : Packing 10 acc1 := pk_blk0\n")
    for q in range(1, 9):
        out.append(f"abbrev acc{q+1} : List (Z7Point 10) := acc{q} ++ blk{q}\n")
        cterms = [f"cx_blk{i}_{q}" for i in range(q)]
        dterms = [f"dj_blk{i}_{q}" for i in range(q)]
        if len(cterms) == 1:
            cexpr = cterms[0]
            dexpr = dterms[0]
        else:
            cexpr = f"crossNoConf_append_left {cterms[0]} {cterms[1]}"
            for t in cterms[2:]:
                cexpr = f"(crossNoConf_append_left ({cexpr}) {t})"
            dexpr = f"disj_append_left {dterms[0]} {dterms[1]}"
            for t in dterms[2:]:
                dexpr = f"(disj_append_left ({dexpr}) {t})"
        out.append(f"theorem pk_acc{q+1} : Packing 10 acc{q+1} := packing_append pk_acc{q} pk_blk{q} ({cexpr}) ({dexpr})\n")
    out.append("\nabbrev d10Points : List (Z7Point 10) := acc9\n")
    out.append("theorem w09_d10_packing : Packing 10 d10Points := pk_acc9\n\n")
    if SCOPED:
        out.append("end CertificateHypotheses\n\n")

    for i in range(9):
        out.append(f"theorem len_C{i} : C{i}.length = {len(C[i])} := rfl\n")
    for i, atom_list in enumerate(Fdef):
        flen = sum(len(C[a]) for a in atom_list)
        out.append(f"theorem len_F{i} : F{i}.length = {flen} := rfl\n")
    out.append("\n")
    for p in range(9):
        flen = sum(len(C[a]) for a in Fdef[p])
        out.append(f"theorem len_blk{p} : blk{p}.length = {len(C[perm[p]]) * flen} := by\n"
                   f"  rw [blk{p}, prodList_length, len_C{perm[p]}, len_F{p}]\n")
    out.append("\n")
    out.append("""theorem w09_d10_length : d10Points.length = 134753 := by
  simp only [d10Points, acc9, acc8, acc7, acc6, acc5, acc4, acc3, acc2, acc1,
    List.length_append, len_blk0, len_blk1, len_blk2, len_blk3, len_blk4,
    len_blk5, len_blk6, len_blk7, len_blk8]
  decide

theorem w09_d10_certificate : Packing 10 d10Points ∧ d10Points.length = 134753 :=
  ⟨w09_d10_packing, w09_d10_length⟩

end W09
""")
    text = "\n".join(out)
    import re
    decls = ["W09." + m.group(1) for m in re.finditer(r"^theorem ([A-Za-z0-9_']+)", text, flags=re.M)]
    print("num theorems:", len(decls))
    out.append("\n-- Axiom audit\n")
    for dd in decls:
        out.append(f"#print axioms {dd}\n")
    (HERE / "qd-p5-w09.lean").write_text("\n".join(out))
    print("wrote qd-p5-w09.lean", len("\n".join(out)), "bytes")


if __name__ == "__main__":
    main()
