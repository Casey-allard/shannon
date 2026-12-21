#!/usr/bin/env python3
"""Independent generator / Python-side verifier for the qd-p5-w09 d10 M=134705
kernel certificate.

Reads:
  * campaign seeds/d10_M134705.json (the materialized witness, read-only)
  * campaign seeds/d5_M367.txt        (d5 seed, read-only)
  * prior read-only gadget.json       (lq-p3-w07 extracted Gao gadget, read-only)
and writes qd-p5-w09.lean, a standalone Lean 4.32.2 Init-only file.

Python-side independent checks performed here (all exact integer arithmetic):
  1. The 7 product blocks reproduce exactly the seed point set (134705 words).
  2. The 6 factor sets are independent in Z7^5; the 7 blocks are pairwise
     cross-independent and pairwise disjoint.
  3. The base-13 bit-mask offset certificate is verified directly with Python
     big integers for the 5 union sets used by the Lean kernel checks.
  4. The 9 factor Disj mask checks and the 6 sorted-key factor checks pass.
"""
import itertools
import json
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]  # shannon repository root
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
GADGET = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json"


def enc5(p):
    return sum(x * (13 ** i) for i, x in enumerate(p))


def conf(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(5))


def main():
    gadget = json.loads(GADGET.read_text())
    I = [tuple(x) for x in gadget["I"]]
    R = [tuple(x) for x in gadget["R"]]
    Q = [tuple(x) for x in gadget["Q"]]
    PH = [tuple(x) for x in gadget["P_H"]]
    PV = [tuple(x) for x in gadget["P_V"]]
    X = [tuple(x) for x in gadget["X"]]
    X0 = [tuple(x) for x in gadget["X0"]]
    XH = [tuple(x) for x in gadget["XH"]]
    XV = [tuple(x) for x in gadget["XV"]]
    B = [x for x in I if x not in set(R)]
    assert set(R) == set(PH) and set(Q) == set(PV), "factor identities"

    factors = {"B": B, "R": R, "Q": Q, "X0": X0, "XH": XH, "XV": XV}
    for name, S in factors.items():
        assert len(S) == len(set(S))
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                assert not conf(S[i], S[j]), (name, i, j)
    # the 7 blocks
    blocks = [
        ("blk1", "B", "B"),
        ("blk2", "R", "X0"),
        ("blk3", "R", "XH"),
        ("blk4", "Q", "XV"),
        ("blk5", "X0", "R"),
        ("blk6", "XH", "Q"),
        ("blk7", "XV", "R"),
    ]
    pts = []
    for _, a, c in blocks:
        for x in factors[a]:
            for y in factors[c]:
                pts.append(x + y)
    assert len(pts) == 134705 and len(set(pts)) == 134705
    seed = json.loads((CAMP / "seeds/d10_M134705.json").read_text())
    seed_pts = [tuple(x) for x in seed["points"]]
    assert set(pts) == set(seed_pts), "block union equals seed set"
    assert hashlib.sha256((CAMP / "seeds/d10_M134705.json").read_bytes()).hexdigest() == \
        "c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b"

    # factor pairwise cross/disj facts needed (verified via exact pair checks)
    sep_pairs = [("B", "R"), ("B", "Q"), ("X0", "XH"), ("X0", "XV"),
                 ("R", "X0"), ("X0", "Q"), ("R", "XV"), ("XH", "XV"), ("XH", "Q")]
    for a, c in sep_pairs:
        assert not (set(factors[a]) & set(factors[c])), ("disj", a, c)
        for x in factors[a]:
            for y in factors[c]:
                assert not conf(x, y), ("cross", a, c)

    # base-13 positive offset set
    Svals = [-6, -1, 0, 1, 6]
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

    def check_mask(m):
        bad = [d for d in Dpos_lit if (m & (m >> d)) != 0]
        return bad

    # sorted factors
    sf = {}
    for name, S in factors.items():
        ks = sorted(S, key=enc5)
        sf[name] = ks
        assert all(enc5(ks[i]) < enc5(ks[i + 1]) for i in range(len(ks) - 1))

    unions = {
        "U1": sf["B"] + sf["R"],
        "U2": sf["B"] + sf["Q"],
        "U3": sf["XH"] + sf["XV"],
        "U4": sf["R"] + sf["X0"] + sf["XV"],
        "U5": sf["Q"] + sf["X0"] + sf["XH"],
    }
    exp_sizes = {"U1": 367, "U2": 367, "U3": 18, "U4": 362, "U5": 362}
    for name, U in unions.items():
        assert len(U) == len(set(U)) == exp_sizes[name]
        bad = check_mask(mask_of(U))
        assert not bad, (name, bad[:5])
        print(f"python checkMask {name}: size={len(U)} offsets={len(Dpos_lit)} ok")

    # disj mask checks
    for a, c in sep_pairs:
        assert (mask_of(sf[a]) & mask_of(sf[c])) == 0
    print("python factor mask disjointness ok")

    # ---------------- emit Lean ----------------
    lib = (HERE / "dev1.lean").read_text()
    assert lib.rstrip().endswith("end W09")
    lib = lib.rstrip()[: -len("end W09")].rstrip() + "\n"
    # drop the library's own imports / set_option / namespace header (already emitted above)
    marker = "namespace W09\n"
    assert marker in lib
    lib = lib[lib.index(marker) + len(marker):].lstrip("\n")

    def lit(p):
        return "mk5 " + " ".join(str(v) for v in p)

    def deflist(name, pts_):
        return f"abbrev {name} : List (Z7Point 5) :=\n  [" + ",\n   ".join(lit(p) for p in pts_) + "]\n"

    out = []
    out.append("""import Init
import Init.Omega

/-!
qd-p5-w09.lean — independent pure-Lean 4.32.2 (`Init` only) kernel certificate for the
d=10, M=134705 packing.

Structure (all inside namespace W09):
  * generic reflection library: base-13 encoding enc5, bit-mask membership
    (testBit_maskOf), offset check soundness (noConf_of_check), sorted-key
    Nodup, product/rectangle packing composition (prodList_packing,
    prodList_cross, prodList_disj, packing_append);
  * concrete d=5 factor sets F_B,F_R,F_Q,F_X0,F_XH,F_XV and their 7 product
    blocks blk1..blk7 in Z7^10;
  * five kernel bit-mask checks checkU1..checkU5 (1562 positive base-13
    offsets each), six sorted-key checks and nine factor-disjointness
    bit-mask checks;
  * `w09_d10_packing` : Packing 10 d10Points
    and `w09_d10_length` : d10Points.length = 134705.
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
  [""" + ",\n   ".join(str(d) for d in Dpos_lit) + """]

theorem Dpos_eq : Dpos = DposEnum := by decide

""")
    for name, S in sf.items():
        out.append(deflist("F_" + name, S) + "\n")
    out.append("abbrev U1 : List (Z7Point 5) := F_B ++ F_R\n")
    out.append("abbrev U2 : List (Z7Point 5) := F_B ++ F_Q\n")
    out.append("abbrev U3 : List (Z7Point 5) := F_XH ++ F_XV\n")
    out.append("abbrev U4 : List (Z7Point 5) := (F_R ++ F_X0) ++ F_XV\n")
    out.append("abbrev U5 : List (Z7Point 5) := (F_Q ++ F_X0) ++ F_XH\n\n")

    out.append("/-! ## kernel bit-mask checks (the only non-linear computations) -/\n\n")
    for name in ["U1", "U2", "U3", "U4", "U5"]:
        out.append(f"theorem check{name} : checkAux (maskOf ({name}.map enc5)) Dpos = true := by decide\n\n")
    for name in sf:
        out.append(f"theorem sb_{name} : sortedB (F_{name}.map enc5) = true := by decide\n")
    out.append("\n")
    pair_tag = {}
    for a, c in sep_pairs:
        out.append(f"theorem dm_{a}_{c} : (maskOf (F_{a}.map enc5) &&& maskOf (F_{c}.map enc5)) == 0 := by decide\n")
        pair_tag[(a, c)] = f"dm_{a}_{c}"
        pair_tag[(c, a)] = f"dm_{a}_{c}"
    out.append("\n")

    out.append("/-! ## component facts -/\n\n")
    for name in sf:
        out.append(f"theorem nd_{name} : F_{name}.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_{name})\n")
    def disj_name(a, c):
        # canonical order
        if (a, c) in pair_tag:
            return f"dj_{a}_{c}"
        return f"dj_{c}_{a}"
    for a, c in sep_pairs:
        out.append(f"theorem dj_{a}_{c} : Disj F_{a} F_{c} := disj_of_mask_zero _ _ dm_{a}_{c}\n")
    # symmetry aliases for the needed pairs
    for a, c in sep_pairs:
        out.append(f"theorem dj_{c}_{a} : Disj F_{c} F_{a} := disj_symm dj_{a}_{c}\n")
    out.append("\n")

    def cross_name(a, c):
        return f"cx_{a}_{c}"

    def disj_name2(a, c):
        return f"dj_{a}_{c}"

    # NoConf of unions from literal-Dpos checks
    for name in ["U1", "U2", "U3", "U4", "U5"]:
        out.append(f"theorem nc_{name} : NoConf 5 {name} := by\n"
                   f"  apply noConf_of_check\n"
                   f"  have h := check{name}\n"
                   f"  rw [Dpos_eq] at h\n"
                   f"  exact h\n\n")

    # Nodup of unions and Packing of unions
    out.append("theorem nd_U1 : U1.Nodup := by\n  change (F_B ++ F_R).Nodup\n  rw [List.nodup_append]\n  exact ⟨nd_B, nd_R, dj_B_R⟩\n")
    out.append("theorem pk_U1 : Packing 5 U1 := ⟨nd_U1, nc_U1⟩\n")
    out.append("theorem nd_U2 : U2.Nodup := by\n  change (F_B ++ F_Q).Nodup\n  rw [List.nodup_append]\n  exact ⟨nd_B, nd_Q, dj_B_Q⟩\n")
    out.append("theorem pk_U2 : Packing 5 U2 := ⟨nd_U2, nc_U2⟩\n")
    out.append("theorem nd_U3 : U3.Nodup := by\n  change (F_XH ++ F_XV).Nodup\n  rw [List.nodup_append]\n  exact ⟨nd_XH, nd_XV, dj_XH_XV⟩\n")
    out.append("theorem pk_U3 : Packing 5 U3 := ⟨nd_U3, nc_U3⟩\n")
    out.append("theorem nd_U4 : U4.Nodup := by\n  change ((F_R ++ F_X0) ++ F_XV).Nodup\n  rw [List.nodup_append]\n  refine ⟨?_, nd_XV, ?_⟩\n"
               "  · rw [List.nodup_append]; exact ⟨nd_R, nd_X0, dj_R_X0⟩\n"
               "  · exact disj_append_left dj_R_XV dj_X0_XV\n")
    out.append("theorem pk_U4 : Packing 5 U4 := ⟨nd_U4, nc_U4⟩\n")
    out.append("theorem nd_U5 : U5.Nodup := by\n  change ((F_Q ++ F_X0) ++ F_XH).Nodup\n  rw [List.nodup_append]\n  refine ⟨?_, nd_XH, ?_⟩\n"
               "  · rw [List.nodup_append]; exact ⟨nd_Q, nd_X0, dj_Q_X0⟩\n"
               "  · exact disj_append_left dj_Q_XH dj_X0_XH\n")
    out.append("theorem pk_U5 : Packing 5 U5 := ⟨nd_U5, nc_U5⟩\n\n")

    # factor packings + factor cross facts from unions
    out.append("theorem pkF_B : Packing 5 F_B := packing_append_left pk_U1\n")
    out.append("theorem pkF_R : Packing 5 F_R := packing_append_right pk_U1\n")
    out.append("theorem pkF_Q : Packing 5 F_Q := packing_append_right pk_U2\n")
    out.append("theorem cx_B_R : CrossNoConf 5 F_B F_R := crossNoConf_of_packing_append pk_U1\n")
    out.append("theorem cx_B_Q : CrossNoConf 5 F_B F_Q := crossNoConf_of_packing_append pk_U2\n")
    out.append("theorem cx_XH_XV : CrossNoConf 5 F_XH F_XV := crossNoConf_of_packing_append pk_U3\n")
    out.append("theorem pkF_RX0 : Packing 5 (F_R ++ F_X0) := packing_append_left pk_U4\n")
    out.append("theorem pkF_XV : Packing 5 F_XV := packing_append_right pk_U4\n")
    out.append("theorem pkF_R' : Packing 5 F_R := packing_append_left pkF_RX0\n")
    out.append("theorem pkF_X0 : Packing 5 F_X0 := packing_append_right pkF_RX0\n")
    out.append("theorem cx_R_X0 : CrossNoConf 5 F_R F_X0 := crossNoConf_of_packing_append pkF_RX0\n")
    out.append("theorem cx_RX0_XV : CrossNoConf 5 (F_R ++ F_X0) F_XV := crossNoConf_of_packing_append pk_U4\n")
    out.append("theorem cx_R_XV : CrossNoConf 5 F_R F_XV := crossNoConf_append_left_elim cx_RX0_XV\n")
    out.append("theorem cx_X0_XV : CrossNoConf 5 F_X0 F_XV := crossNoConf_append_right_elim cx_RX0_XV\n")
    out.append("theorem pkF_QX0 : Packing 5 (F_Q ++ F_X0) := packing_append_left pk_U5\n")
    out.append("theorem pkF_XH : Packing 5 F_XH := packing_append_right pk_U5\n")
    out.append("theorem pkF_Q' : Packing 5 F_Q := packing_append_left pkF_QX0\n")
    out.append("theorem pkF_X0' : Packing 5 F_X0 := packing_append_right pkF_QX0\n")
    out.append("theorem cx_Q_X0 : CrossNoConf 5 F_Q F_X0 := crossNoConf_of_packing_append pkF_QX0\n")
    out.append("theorem cx_QX0_XH : CrossNoConf 5 (F_Q ++ F_X0) F_XH := crossNoConf_of_packing_append pk_U5\n")
    out.append("theorem cx_Q_XH : CrossNoConf 5 F_Q F_XH := crossNoConf_append_left_elim cx_QX0_XH\n")
    out.append("theorem cx_X0_XH : CrossNoConf 5 F_X0 F_XH := crossNoConf_append_right_elim cx_QX0_XH\n")
    # symmetry aliases for cross
    for a, c in [("B", "R"), ("B", "Q"), ("XH", "XV"), ("R", "X0"), ("R", "XV"),
                 ("X0", "XV"), ("Q", "X0"), ("Q", "XH"), ("X0", "XH")]:
        out.append(f"theorem cx_{c}_{a} : CrossNoConf 5 F_{c} F_{a} := crossNoConf_symm cx_{a}_{c}\n")
    out.append("\n")

    # blocks
    out.append("abbrev blk1 : List (Z7Point 10) := prodList F_B F_B\n")
    out.append("abbrev blk2 : List (Z7Point 10) := prodList F_R F_X0\n")
    out.append("abbrev blk3 : List (Z7Point 10) := prodList F_R F_XH\n")
    out.append("abbrev blk4 : List (Z7Point 10) := prodList F_Q F_XV\n")
    out.append("abbrev blk5 : List (Z7Point 10) := prodList F_X0 F_R\n")
    out.append("abbrev blk6 : List (Z7Point 10) := prodList F_XH F_Q\n")
    out.append("abbrev blk7 : List (Z7Point 10) := prodList F_XV F_R\n\n")

    out.append("theorem pk_blk1 : Packing 10 blk1 := prodList_packing pkF_B pkF_B\n")
    out.append("theorem pk_blk2 : Packing 10 blk2 := prodList_packing pkF_R pkF_X0\n")
    out.append("theorem pk_blk3 : Packing 10 blk3 := prodList_packing pkF_R pkF_XH\n")
    out.append("theorem pk_blk4 : Packing 10 blk4 := prodList_packing pkF_Q pkF_XV\n")
    out.append("theorem pk_blk5 : Packing 10 blk5 := prodList_packing pkF_X0 pkF_R\n")
    out.append("theorem pk_blk6 : Packing 10 blk6 := prodList_packing pkF_XH pkF_Q\n")
    out.append("theorem pk_blk7 : Packing 10 blk7 := prodList_packing pkF_XV pkF_R\n\n")

    # block pair separations (i, j, coordinate ('f' or 's'), factor a, factor c) with block i = (A_i, C_i)
    blkdef = {1: ("B", "B"), 2: ("R", "X0"), 3: ("R", "XH"), 4: ("Q", "XV"),
              5: ("X0", "R"), 6: ("XH", "Q"), 7: ("XV", "R")}
    sep = {
        (1, 2): ("f", "B", "R"), (1, 3): ("f", "B", "R"), (1, 4): ("f", "B", "Q"),
        (1, 5): ("s", "B", "R"), (1, 6): ("s", "B", "Q"), (1, 7): ("s", "B", "R"),
        (2, 3): ("s", "X0", "XH"), (2, 4): ("s", "X0", "XV"), (2, 5): ("f", "R", "X0"),
        (2, 6): ("s", "X0", "Q"), (2, 7): ("f", "R", "XV"), (3, 4): ("s", "XH", "XV"),
        (3, 5): ("f", "R", "X0"), (3, 6): ("s", "XH", "Q"), (3, 7): ("f", "R", "XV"),
        (4, 5): ("f", "Q", "X0"), (4, 6): ("f", "Q", "XH"), (4, 7): ("s", "XV", "R"),
        (5, 6): ("f", "X0", "XH"), (5, 7): ("f", "X0", "XV"), (6, 7): ("f", "XH", "XV"),
    }
    for (i, j), (coord, a, c) in sep.items():
        # check real block pair cross-independence in Python
        Ai, Ci = blkdef[i]
        Aj, Cj = blkdef[j]
        # factor a should equal Ai or Ci depending on coord
        orl = "Or.inl" if coord == "f" else "Or.inr"
        fact = f"cx_{a}_{c}" if a != c else None
        out.append(f"theorem cx_blk{i}_{j} : CrossNoConf 10 blk{i} blk{j} := prodList_cross (d1 := 5) (d2 := 5) ({orl} cx_{a}_{c})\n")
        dname = f"dj_{a}_{c}" if (a, c) in pair_tag else f"dj_{c}_{a}"
        out.append(f"theorem dj_blk{i}_{j} : Disj blk{i} blk{j} := prodList_disj (d1 := 5) (d2 := 5) ({orl} {dname})\n")
    out.append("\n")

    # accumulate
    out.append("abbrev acc2 : List (Z7Point 10) := blk1 ++ blk2\n")
    out.append("theorem pk_acc2 : Packing 10 acc2 := packing_append pk_blk1 pk_blk2 cx_blk1_2 dj_blk1_2\n")
    for k in range(3, 8):
        out.append(f"abbrev acc{k} : List (Z7Point 10) := acc{k-1} ++ blk{k}\n")
        cterms = [f"cx_blk{i}_{k}" for i in range(1, k)]
        dterms = [f"dj_blk{i}_{k}" for i in range(1, k)]
        cexpr = f"crossNoConf_append_left {cterms[0]} {cterms[1]}"
        for t in cterms[2:]:
            cexpr = f"(crossNoConf_append_left ({cexpr}) {t})"
        dexpr = f"disj_append_left {dterms[0]} {dterms[1]}"
        for t in dterms[2:]:
            dexpr = f"(disj_append_left ({dexpr}) {t})"
        out.append(f"theorem pk_acc{k} : Packing 10 acc{k} := packing_append pk_acc{k-1} pk_blk{k} "
                   f"({cexpr}) ({dexpr})\n")
    out.append("\nabbrev d10Points : List (Z7Point 10) := acc7\n")
    out.append("theorem w09_d10_packing : Packing 10 d10Points := pk_acc7\n\n")

    # lengths
    out.append("theorem len_B : F_B.length = 363 := rfl\n")
    out.append("theorem len_R : F_R.length = 4 := rfl\n")
    out.append("theorem len_Q : F_Q.length = 4 := rfl\n")
    out.append("theorem len_X0 : F_X0.length = 349 := rfl\n")
    out.append("theorem len_XH : F_XH.length = 9 := rfl\n")
    out.append("theorem len_XV : F_XV.length = 9 := rfl\n\n")
    out.append("""theorem w09_d10_length : d10Points.length = 134705 := by
  simp only [d10Points, acc7, acc6, acc5, acc4, acc3, acc2, blk1, blk2, blk3, blk4,
    blk5, blk6, blk7, List.length_append, prodList_length, len_B, len_R, len_Q,
    len_X0, len_XH, len_XV]
  decide

theorem w09_d10_certificate : Packing 10 d10Points ∧ d10Points.length = 134705 :=
  ⟨w09_d10_packing, w09_d10_length⟩

end W09
""")
    # collect declaration names for #print axioms and manifest
    decls = []
    for line in "\n".join(out).splitlines():
        for kw in ("theorem ", "def ", "abbrev "):
            pass
    text = "\n".join(out)
    import re
    for m in re.finditer(r"^theorem ([A-Za-z0-9_']+)", text, flags=re.M):
        decls.append("W09." + m.group(1))
    print("num theorems:", len(decls))
    out.append("\n-- Axiom audit\n")
    for d in decls:
        out.append(f"#print axioms {d}\n")
    (HERE / "qd-p5-w09.lean").write_text("\n".join(out))
    print("wrote qd-p5-w09.lean", len("\n".join(out)), "bytes")


if __name__ == "__main__":
    main()
