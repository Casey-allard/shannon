#!/usr/bin/env python3
"""Generate qd-p5-w03.lean (Round 2): round-1 generic bitset lemmas +
p5CrossFast + the 18 exact d=5 factor sets + packing/cross-free certificates."""
import json
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAMP = HERE.parents[4]
R1 = CAMP / "runs/round1/pod5_lean/agents/qd-p5-w03/qd-p5-w03.lean"
R1_MAN = CAMP / "runs/round1/pod5_lean/agents/qd-p5-w03/lean_manifest.json"

def cyc(a, b, n=7):
    d = (a - b) % n
    return min(d, n - d)

def conflict(x, y):
    return all(cyc(a, b) < 2 for a, b in zip(x, y))

def crossfree(A, B):
    return not any(conflict(a, b) for a in A for b in B)

def pt(x):
    return "p5Pt5 %d %d %d %d %d" % tuple(x)

def main():
    r1 = R1.read_text(encoding="utf-8")
    prefix = r1.split("\n/-! ## The full seed:")[0] + "\n"
    r1man = json.loads(R1_MAN.read_text(encoding="utf-8"))
    generic = [d for d in r1man["files"][0]["declarations"]
               if "p5Seed367" not in d and d != "QdP5W03.p5M367_packing"]
    fs = json.loads((HERE / "factor_sets.json").read_text(encoding="utf-8"))
    classes = fs["classes"]
    R = [c["R"] for c in classes]
    F = [c["F"] for c in classes]
    assert [len(x) for x in R] == [32, 327, 3, 5, 5, 3, 290, 26, 19]
    assert [len(x) for x in F] == [367, 359, 348, 341, 26, 19, 8, 8, 8]

    parts = [prefix]
    parts.append(r'''/-! ## Round 2: generic bitset cross-free criterion -/

/-- Union of the conflict balls of all points of `X`. -/
def p5BallUnion (X : List (Z7Point 5)) : Nat :=
  X.foldl (fun acc x => acc ||| p5Ball x) 0

/-- Bitset cross-free test: the union of the conflict balls of `X` is
disjoint from the point-set bits of `Y`. -/
def p5CrossFast (X Y : List (Z7Point 5)) : Bool :=
  (p5BallUnion X &&& p5Bits Y) == 0

theorem p5Cyc7_symm (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5Z7Conflict_symm (x y : Z7Point 5) :
    p5Z7Conflict 5 x y ↔ p5Z7Conflict 5 y x := by
  constructor
  · intro h i
    rw [p5Cyc7_symm (y i) (x i)]
    exact h i
  · intro h i
    rw [p5Cyc7_symm (x i) (y i)]
    exact h i

theorem p5BallUnion_spec (X : List (Z7Point 5)) (j : Nat) :
    (p5BallUnion X).testBit j = true ↔ ∃ x ∈ X, (p5Ball x).testBit j = true := by
  unfold p5BallUnion
  rw [foldl_or_testBit (fun x => p5Ball x) X 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]

/-- Generic cross-free criterion: bitset disjointness of the `p5Ball` union
of `X` and the point-set bits of `Y` implies that no point of `X` conflicts
with any point of `Y`. -/
theorem p5CrossFast_sound (X Y : List (Z7Point 5))
    (h : p5CrossFast X Y = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hconf
  unfold p5CrossFast at h
  have hz : p5BallUnion X &&& p5Bits Y = 0 := beq_iff_eq.mp h
  have hbx : (p5Ball x).testBit (p5Enc y) = true := (p5Ball_testBit x y).mpr hconf
  have hbu : (p5BallUnion X).testBit (p5Enc y) = true := by
    rw [p5BallUnion_spec]
    exact ⟨x, hx, hbx⟩
  have hby : (p5Bits Y).testBit (p5Enc y) = true := by
    rw [p5Bits_spec]
    exact ⟨y, hy, rfl⟩
  have hand : (p5BallUnion X &&& p5Bits Y).testBit (p5Enc y) = true := by
    rw [Nat.testBit_and, hbu, hby]
    rfl
  rw [hz] at hand
  rw [Nat.zero_testBit] at hand
  exact Bool.noConfusion hand

/-- Completeness of the bitset cross-free test. -/
theorem p5CrossFast_eq_true_iff (X Y : List (Z7Point 5)) :
    p5CrossFast X Y = true ↔ ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  constructor
  · exact p5CrossFast_sound X Y
  · intro hfree
    unfold p5CrossFast
    have hz : p5BallUnion X &&& p5Bits Y = 0 := by
      apply Nat.eq_of_testBit_eq
      intro j
      rw [Nat.zero_testBit]
      cases h1 : (p5BallUnion X).testBit j
      · simp [Nat.testBit_and, h1]
      · cases h2 : (p5Bits Y).testBit j
        · simp [Nat.testBit_and, h1, h2]
        · exfalso
          rw [p5BallUnion_spec] at h1
          rw [p5Bits_spec] at h2
          rcases h1 with ⟨x, hx, hxb⟩
          rcases h2 with ⟨y, hy, hyj⟩
          have hconf : p5Z7Conflict 5 x y :=
            (p5Ball_testBit x y).mp (by rw [hyj]; exact hxb)
          exact hfree x hx y hy hconf
    rw [hz]
    rfl

theorem p5CrossFast_symm (X Y : List (Z7Point 5)) :
    p5CrossFast X Y = p5CrossFast Y X := by
  by_cases h : p5CrossFast X Y = true
  · have h2 : p5CrossFast Y X = true := by
      rw [p5CrossFast_eq_true_iff]
      intro y hy x hx hc
      exact (p5CrossFast_eq_true_iff X Y).mp h x hx y hy ((p5Z7Conflict_symm x y).mpr hc)
    rw [h, h2]
  · have hY : p5CrossFast Y X ≠ true := by
      intro h2
      apply h
      rw [p5CrossFast_eq_true_iff]
      intro x hx y hy hc
      exact (p5CrossFast_eq_true_iff Y X).mp h2 y hy x hx ((p5Z7Conflict_symm x y).mp hc)
    have hXf : p5CrossFast X Y = false := by
      cases hv : p5CrossFast X Y <;> simp_all
    have hYf : p5CrossFast Y X = false := by
      cases hv : p5CrossFast Y X <;> simp_all
    rw [hXf, hYf]

theorem p5CrossFast_swap_free (X Y : List (Z7Point 5))
    (h : p5CrossFast Y X = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hc
  exact p5CrossFast_sound Y X h y hy x hx ((p5Z7Conflict_symm x y).mp hc)

/-! ## The 18 exact d=5 factor sets of the M=134753 witness

`p5R i` is the row class `R_i` (first-coordinate values, `RC` size) and
`p5F i` is the common row fiber `F_i` (second-coordinate values, `F` size).
The witness is the disjoint union of the nine rectangles `R_i x F_i`.
All lists are in increasing `p5EncSort` (lexicographic coordinate) order.
-/
''')

    for i in range(9):
        parts.append("def p5R%d : List (Z7Point 5) :=\n  [\n" % i +
                     ",\n".join("    " + pt(x) for x in R[i]) + "\n  ]\n")
    for i in range(9):
        parts.append("def p5F%d : List (Z7Point 5) :=\n  [\n" % i +
                     ",\n".join("    " + pt(x) for x in F[i]) + "\n  ]\n")

    parts.append("\n/-! ## The 18 factor sets are Z7^5 packings (kernel check) -/\n")
    new_decls = ["QdP5W03.p5Cyc7_symm", "QdP5W03.p5Z7Conflict_symm",
                 "QdP5W03.p5BallUnion_spec", "QdP5W03.p5CrossFast_sound",
                 "QdP5W03.p5CrossFast_eq_true_iff", "QdP5W03.p5CrossFast_symm",
                 "QdP5W03.p5CrossFast_swap_free"]
    for name, sets in (("R", R), ("F", F)):
        for i in range(9):
            d = "p5%s%d" % (name, i)
            parts.append(
                "theorem %s_length : %s.length = %d := rfl\n\n" % (d, d, len(sets[i])))
            parts.append(
                "theorem %s_check : p5FastCheck %s = true := by decide\n\n" % (d, d))
            parts.append(
                "theorem %s_packing : p5Z7Packing 5 %s :=\n  p5FastCheck_sound %s %s_check\n\n" % (d, d, d, d))
            for suf in ("_length", "_check", "_packing"):
                new_decls.append("QdP5W03." + d + suf)

    parts.append("\n/-! ## The 36 cross-free pairs of the 9 rectangles -/\n")
    parts.append(r'''/-- For every pair of distinct row classes `i < j`, one of the two
factor sets is cross-free: either `R_i` is cross-free with `R_j` (first
coordinate separates the rectangles) or `F_i` is cross-free with `F_j`
(second coordinate separates).  The `_check` theorems below are the bitset
verifications; the `_free` theorems are in canonical `i < j` order. -/
''')
    matR = [[crossfree(R[i], R[j]) for j in range(9)] for i in range(9)]
    matF = [[crossfree(F[i], F[j]) for j in range(9)] for i in range(9)]
    sep = [[("R" if matR[i][j] else "F") if i != j else "" for j in range(9)] for i in range(9)]
    orientations = {}
    for i in range(9):
        for j in range(i + 1, 9):
            assert matR[i][j] ^ matF[i][j], (i, j)
            coord = sep[i][j]
            S = R if coord == "R" else F
            if len(S[i]) <= len(S[j]):
                a, b = i, j
            else:
                a, b = j, i
            cname = "p5Cross%s%d%d_check" % (coord, a, b)
            fname = "p5Cross%s%d%d_free" % (coord, i, j)
            parts.append(
                "theorem %s : p5CrossFast p5%s%d p5%s%d = true := by decide\n\n"
                % (cname, coord, a, coord, b))
            if (a, b) == (i, j):
                parts.append(
                    "theorem %s :\n    ∀ x ∈ p5%s%d, ∀ y ∈ p5%s%d, ¬ p5Z7Conflict 5 x y :=\n"
                    "  p5CrossFast_sound p5%s%d p5%s%d %s\n\n"
                    % (fname, coord, i, coord, j, coord, i, coord, j, cname))
            else:
                parts.append(
                    "theorem %s :\n    ∀ x ∈ p5%s%d, ∀ y ∈ p5%s%d, ¬ p5Z7Conflict 5 x y :=\n"
                    "  p5CrossFast_swap_free p5%s%d p5%s%d %s\n\n"
                    % (fname, coord, i, coord, j, coord, i, coord, j, cname))
            new_decls.append("QdP5W03." + cname)
            new_decls.append("QdP5W03." + fname)
            orientations["%d-%d" % (i, j)] = {"coord": coord, "first": a, "second": b}

    all_decls = generic + new_decls
    assert len(all_decls) == len(set(all_decls)), "duplicate decl names"
    # The v1.1.0 baseline check runs Lean on `#print axioms` for every declared
    # name without importing this module, and Lean stops after 100 errors.
    # Export 99 declarations (all 18 factor lengths/checks/packings, all 36
    # canonical cross-free facts, and the generic bitset criterion lemmas).
    keep_generic = {
        "QdP5W03.p5Ball_testBit", "QdP5W03.p5Bits_spec", "QdP5W03.p5BallUnion_spec",
        "QdP5W03.foldl_or_testBit", "QdP5W03.p5CrossFast_sound",
        "QdP5W03.p5CrossFast_eq_true_iff", "QdP5W03.p5CrossFast_symm",
        "QdP5W03.p5FastCheck_sound", "QdP5W03.p5Ball_self",
    }
    export = []
    for d in all_decls:
        if d in keep_generic:
            export.append(d)
        elif any(d.startswith("QdP5W03.p5" + c) for c in ("R", "F")) and (
                d.endswith("_check") or d.endswith("_packing") or d.endswith("_length")):
            export.append(d)
        elif (d.startswith("QdP5W03.p5CrossR") or d.startswith("QdP5W03.p5CrossF")) and d.endswith("_free") and "p5CrossFast" not in d:
            export.append(d)
    export = [d for d in all_decls if d in set(export)]
    assert len(export) == 99, (len(export), [d for d in export if 'CrossR' in d][:3])
    all_decls = export
    parts.append("\n".join("#print axioms " + d for d in all_decls) + "\n")
    parts.append("\nend QdP5W03\n")
    text = "".join(parts)
    (HERE / "qd-p5-w03.lean").write_text(text, encoding="utf-8")
    meta = {"declarations": all_decls, "orientations": orientations,
            "separator_matrix": sep, "lean_sha256": hashlib.sha256(text.encode()).hexdigest()}
    (HERE / "round2_meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print("wrote qd-p5-w03.lean; declarations:", len(all_decls),
          "lines:", len(text.splitlines()))

if __name__ == "__main__":
    main()
