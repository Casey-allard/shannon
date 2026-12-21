#!/opt/homebrew/opt/python@3.15/bin/python3
"""Generate the Lean seed-d5 witness file and benchmark subsets.

Reads the read-only seed ../../../../../seeds/d5_M367.txt (367 rows of 5 digits)
and emits a self-contained Init-only Lean file containing:
  * the canonical Pod5 definitions from WORKER_BRIEF.md section 3,
  * a computable Bool checker for Z_7^5 packings,
  * soundness proofs of the checker,
  * the literal list of points and a kernel `decide` proof of the full check.
"""
import argparse
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SEED = (HERE / "../../../../../seeds/d5_M367.txt").resolve()

HEADER = r'''import Init
import Init.Omega

namespace Pod5

/-! Canonical definitions from WORKER_BRIEF §3 (pod5_lean). -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! Concrete point constructors for the seed data. -/

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

def p5Pt5 (a b c d e : Nat) : Z7Point 5 :=
  fun i =>
    if i.val = 0 then p5Z7 a
    else if i.val = 1 then p5Z7 b
    else if i.val = 2 then p5Z7 c
    else if i.val = 3 then p5Z7 d
    else if i.val = 4 then p5Z7 e
    else p5Z7 0

/-! Computable Bool checker and its soundness. -/

def p5Idx5 : List (Fin 5) := [0, 1, 2, 3, 4]

theorem p5Idx5_eq_finRange : p5Idx5 = List.finRange 5 := by decide

theorem p5MemIdx5 (i : Fin 5) : i ∈ p5Idx5 := by
  rw [p5Idx5_eq_finRange]
  exact List.mem_finRange i

/-- Bool test for a conflicting pair: some coordinate has cyclic distance < 2. -/
def p5Z7ConflictB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => decide (p5Cyc 7 (x i).val (y i).val < 2))

theorem p5Z7ConflictB_iff (x y : Z7Point 5) :
    p5Z7ConflictB x y = true ↔ p5Z7Conflict 5 x y := by
  constructor
  · intro h i
    have h' := (List.all_eq_true.mp h) i (p5MemIdx5 i)
    exact of_decide_eq_true h'
  · intro h
    apply List.all_eq_true.mpr
    intro i _
    exact decide_eq_true (h i)

/-- Bool test for equality of two `Z_7^5` points. -/
def p5PointEqB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => decide ((x i).val = (y i).val))

theorem p5PointEqB_iff (x y : Z7Point 5) :
    p5PointEqB x y = true ↔ x = y := by
  constructor
  · intro h
    funext i
    have h' := (List.all_eq_true.mp h) i (p5MemIdx5 i)
    exact Fin.eq_of_val_eq (of_decide_eq_true h')
  · intro h
    cases h
    apply List.all_eq_true.mpr
    intro i _
    exact decide_eq_true rfl

/-- Check one point against all points in a tail: both conflict orientations and
distinctness. -/
def p5OkWith (x : Z7Point 5) (ys : List (Z7Point 5)) : Bool :=
  ys.all (fun y =>
    (! p5Z7ConflictB x y) && (! p5Z7ConflictB y x) && (! p5PointEqB x y))

/-- Pairwise checker over a list of `Z_7^5` points (cubic if unfolded naively,
quadratic pair checks in the recursive presentation). -/
def p5CheckList : List (Z7Point 5) → Bool
  | [] => true
  | x :: xs => p5OkWith x xs && p5CheckList xs

theorem p5And_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem p5And_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem p5Not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

theorem p5OkWith_spec {x y : Z7Point 5} {ys : List (Z7Point 5)}
    (h : p5OkWith x ys = true) (hy : y ∈ ys) :
    p5Z7ConflictB x y = false ∧ p5Z7ConflictB y x = false ∧ p5PointEqB x y = false := by
  have h1 := (List.all_eq_true.mp h) y hy
  have h2 := p5And_right h1
  have h23 := p5And_left h1
  exact ⟨p5Not_true (p5And_left h23), p5Not_true (p5And_right h23), p5Not_true h2⟩

theorem p5CheckList_sound : ∀ S : List (Z7Point 5),
    p5CheckList S = true → p5Z7Packing 5 S := by
  intro S
  induction S with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro x hx; cases hx⟩
  | cons x xs ih =>
      intro h
      change (p5OkWith x xs && p5CheckList xs) = true at h
      have h1 : p5OkWith x xs = true := p5And_left h
      have h2 : p5CheckList xs = true := p5And_right h
      obtain ⟨hnd_xs, hconf_xs⟩ := ih h2
      have hxnotmem : x ∉ xs := by
        intro hmem
        have hs := p5OkWith_spec h1 hmem
        have hself : p5PointEqB x x = true := (p5PointEqB_iff x x).mpr rfl
        rw [hself] at hs
        exact Bool.noConfusion hs.2.2
      refine ⟨List.nodup_cons.mpr ⟨hxnotmem, hnd_xs⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with ha0 | ha'
      · subst a
        rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          exact absurd rfl hne
        · intro hconf
          have hs := p5OkWith_spec h1 hb'
          have ht : p5Z7ConflictB x b = true := (p5Z7ConflictB_iff x b).mpr hconf
          rw [hs.1] at ht
          exact Bool.noConfusion ht
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          intro hconf
          have hs := p5OkWith_spec h1 ha'
          have ht : p5Z7ConflictB a x = true := (p5Z7ConflictB_iff a x).mpr hconf
          rw [hs.2.1] at ht
          exact Bool.noConfusion ht
        · exact hconf_xs a ha' b hb' hne

/-! Literal witness data: {N} rows of `d5_M367.txt` (read-only seed input). -/

def p5SeedD5 : List (Z7Point 5) :=
'''


def build(n: int, theorem_name: str = "p5SeedD5_packing") -> str:
    rows = []
    with open(SEED, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            vals = tuple(int(x) for x in s.split())
            assert len(vals) == 5 and all(0 <= v < 7 for v in vals), (s, vals)
            rows.append(vals)
    assert len(rows) == 367, len(rows)
    use = rows[:n]
    lines = []
    for idx, (a, b, c, d, e) in enumerate(use):
        prefix = "  [ " if idx == 0 else "  , "
        lines.append(f"{prefix}p5Pt5 {a} {b} {c} {d} {e}")
    lines.append("  ]")
    body = "\n".join(lines)
    footer = f'''

theorem p5Seed_check : p5CheckList p5SeedD5 = true := by decide

theorem p5SeedD5_length : p5SeedD5.length = {n} := rfl

theorem {theorem_name} :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = {n} :=
  ⟨p5SeedD5, p5CheckList_sound p5SeedD5 p5Seed_check, p5SeedD5_length⟩

end Pod5

#print axioms Pod5.p5Z7ConflictB_iff
#print axioms Pod5.p5PointEqB_iff
#print axioms Pod5.p5CheckList_sound
#print axioms Pod5.p5Seed_check
#print axioms Pod5.p5SeedD5_length
#print axioms Pod5.{theorem_name}
'''
    return HEADER.replace("{N}", str(n)) + body + footer


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=367)
    ap.add_argument("--out", default="lq-p5-w18.lean")
    ap.add_argument("--theorem-name", default="p5SeedD5_packing")
    args = ap.parse_args()
    text = build(args.n, args.theorem_name)
    out = HERE / args.out
    out.write_text(text, encoding="utf-8")
    digest = hashlib.sha256(text.encode()).hexdigest()
    with open(SEED, "rb") as fh:
        seed_digest = hashlib.sha256(fh.read()).hexdigest()
    print(f"wrote {out.name}: n={args.n}, bytes={len(text.encode())}, sha256={digest}")
    print(f"seed={(SEED)} sha256={seed_digest}")


if __name__ == "__main__":
    main()
