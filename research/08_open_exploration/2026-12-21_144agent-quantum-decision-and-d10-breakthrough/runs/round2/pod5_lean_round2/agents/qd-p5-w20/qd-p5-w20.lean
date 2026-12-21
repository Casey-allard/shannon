/-
  qd-p5-w20 -- exact arithmetic in `Q(zeta_7) = Q[x] / (Phi_7)`,
  `Phi_7 = 1 + x + ... + x^6`, for the cyclotomic POVM / Pod 2 track.

  Pure Lean 4.32.2, `Init` only.  No `#eval`, no `native_decide`, no
  `sorry`/`admit`, no custom axioms.  All definitions are computable and
  exact; the concrete identities in the `KernelChecks` section are proved
  by kernel `decide` (the local reducibility override merely unfolds the
  irreducible core `Rat` operations so the kernel can evaluate them; it
  adds no axioms and no trust).

  API summary (all names are in namespace `Pod5.QC7`):

    structure QC7       canonical 6 coefficients c0..c5 of 1, zeta, ..., zeta^5
    zero one zeta       canonical elements
    add neg sub mul pow ring operations
    scale q a           rational scalar multiplication (q : Rat)
    ofRat q ofInt n     constants in the rational subfield Q
    conj a              zeta |-> zeta^{-1} = zeta^6
    norm a              a * conj(a) (Hermitian norm form)
    Real a              conjugation-fixed predicate (maximal real subfield)
    rePart a imPart a   a = rePart a + imPart a * sqrt(-7), both real
    sqrtNeg7            sqrt(-7) = 1 + 2 zeta + 2 zeta^2 + 2 zeta^4
    SqSum r             r is a sum of squares of real elements (positivity)
    Raw7 Raw13 lift ofRaw polyMul7 reduce13
                        degree <= 12 polynomial product reduction mod Phi_7
    ext, add_comm, ..., mul_assoc, mul_add, add_mul,
    conj_add, conj_mul, conj_conj, real_iff, real_mul_conj,
    norm_decomp, norm_sqSum, reduce13_polyMul7_lift, zeta_pow7,
    phi7_eq_zero, conj_zeta, ...
-/

import Init
import Init.Omega

namespace Pod5

structure QC7 where
  c0 : Rat
  c1 : Rat
  c2 : Rat
  c3 : Rat
  c4 : Rat
  c5 : Rat
  deriving DecidableEq

namespace QC7

theorem ext {a b : QC7} (h0 : a.c0 = b.c0) (h1 : a.c1 = b.c1) (h2 : a.c2 = b.c2)
    (h3 : a.c3 = b.c3) (h4 : a.c4 = b.c4) (h5 : a.c5 = b.c5) : a = b := by
  cases a; cases b; simp only at h0 h1 h2 h3 h4 h5; rw [h0, h1, h2, h3, h4, h5]

def zero : QC7 := ⟨0, 0, 0, 0, 0, 0⟩
def one : QC7 := ⟨1, 0, 0, 0, 0, 0⟩
def zeta : QC7 := ⟨0, 1, 0, 0, 0, 0⟩

def add (a b : QC7) : QC7 :=
  ⟨a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2,
   a.c3 + b.c3, a.c4 + b.c4, a.c5 + b.c5⟩

def neg (a : QC7) : QC7 :=
  ⟨-a.c0, -a.c1, -a.c2, -a.c3, -a.c4, -a.c5⟩

def sub (a b : QC7) : QC7 := add a (neg b)

def scale (q : Rat) (a : QC7) : QC7 :=
  ⟨q * a.c0, q * a.c1, q * a.c2, q * a.c3, q * a.c4, q * a.c5⟩

def ofRat (q : Rat) : QC7 := ⟨q, 0, 0, 0, 0, 0⟩

def ofInt (n : Int) : QC7 := ofRat (n : Rat)

def mul (a b : QC7) : QC7 :=
  let d0 := a.c0*b.c0
  let d1 := a.c0*b.c1 + a.c1*b.c0
  let d2 := a.c0*b.c2 + a.c1*b.c1 + a.c2*b.c0
  let d3 := a.c0*b.c3 + a.c1*b.c2 + a.c2*b.c1 + a.c3*b.c0
  let d4 := a.c0*b.c4 + a.c1*b.c3 + a.c2*b.c2 + a.c3*b.c1 + a.c4*b.c0
  let d5 := a.c0*b.c5 + a.c1*b.c4 + a.c2*b.c3 + a.c3*b.c2 + a.c4*b.c1 + a.c5*b.c0
  let d6 := a.c1*b.c5 + a.c2*b.c4 + a.c3*b.c3 + a.c4*b.c2 + a.c5*b.c1
  let d7 := a.c2*b.c5 + a.c3*b.c4 + a.c4*b.c3 + a.c5*b.c2
  let d8 := a.c3*b.c5 + a.c4*b.c4 + a.c5*b.c3
  let d9 := a.c4*b.c5 + a.c5*b.c4
  let d10 := a.c5*b.c5
  ⟨d0 + d7 - d6, d1 + d8 - d6, d2 + d9 - d6,
   d3 + d10 - d6, d4 - d6, d5 - d6⟩

def pow (a : QC7) : Nat → QC7
  | 0 => one
  | n + 1 => mul (pow a n) a

def conj (a : QC7) : QC7 :=
  ⟨a.c0 - a.c1, -a.c1, -a.c1 + a.c5, -a.c1 + a.c4, -a.c1 + a.c3, -a.c1 + a.c2⟩

def norm (a : QC7) : QC7 := mul a (conj a)

def phi7 : QC7 :=
  add (add (add (add (add (add one zeta) (pow zeta 2)) (pow zeta 3)) (pow zeta 4)) (pow zeta 5)) (pow zeta 6)

/-! ### Ring laws -/

theorem add_comm (a b : QC7) : add a b = add b a := by
  apply ext <;> simp only [add] <;> grind

theorem add_assoc (a b c : QC7) : add (add a b) c = add a (add b c) := by
  apply ext <;> simp only [add] <;> grind

theorem add_zero (a : QC7) : add a zero = a := by
  apply ext <;> simp only [add, zero] <;> grind

theorem zero_add (a : QC7) : add zero a = a := by
  apply ext <;> simp only [add, zero] <;> grind

theorem neg_add_cancel (a : QC7) : add (neg a) a = zero := by
  apply ext <;> simp only [add, neg, zero] <;> grind

theorem add_neg_cancel (a : QC7) : add a (neg a) = zero := by
  apply ext <;> simp only [add, neg, zero] <;> grind

theorem mul_comm (a b : QC7) : mul a b = mul b a := by
  apply ext <;> simp only [mul] <;> grind

theorem mul_assoc (a b c : QC7) : mul (mul a b) c = mul a (mul b c) := by
  apply ext <;> simp only [mul] <;> grind

theorem one_mul (a : QC7) : mul one a = a := by
  apply ext <;> simp only [mul, one] <;> grind

theorem mul_one (a : QC7) : mul a one = a := by
  apply ext <;> simp only [mul, one] <;> grind

theorem mul_zero (a : QC7) : mul a zero = zero := by
  apply ext <;> simp only [mul, zero] <;> grind

theorem zero_mul (a : QC7) : mul zero a = zero := by
  apply ext <;> simp only [mul, zero] <;> grind

theorem mul_add (a b c : QC7) : mul a (add b c) = add (mul a b) (mul a c) := by
  apply ext <;> simp only [mul, add] <;> grind

theorem add_mul (a b c : QC7) : mul (add a b) c = add (mul a c) (mul b c) := by
  apply ext <;> simp only [mul, add] <;> grind

theorem neg_mul (a b : QC7) : mul (neg a) b = neg (mul a b) := by
  apply ext <;> simp only [mul, neg] <;> grind

theorem mul_neg (a b : QC7) : mul a (neg b) = neg (mul a b) := by
  apply ext <;> simp only [mul, neg] <;> grind

theorem sub_eq (a b : QC7) : sub a b = add a (neg b) := rfl

/-! ### Scalar and rational-constant laws -/

theorem scale_add (q : Rat) (a b : QC7) : scale q (add a b) = add (scale q a) (scale q b) := by
  apply ext <;> simp only [scale, add] <;> grind

theorem scale_neg (q : Rat) (a : QC7) : scale q (neg a) = neg (scale q a) := by
  apply ext <;> simp only [scale, neg] <;> grind

theorem scale_sub (q : Rat) (a b : QC7) : scale q (sub a b) = sub (scale q a) (scale q b) := by
  apply ext <;> simp only [scale, sub, add, neg] <;> grind

theorem scale_scale (p q : Rat) (a : QC7) : scale p (scale q a) = scale (p * q) a := by
  apply ext <;> simp only [scale] <;> grind

theorem scale_one (a : QC7) : scale 1 a = a := by
  apply ext <;> simp only [scale] <;> grind

theorem scale_zero (q : Rat) : scale q zero = zero := by
  apply ext <;> simp only [scale, zero] <;> grind

theorem ofRat_add (p q : Rat) : ofRat (p + q) = add (ofRat p) (ofRat q) := by
  apply ext <;> simp only [ofRat, add] <;> grind

theorem ofRat_neg (p : Rat) : ofRat (-p) = neg (ofRat p) := by
  apply ext <;> simp only [ofRat, neg] <;> grind

theorem ofRat_mul (p q : Rat) : ofRat (p * q) = mul (ofRat p) (ofRat q) := by
  apply ext <;> simp only [ofRat, mul] <;> grind

theorem ofRat_one : ofRat 1 = one := by decide

theorem ofRat_zero : ofRat 0 = zero := by decide

theorem scale_eq_mul_ofRat (q : Rat) (a : QC7) : scale q a = mul (ofRat q) a := by
  apply ext <;> simp only [scale, mul, ofRat] <;> grind

theorem scale_add_scale (p q : Rat) (a : QC7) : add (scale p a) (scale q a) = scale (p + q) a := by
  apply ext <;> simp only [scale, add] <;> grind

/-! ### Conjugation -/

theorem conj_zero : conj zero = zero := by
  apply ext <;> simp only [conj, zero] <;> grind

theorem conj_one : conj one = one := by
  apply ext <;> simp only [conj, one] <;> grind

theorem conj_add (a b : QC7) : conj (add a b) = add (conj a) (conj b) := by
  apply ext <;> simp only [conj, add] <;> grind

theorem conj_neg (a : QC7) : conj (neg a) = neg (conj a) := by
  apply ext <;> simp only [conj, neg] <;> grind

theorem conj_sub (a b : QC7) : conj (sub a b) = sub (conj a) (conj b) := by
  apply ext <;> simp only [conj, sub, add, neg] <;> grind

theorem conj_mul (a b : QC7) : conj (mul a b) = mul (conj a) (conj b) := by
  apply ext <;> simp only [conj, mul] <;> grind

theorem conj_scale (q : Rat) (a : QC7) : conj (scale q a) = scale q (conj a) := by
  apply ext <;> simp only [conj, scale] <;> grind

theorem conj_ofRat (q : Rat) : conj (ofRat q) = ofRat q := by
  apply ext <;> simp only [conj, ofRat] <;> grind

theorem conj_conj (a : QC7) : conj (conj a) = a := by
  apply ext <;> simp only [conj] <;> grind

theorem conj_pow (a : QC7) (n : Nat) : conj (pow a n) = pow (conj a) n := by
  induction n with
  | zero => simp only [pow]; exact conj_one
  | succ n ih =>
      simp only [pow]
      rw [conj_mul, ih]

/-! ### Real subfield -/

def Real (a : QC7) : Prop := conj a = a

theorem real_iff (a : QC7) : Real a ↔ a.c1 = 0 ∧ a.c2 = a.c5 ∧ a.c3 = a.c4 := by
  unfold Real
  constructor
  · intro h
    have h1 := congrArg QC7.c1 h
    have h2 := congrArg QC7.c2 h
    have h3 := congrArg QC7.c3 h
    simp only [conj] at h1 h2 h3
    refine ⟨?_, ?_, ?_⟩ <;> grind
  · rintro ⟨h1, h2, h3⟩
    apply ext <;> simp only [conj] <;> grind

theorem real_zero : Real zero := conj_zero

theorem real_one : Real one := conj_one

theorem real_ofRat (q : Rat) : Real (ofRat q) := by
  unfold Real
  apply ext <;> simp only [conj, ofRat] <;> grind

theorem real_add {a b : QC7} (ha : Real a) (hb : Real b) : Real (add a b) := by
  unfold Real at *
  rw [conj_add, ha, hb]

theorem real_neg {a : QC7} (ha : Real a) : Real (neg a) := by
  unfold Real at *
  rw [conj_neg, ha]

theorem real_scale (q : Rat) {a : QC7} (ha : Real a) : Real (scale q a) := by
  unfold Real at *
  rw [conj_scale, ha]

theorem real_mul {a b : QC7} (ha : Real a) (hb : Real b) : Real (mul a b) := by
  unfold Real at *
  rw [conj_mul, ha, hb]

theorem real_conj {a : QC7} (ha : Real a) : conj a = a := ha

theorem real_conj_iff (a : QC7) : Real (conj a) ↔ Real a := by
  unfold Real
  rw [conj_conj]
  constructor <;> intro h <;> exact h.symm

theorem real_mul_conj (a : QC7) : Real (mul a (conj a)) := by
  unfold Real
  rw [conj_mul, conj_conj, mul_comm]

theorem mul_conj_comm (a : QC7) : mul (conj a) a = mul a (conj a) := mul_comm _ _

theorem conj_mul_conj (a b : QC7) : conj (mul a (conj b)) = mul b (conj a) := by
  rw [conj_mul, conj_conj, mul_comm]


/-- `sqrt(-7) = 2(zeta + zeta^2 + zeta^4) + 1` in `Q(zeta_7)`. -/
def sqrtNeg7 : QC7 := ⟨1, 2, 2, 0, 2, 0⟩

/-! ### Kernel-checked concrete identities -/

section KernelChecks
set_option allowUnsafeReducibility true
attribute [local reducible] Rat.add Rat.mul Rat.sub Rat.neg

theorem zeta_pow7 : pow zeta 7 = one := by decide

theorem phi7_eq_zero : phi7 = zero := by decide

theorem conj_zeta : conj zeta = pow zeta 6 := by decide

theorem zeta_pow8 : pow zeta 8 = zeta := by decide

theorem sqrtNeg7_sq : mul sqrtNeg7 sqrtNeg7 = ofRat (-7) := by decide

theorem conj_sqrtNeg7 : conj sqrtNeg7 = neg sqrtNeg7 := by decide

theorem zeta_mul_zeta6 : mul zeta (pow zeta 6) = one := by decide

end KernelChecks

/-! ### Hermitian norm, real and imaginary parts, positivity -/

def rePart (a : QC7) : QC7 := scale (1 / 2) (add a (conj a))

def imPart (a : QC7) : QC7 := scale (-1 / 14) (mul (sub a (conj a)) sqrtNeg7)

theorem real_rePart (a : QC7) : Real (rePart a) := by
  unfold Real rePart
  rw [conj_scale, conj_add, conj_conj, add_comm (conj a) a]

theorem real_imPart (a : QC7) : Real (imPart a) := by
  unfold Real imPart
  apply ext <;> simp only [conj, scale, mul, sub, add, neg, sqrtNeg7] <;> grind

theorem decomp (a : QC7) : a = add (rePart a) (mul (imPart a) sqrtNeg7) := by
  apply ext <;> simp only [rePart, imPart, scale, mul, sub, add, neg, conj, sqrtNeg7] <;> grind

private theorem neg_neg (a : QC7) : neg (neg a) = a := by
  apply ext <;> simp only [neg] <;> grind

private theorem scale_neg_left (q : Rat) (a : QC7) : scale (-q) a = neg (scale q a) := by
  apply ext <;> simp only [scale, neg] <;> grind

private theorem sum_diff_sq (x p : QC7) :
    mul (add x p) (sub x p) = sub (mul x x) (mul p p) := by
  apply ext <;> simp only [mul, add, sub, neg] <;> grind

private theorem mul_mul_mul_comm (a b c d : QC7) :
    mul (mul a b) (mul c d) = mul (mul a c) (mul b d) := by
  calc mul (mul a b) (mul c d)
      = mul a (mul b (mul c d)) := mul_assoc a b (mul c d)
    _ = mul a (mul (mul b c) d) := by rw [← mul_assoc b c d]
    _ = mul a (mul (mul c b) d) := by rw [mul_comm b c]
    _ = mul a (mul c (mul b d)) := by rw [mul_assoc c b d]
    _ = mul (mul a c) (mul b d) := by rw [← mul_assoc a c (mul b d)]

private theorem conj_decomp (a : QC7) :
    conj a = sub (rePart a) (mul (imPart a) sqrtNeg7) := by
  have h := congrArg conj (decomp a)
  rw [conj_add, conj_mul, real_rePart a, real_imPart a, conj_sqrtNeg7] at h
  rw [h, mul_neg, sub_eq]

private theorem mul_sqrtNeg7_sq_scale (y : QC7) :
    mul (mul y sqrtNeg7) (mul y sqrtNeg7) = scale (-7) (mul y y) := by
  rw [mul_mul_mul_comm y sqrtNeg7 y sqrtNeg7, sqrtNeg7_sq,
      mul_comm (mul y y) (ofRat (-7))]
  exact (scale_eq_mul_ofRat (-7) (mul y y)).symm

private theorem norm_decomp_of (a x y : QC7)
    (hx : a = add x (mul y sqrtNeg7))
    (hy : conj a = sub x (mul y sqrtNeg7)) :
    norm a = add (mul x x) (scale 7 (mul y y)) := by
  unfold norm
  rw [hy, hx, sum_diff_sq x (mul y sqrtNeg7), mul_sqrtNeg7_sq_scale y, sub_eq,
      scale_neg_left 7 (mul y y), neg_neg]

theorem norm_decomp (a : QC7) :
    norm a = add (mul (rePart a) (rePart a)) (scale 7 (mul (imPart a) (imPart a))) :=
  norm_decomp_of a (rePart a) (imPart a) (decomp a) (conj_decomp a)

private theorem mul_scale2_sq (y : QC7) :
    mul (scale 2 y) (scale 2 y) = scale 4 (mul y y) := by
  apply ext <;> simp only [mul, scale] <;> grind

private theorem scale4_split (x : QC7) : scale 4 x = add x (add x (add x x)) := by
  apply ext <;> simp only [scale, add] <;> grind

private theorem scale7_split (x : QC7) :
    scale 7 x = add (scale 4 x) (add x (add x x)) := by
  apply ext <;> simp only [scale, add] <;> grind

private theorem scale7_eq (y : QC7) :
    scale 7 (mul y y) =
      add (mul (scale 2 y) (scale 2 y)) (add (mul y y) (add (mul y y) (mul y y))) := by
  rw [scale7_split, mul_scale2_sq, scale4_split]

def listSum : List QC7 → QC7
  | [] => zero
  | x :: xs => add x (listSum xs)

private theorem listSum_append (l1 l2 : List QC7) :
    listSum (l1 ++ l2) = add (listSum l1) (listSum l2) := by
  induction l1 with
  | nil => simp only [List.nil_append, listSum, zero_add]
  | cons x xs ih =>
      simp only [List.cons_append, listSum, ih, add_assoc]

def SqSum (r : QC7) : Prop :=
  ∃ l : List QC7, (∀ x ∈ l, Real x) ∧ r = listSum (l.map (fun x => mul x x))

private theorem real_listSum {l : List QC7} (h : ∀ x ∈ l, Real x) : Real (listSum l) := by
  induction l with
  | nil => exact real_zero
  | cons x xs ih =>
      simp only [listSum]
      exact real_add (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

theorem sqSum_real {r : QC7} (h : SqSum r) : Real r := by
  obtain ⟨l, hl, e⟩ := h
  rw [e]
  apply real_listSum
  intro y hy
  rw [List.mem_map] at hy
  obtain ⟨x, hx, rfl⟩ := hy
  exact real_mul (hl x hx) (hl x hx)

theorem sqSum_of_real_sq (x : QC7) (hx : Real x) : SqSum (mul x x) := by
  refine ⟨[x], ?_, ?_⟩
  · intro y hy
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hy
    rw [hy]
    exact hx
  · simp only [List.map_cons, List.map_nil, listSum, add_zero]

theorem sqSum_add {a b : QC7} (ha : SqSum a) (hb : SqSum b) : SqSum (add a b) := by
  obtain ⟨l1, h1, e1⟩ := ha
  obtain ⟨l2, h2, e2⟩ := hb
  refine ⟨l1 ++ l2, ?_, ?_⟩
  · intro x hx
    rcases (List.mem_append.mp hx) with h | h
    · exact h1 x h
    · exact h2 x h
  · rw [e1, e2, List.map_append, listSum_append]

private theorem norm_eq_list (a : QC7) :
    norm a = listSum
      [mul (rePart a) (rePart a),
       mul (scale 2 (imPart a)) (scale 2 (imPart a)),
       mul (imPart a) (imPart a),
       mul (imPart a) (imPart a),
       mul (imPart a) (imPart a)] := by
  rw [norm_decomp a, scale7_eq (imPart a)]
  simp only [listSum, add_zero]

theorem norm_sqSum (a : QC7) : SqSum (norm a) := by
  refine ⟨[rePart a, scale 2 (imPart a), imPart a, imPart a, imPart a], ?_, ?_⟩
  · intro x hx
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
    rcases hx with rfl | rfl | rfl | rfl | rfl
    · exact real_rePart a
    · exact real_scale 2 (real_imPart a)
    · exact real_imPart a
    · exact real_imPart a
    · exact real_imPart a
  · rw [norm_eq_list]
    simp only [List.map_cons, List.map_nil]



/-! ### Degree <= 12 reduction modulo Phi_7 -/

structure Raw7 where
  p0 : Rat
  p1 : Rat
  p2 : Rat
  p3 : Rat
  p4 : Rat
  p5 : Rat
  p6 : Rat
  deriving DecidableEq

structure Raw13 where
  p0 : Rat
  p1 : Rat
  p2 : Rat
  p3 : Rat
  p4 : Rat
  p5 : Rat
  p6 : Rat
  p7 : Rat
  p8 : Rat
  p9 : Rat
  p10 : Rat
  p11 : Rat
  p12 : Rat
  deriving DecidableEq

def lift (a : QC7) : Raw7 := ⟨a.c0, a.c1, a.c2, a.c3, a.c4, a.c5, 0⟩

def ofRaw (a : Raw7) : QC7 :=
  ⟨a.p0 - a.p6, a.p1 - a.p6, a.p2 - a.p6, a.p3 - a.p6, a.p4 - a.p6, a.p5 - a.p6⟩

def polyMul7 (a b : Raw7) : Raw13 :=
  ⟨a.p0*b.p0,
   a.p0*b.p1 + a.p1*b.p0,
   a.p0*b.p2 + a.p1*b.p1 + a.p2*b.p0,
   a.p0*b.p3 + a.p1*b.p2 + a.p2*b.p1 + a.p3*b.p0,
   a.p0*b.p4 + a.p1*b.p3 + a.p2*b.p2 + a.p3*b.p1 + a.p4*b.p0,
   a.p0*b.p5 + a.p1*b.p4 + a.p2*b.p3 + a.p3*b.p2 + a.p4*b.p1 + a.p5*b.p0,
   a.p0*b.p6 + a.p1*b.p5 + a.p2*b.p4 + a.p3*b.p3 + a.p4*b.p2 + a.p5*b.p1 + a.p6*b.p0,
   a.p1*b.p6 + a.p2*b.p5 + a.p3*b.p4 + a.p4*b.p3 + a.p5*b.p2 + a.p6*b.p1,
   a.p2*b.p6 + a.p3*b.p5 + a.p4*b.p4 + a.p5*b.p3 + a.p6*b.p2,
   a.p3*b.p6 + a.p4*b.p5 + a.p5*b.p4 + a.p6*b.p3,
   a.p4*b.p6 + a.p5*b.p5 + a.p6*b.p4,
   a.p5*b.p6 + a.p6*b.p5,
   a.p6*b.p6⟩

def reduce13 (p : Raw13) : QC7 :=
  ⟨p.p0 + p.p7 - p.p6, p.p1 + p.p8 - p.p6, p.p2 + p.p9 - p.p6,
   p.p3 + p.p10 - p.p6, p.p4 + p.p11 - p.p6, p.p5 + p.p12 - p.p6⟩

theorem ofRaw_lift (a : QC7) : ofRaw (lift a) = a := by
  apply ext <;> simp only [ofRaw, lift] <;> grind

theorem reduce13_polyMul7_lift (a b : QC7) :
    reduce13 (polyMul7 (lift a) (lift b)) = mul a b := by
  apply ext <;> simp only [reduce13, polyMul7, lift, mul] <;> grind

theorem reduce13_check : reduce13 (polyMul7 (lift zeta) (lift (pow zeta 6))) = one := by
  rw [reduce13_polyMul7_lift, mul_comm]
  exact zeta_pow7

instance : Add QC7 := ⟨add⟩
instance : Neg QC7 := ⟨neg⟩
instance : Sub QC7 := ⟨sub⟩
instance : Mul QC7 := ⟨mul⟩
instance : Zero QC7 := ⟨zero⟩
instance : One QC7 := ⟨one⟩
instance : SMul Rat QC7 := ⟨scale⟩

/-! ### Vectors and matrices over `QC7` (local dimension 7) -/

abbrev Vec7 : Type := Fin 7 → QC7
abbrev Mat7 : Type := Fin 7 → Fin 7 → QC7

theorem fin7_cases {P : Fin 7 → Prop} (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3)
    (h4 : P 4) (h5 : P 5) (h6 : P 6) : ∀ i : Fin 7, P i := by
  intro i
  match i with
  | ⟨v, hv⟩ =>
    match v with
    | 0 => exact h0
    | 1 => exact h1
    | 2 => exact h2
    | 3 => exact h3
    | 4 => exact h4
    | 5 => exact h5
    | 6 => exact h6
    | _ + 7 => omega

def sum7 (f : Fin 7 → QC7) : QC7 :=
  add (add (add (add (add (add (f 0) (f 1)) (f 2)) (f 3)) (f 4)) (f 5)) (f 6)

theorem sum7_congr {f g : Fin 7 → QC7} (h : ∀ i, f i = g i) : sum7 f = sum7 g := by
  simp only [sum7, h]

theorem sum7_add (f g : Fin 7 → QC7) :
    sum7 (fun i => add (f i) (g i)) = add (sum7 f) (sum7 g) := by
  apply ext <;> simp only [sum7, add] <;> grind

theorem sum7_zero : sum7 (fun _ : Fin 7 => zero) = zero := by
  apply ext <;> simp only [sum7, add, zero] <;> grind

theorem sum7_conj (f : Fin 7 → QC7) :
    conj (sum7 f) = sum7 (fun i => conj (f i)) := by
  simp only [sum7, conj_add]

theorem sum7_scale (q : Rat) (f : Fin 7 → QC7) :
    scale q (sum7 f) = sum7 (fun i => scale q (f i)) := by
  simp only [sum7, scale_add]

theorem neg_add (a b : QC7) : neg (add a b) = add (neg a) (neg b) := by
  apply ext <;> simp only [neg, add] <;> grind

theorem sum7_neg (f : Fin 7 → QC7) :
    neg (sum7 f) = sum7 (fun i => neg (f i)) := by
  simp only [sum7, neg_add]

theorem sqSum_zero : SqSum zero := by
  refine ⟨[], by simp, by simp [listSum]⟩

theorem sqSum_sum7 {f : Fin 7 → QC7} (h : ∀ i, SqSum (f i)) : SqSum (sum7 f) := by
  simp only [sum7]
  exact sqSum_add (sqSum_add (sqSum_add (sqSum_add (sqSum_add (sqSum_add (h 0) (h 1)) (h 2)) (h 3)) (h 4)) (h 5)) (h 6)

def dot7 (u v : Vec7) : QC7 := sum7 (fun i => mul (conj (u i)) (v i))

theorem dot7_conj (u v : Vec7) : conj (dot7 u v) = dot7 v u := by
  simp only [dot7]
  rw [sum7_conj]
  apply sum7_congr
  intro i
  simp only [conj_mul, conj_conj]
  rw [mul_comm]

theorem dot7_self_real (u : Vec7) : Real (dot7 u u) := by
  unfold Real
  rw [dot7_conj]

theorem dot7_self_sqSum (u : Vec7) : SqSum (dot7 u u) := by
  have h : dot7 u u = sum7 (fun i => norm (u i)) := by
    simp only [dot7, mul_conj_comm, norm]
  rw [h]
  apply sqSum_sum7
  intro i
  exact norm_sqSum (u i)

def outer (u : Vec7) : Mat7 := fun i j => mul (u i) (conj (u j))

def conjTranspose (A : Mat7) : Mat7 := fun i j => conj (A j i)

def Herm (A : Mat7) : Prop := conjTranspose A = A

theorem outer_hermitian (u : Vec7) : Herm (outer u) := by
  unfold Herm conjTranspose outer
  funext i j
  simp only [conj_mul, conj_conj]
  rw [mul_comm]

def mmul (A B : Mat7) : Mat7 := fun i j => sum7 (fun k => mul (A i k) (B k j))

def trace (A : Mat7) : QC7 := sum7 (fun i => A i i)

def hsInner (A B : Mat7) : QC7 :=
  sum7 (fun i => sum7 (fun j => mul (conj (A i j)) (B i j)))

def qform (c : Vec7) (M : Mat7) : QC7 :=
  sum7 (fun i => sum7 (fun j => mul (mul (conj (c i)) (M i j)) (c j)))

theorem hsInner_conj (A B : Mat7) : conj (hsInner A B) = hsInner B A := by
  simp only [hsInner]
  rw [sum7_conj]
  apply sum7_congr
  intro i
  rw [sum7_conj]
  apply sum7_congr
  intro j
  simp only [conj_mul, conj_conj]
  rw [mul_comm]

theorem hsInner_self_real (A : Mat7) : Real (hsInner A A) := by
  unfold Real
  rw [hsInner_conj]

theorem hsInner_self_sqSum (A : Mat7) : SqSum (hsInner A A) := by
  have h : hsInner A A = sum7 (fun i => sum7 (fun j => norm (A i j))) := by
    simp only [hsInner, mul_conj_comm, norm]
  rw [h]
  apply sqSum_sum7
  intro i
  apply sqSum_sum7
  intro j
  exact norm_sqSum (A i j)

theorem hsInner_eq_trace_mmul (A B : Mat7) :
    hsInner A B = trace (mmul (conjTranspose A) B) := by
  apply ext <;> simp only [hsInner, trace, mmul, conjTranspose, sum7, add] <;> grind

theorem trace_conjTranspose (A : Mat7) : conj (trace A) = trace (conjTranspose A) := by
  simp only [trace, conjTranspose]
  rw [sum7_conj]

theorem trace_hermitian_real (A : Mat7) (h : Herm A) : Real (trace A) := by
  unfold Real
  rw [trace_conjTranspose, h]

theorem trace_add (A B : Mat7) : trace (fun i j => add (A i j) (B i j)) = add (trace A) (trace B) := by
  simp only [trace]
  rw [← sum7_add]

theorem trace_scale (q : Rat) (A : Mat7) :
    trace (fun i j => scale q (A i j)) = scale q (trace A) := by
  simp only [trace]
  rw [← sum7_scale]

theorem trace_outer (u : Vec7) : trace (outer u) = dot7 u u := by
  simp only [trace, outer, dot7]
  apply sum7_congr
  intro i
  rw [mul_comm]

theorem sum7_mul_right (f : Fin 7 → QC7) (x : QC7) :
    mul (sum7 f) x = sum7 (fun i => mul (f i) x) := by
  simp only [sum7, add_mul, add_assoc]

theorem mul_sum7 (x : QC7) (g : Fin 7 → QC7) :
    mul x (sum7 g) = sum7 (fun j => mul x (g j)) := by
  simp only [sum7, mul_add, add_assoc]

theorem sum7_mul_sum7 (f g : Fin 7 → QC7) :
    mul (sum7 f) (sum7 g) = sum7 (fun i => sum7 (fun j => mul (f i) (g j))) := by
  rw [sum7_mul_right]
  apply sum7_congr
  intro i
  exact mul_sum7 (f i) g

theorem hsInner_outer_outer (u v : Vec7) :
    hsInner (outer u) (outer v) = norm (dot7 u v) := by
  have hterm : ∀ i j : Fin 7, mul (conj (outer u i j)) (outer v i j)
      = mul (mul (conj (u i)) (v i)) (mul (u j) (conj (v j))) := by
    intro i j
    simp only [outer, conj_mul, conj_conj]
    rw [mul_assoc, mul_assoc]
    congr 1
    rw [← mul_assoc (u j) (v i) (conj (v j)), mul_comm (u j) (v i),
        mul_assoc (v i) (u j) (conj (v j))]
  have h1 : hsInner (outer u) (outer v)
      = sum7 (fun i => sum7 (fun j =>
          mul (mul (conj (u i)) (v i)) (mul (u j) (conj (v j))))) := by
    simp only [hsInner]
    apply sum7_congr
    intro i
    apply sum7_congr
    intro j
    exact hterm i j
  rw [h1]
  rw [← sum7_mul_sum7 (fun i => mul (conj (u i)) (v i))
        (fun j => mul (u j) (conj (v j)))]
  have h3 : sum7 (fun j => mul (u j) (conj (v j)))
      = sum7 (fun j => mul (conj (v j)) (u j)) := by
    apply sum7_congr
    intro j
    rw [mul_comm]
  rw [h3]
  unfold norm
  change mul (dot7 u v) (dot7 v u) = mul (dot7 u v) (conj (dot7 u v))
  rw [dot7_conj u v]

theorem qform_outer (c w : Vec7) : qform c (outer w) = norm (dot7 c w) := by
  have hterm : ∀ i j : Fin 7, mul (mul (conj (c i)) (outer w i j)) (c j)
      = mul (mul (conj (c i)) (w i)) (mul (conj (w j)) (c j)) := by
    intro i j
    simp only [outer]
    rw [mul_assoc (conj (c i)) (mul (w i) (conj (w j))) (c j),
        mul_assoc (w i) (conj (w j)) (c j),
        ← mul_assoc (conj (c i)) (w i) (mul (conj (w j)) (c j))]
  have h1 : qform c (outer w)
      = sum7 (fun i => sum7 (fun j =>
          mul (mul (conj (c i)) (w i)) (mul (conj (w j)) (c j)))) := by
    simp only [qform]
    apply sum7_congr
    intro i
    apply sum7_congr
    intro j
    exact hterm i j
  rw [h1]
  rw [← sum7_mul_sum7 (fun i => mul (conj (c i)) (w i))
        (fun j => mul (conj (w j)) (c j))]
  unfold norm
  change mul (dot7 c w) (dot7 w c) = mul (dot7 c w) (conj (dot7 c w))
  rw [dot7_conj c w]

theorem qform_outer_sqSum (c w : Vec7) : SqSum (qform c (outer w)) := by
  rw [qform_outer]
  exact norm_sqSum (dot7 c w)

end QC7

end Pod5

/-! ### Axiom audit -/

#print axioms Pod5.QC7
#print axioms Pod5.QC7.ext
#print axioms Pod5.QC7.zero
#print axioms Pod5.QC7.one
#print axioms Pod5.QC7.zeta
#print axioms Pod5.QC7.add
#print axioms Pod5.QC7.neg
#print axioms Pod5.QC7.sub
#print axioms Pod5.QC7.scale
#print axioms Pod5.QC7.ofRat
#print axioms Pod5.QC7.ofInt
#print axioms Pod5.QC7.mul
#print axioms Pod5.QC7.pow
#print axioms Pod5.QC7.conj
#print axioms Pod5.QC7.norm
#print axioms Pod5.QC7.phi7
#print axioms Pod5.QC7.add_comm
#print axioms Pod5.QC7.add_assoc
#print axioms Pod5.QC7.add_zero
#print axioms Pod5.QC7.zero_add
#print axioms Pod5.QC7.neg_add_cancel
#print axioms Pod5.QC7.add_neg_cancel
#print axioms Pod5.QC7.mul_comm
#print axioms Pod5.QC7.mul_assoc
#print axioms Pod5.QC7.one_mul
#print axioms Pod5.QC7.mul_one
#print axioms Pod5.QC7.mul_zero
#print axioms Pod5.QC7.zero_mul
#print axioms Pod5.QC7.mul_add
#print axioms Pod5.QC7.add_mul
#print axioms Pod5.QC7.neg_mul
#print axioms Pod5.QC7.mul_neg
#print axioms Pod5.QC7.sub_eq
#print axioms Pod5.QC7.scale_add
#print axioms Pod5.QC7.scale_neg
#print axioms Pod5.QC7.scale_sub
#print axioms Pod5.QC7.scale_scale
#print axioms Pod5.QC7.scale_one
#print axioms Pod5.QC7.scale_zero
#print axioms Pod5.QC7.ofRat_add
#print axioms Pod5.QC7.ofRat_neg
#print axioms Pod5.QC7.ofRat_mul
#print axioms Pod5.QC7.ofRat_one
#print axioms Pod5.QC7.ofRat_zero
#print axioms Pod5.QC7.scale_eq_mul_ofRat
#print axioms Pod5.QC7.scale_add_scale
#print axioms Pod5.QC7.conj_zero
#print axioms Pod5.QC7.conj_one
#print axioms Pod5.QC7.conj_add
#print axioms Pod5.QC7.conj_neg
#print axioms Pod5.QC7.conj_sub
#print axioms Pod5.QC7.conj_mul
#print axioms Pod5.QC7.conj_scale
#print axioms Pod5.QC7.conj_ofRat
#print axioms Pod5.QC7.conj_conj
#print axioms Pod5.QC7.conj_pow
#print axioms Pod5.QC7.Real
#print axioms Pod5.QC7.real_iff
#print axioms Pod5.QC7.real_zero
#print axioms Pod5.QC7.real_one
#print axioms Pod5.QC7.real_ofRat
#print axioms Pod5.QC7.real_add
#print axioms Pod5.QC7.real_neg
#print axioms Pod5.QC7.real_scale
#print axioms Pod5.QC7.real_mul
#print axioms Pod5.QC7.real_conj
#print axioms Pod5.QC7.real_conj_iff
#print axioms Pod5.QC7.real_mul_conj
#print axioms Pod5.QC7.mul_conj_comm
#print axioms Pod5.QC7.conj_mul_conj
#print axioms Pod5.QC7.sqrtNeg7
#print axioms Pod5.QC7.zeta_pow7
#print axioms Pod5.QC7.phi7_eq_zero
#print axioms Pod5.QC7.conj_zeta
#print axioms Pod5.QC7.zeta_pow8
#print axioms Pod5.QC7.sqrtNeg7_sq
#print axioms Pod5.QC7.conj_sqrtNeg7
#print axioms Pod5.QC7.zeta_mul_zeta6
#print axioms Pod5.QC7.rePart
#print axioms Pod5.QC7.imPart
#print axioms Pod5.QC7.real_rePart
#print axioms Pod5.QC7.real_imPart
#print axioms Pod5.QC7.decomp
#print axioms Pod5.QC7.norm_decomp
#print axioms Pod5.QC7.listSum
#print axioms Pod5.QC7.SqSum
#print axioms Pod5.QC7.sqSum_real
#print axioms Pod5.QC7.sqSum_of_real_sq
#print axioms Pod5.QC7.sqSum_add
#print axioms Pod5.QC7.norm_sqSum
#print axioms Pod5.QC7.Raw7
#print axioms Pod5.QC7.Raw13
#print axioms Pod5.QC7.lift
#print axioms Pod5.QC7.ofRaw
#print axioms Pod5.QC7.polyMul7
#print axioms Pod5.QC7.reduce13
#print axioms Pod5.QC7.ofRaw_lift
#print axioms Pod5.QC7.reduce13_polyMul7_lift
#print axioms Pod5.QC7.reduce13_check
#print axioms Pod5.QC7.Vec7
#print axioms Pod5.QC7.Mat7
#print axioms Pod5.QC7.fin7_cases
#print axioms Pod5.QC7.sum7
#print axioms Pod5.QC7.sum7_congr
#print axioms Pod5.QC7.sum7_add
#print axioms Pod5.QC7.sum7_zero
#print axioms Pod5.QC7.sum7_conj
#print axioms Pod5.QC7.sum7_scale
#print axioms Pod5.QC7.neg_add
#print axioms Pod5.QC7.sum7_neg
#print axioms Pod5.QC7.sqSum_zero
#print axioms Pod5.QC7.sqSum_sum7
#print axioms Pod5.QC7.dot7
#print axioms Pod5.QC7.dot7_conj
#print axioms Pod5.QC7.dot7_self_real
#print axioms Pod5.QC7.dot7_self_sqSum
#print axioms Pod5.QC7.outer
#print axioms Pod5.QC7.conjTranspose
#print axioms Pod5.QC7.Herm
#print axioms Pod5.QC7.outer_hermitian
#print axioms Pod5.QC7.mmul
#print axioms Pod5.QC7.trace
#print axioms Pod5.QC7.hsInner
#print axioms Pod5.QC7.qform
#print axioms Pod5.QC7.hsInner_conj
#print axioms Pod5.QC7.hsInner_self_real
#print axioms Pod5.QC7.hsInner_self_sqSum
#print axioms Pod5.QC7.hsInner_eq_trace_mmul
#print axioms Pod5.QC7.trace_conjTranspose
#print axioms Pod5.QC7.trace_hermitian_real
#print axioms Pod5.QC7.trace_add
#print axioms Pod5.QC7.trace_scale
#print axioms Pod5.QC7.trace_outer
#print axioms Pod5.QC7.sum7_mul_right
#print axioms Pod5.QC7.mul_sum7
#print axioms Pod5.QC7.sum7_mul_sum7
#print axioms Pod5.QC7.hsInner_outer_outer
#print axioms Pod5.QC7.qform_outer
#print axioms Pod5.QC7.qform_outer_sqSum
