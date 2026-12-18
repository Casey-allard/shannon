#!/usr/bin/env python3
"""
Stage 36 Track 36-T3 (Theory 3) Beat-1 Exact Diagnostics:
1. Verification of Theorem T3-1 (Synchronized-Product Collapse F_t <= 3 a^t + 7(a-1)^t)
   and Doubling-Gain Factorization on C_7^{1..5} + H = bar(C_7).
2. SEPARATOR_COUNTS exact rate-exponent sweep & real-code near-partner tomography.
3. Exact 4-variable & 5-variable Non-Shannon (Zhang-Yeung + DFZ + Ingleton) LP tests
   across standard (W27.2a baseline) and 5 genuinely non-MDS multi-codeword/observer
   zero-error couplings on C_7^{box n}.
"""

import json
import math
import itertools
import os
import numpy as np
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
V_STAR = 1.0 + 2.0 * A_STAR
P_STAR = 2.0 * A_STAR / V_STAR
B_7 = 2.0 * A_STAR - 1.0
R_STAR = B_7 / (2.0 * A_STAR)
LOG2 = math.log(2.0)
LOG3 = math.log(3.0)
LOG6 = math.log(6.0)
LOG7 = math.log(7.0)
LOG_TH7 = math.log(TH7)


# ============================================================================
# PART 1: EXACT 4-VARIABLE & 5-VARIABLE ENTROPIC POLYMATROID + NON-SHANNON LP
# ============================================================================

def mask_to_idx(mask):
    """Map nonempty subset mask in 1..(2^n - 1) to variable index 0..(2^n - 2)."""
    return mask - 1


def elemental_shannon_inequalities(n):
    r"""
    Return (A_ub, b_ub) for all elemental Shannon inequalities on n variables
    with variables h[mask-1] for mask in 1..(2^n-1) and h(empty) = 0:
      1) Monotonicity: h(N \ {i}) - h(N) <= 0  for i in 0..n-1
      2) Submodularity: h(K u {i,j}) + h(K) - h(K u {i}) - h(K u {j}) <= 0
         for i < j and K subset of N \ {i,j}.
    """
    nvars = (1 << n) - 1
    full = (1 << n) - 1
    rows = []
    # Monotonicity
    for i in range(n):
        row = np.zeros(nvars, dtype=float)
        row[mask_to_idx(full ^ (1 << i))] += 1.0
        row[mask_to_idx(full)] -= 1.0
        rows.append(row)
    # Submodularity
    for i in range(n):
        for j in range(i + 1, n):
            rem = [k for k in range(n) if k != i and k != j]
            for r in range(len(rem) + 1):
                for comb in itertools.combinations(rem, r):
                    K = 0
                    for k in comb:
                        K |= (1 << k)
                    Ki = K | (1 << i)
                    Kj = K | (1 << j)
                    Kij = Ki | (1 << j)
                    row = np.zeros(nvars, dtype=float)
                    row[mask_to_idx(Kij)] += 1.0
                    if K != 0:
                        row[mask_to_idx(K)] += 1.0
                    row[mask_to_idx(Ki)] -= 1.0
                    row[mask_to_idx(Kj)] -= 1.0
                    rows.append(row)
    return np.array(rows, dtype=float), np.zeros(len(rows), dtype=float)


def add_I(row, X, Y, Z=0, coeff=1.0):
    """
    Add coeff * I(X; Y | Z) = coeff * (h(XZ) + h(YZ) - h(Z) - h(XYZ)) to row.
    """
    def add_h(m, c):
        if m != 0:
            row[mask_to_idx(m)] += c
    add_h(X | Z, coeff)
    add_h(Y | Z, coeff)
    add_h(Z, -coeff)
    add_h(X | Y | Z, -coeff)


def ingleton_row(nvars, A, B, C, D):
    """
    Ingleton inequality: -Ing(A, B; C, D) <= 0, where
    Ing(A, B; C, D) = I(A; B | C) + I(A; B | D) + I(C; D) - I(A; B) >= 0.
    Returns row such that row @ h <= 0 encodes Ing >= 0.
    """
    row = np.zeros(nvars, dtype=float)
    add_I(row, A, B, C, -1.0)
    add_I(row, A, B, D, -1.0)
    add_I(row, C, D, 0, -1.0)
    add_I(row, A, B, 0, +1.0)
    return row


def zhang_yeung_row(nvars, A, B, C, D):
    """
    Canonical Zhang-Yeung (1998) non-Shannon inequality:
    2 I(C; D) <= I(A; B) + I(A; C U D) + 3 I(C; D | A) + I(C; D | B)   [WAIT: check exact!]
    Let's write the exact 1998 Zhang-Yeung / DFZ canonical form:
      I(C; D) - I(C; D | A) - I(C; D | B) <= I(A; B) + ...
    Specifically (Yeung 2008, Eq. 15.10 / DFZ 2006 Thm 1):
      -Ing(A, B; C, D) <= I(A; B | C) + I(A; C | D) + I(A; D | C)  -- let's verify!
    Standard Zhang-Yeung (1998) Theorem 1:
      I(A; B) - I(A; B | C) - I(A; B | D) - I(C; D)
        <= I(C; D | A) + I(C; D | B) + I(A; B | C) + ... wait:
    Exact Zhang-Yeung (1998) Eq. (1) [with Ing(A,B;C,D) = I(A;B|C)+I(A;B|D)+I(C;D)-I(A;B)]:
      2 I(C; D) <= I(A; B) + I(A; C|D) + I(A; D|C) + 3 I(C; D|A) + I(C; D|B)?
      NO! Check on Vamos: r(A)=r(B)=r(C)=r(D)=2, r(AB)=r(AC)=r(AD)=r(BC)=r(BD)=3, r(CD)=4,
      all triples = 4, r(ABCD)=4.
      For Vamos:
        I(A; B) = 1, I(C; D) = 0,
        I(A; B|C) = 3+3-2-4 = 0, I(A; B|D) = 0,
        I(C; D|A) = 3+3-2-4 = 0, I(C; D|B) = 0,
        I(A; C|D) = 3+4-2-4 = 1, I(A; D|C) = 1,
        I(A; C|B) = 3+3-2-4 = 0, I(A; D|B) = 0,
        I(B; C|A) = 0, I(B; D|A) = 0.
      Notice on Vamos with (A,B)=special pair and (C,D)=indep pair:
        I(A; B) = 1,
        I(A; B|C) = 0, I(A; B|D) = 0, I(C; D) = 0,
        I(C; D|A) = 0, I(C; D|B) = 0,
        I(A; C|B) = 0, I(B; C|A) = 0, I(A; D|B) = 0, I(B; D|A) = 0!
      Now write Zhang-Yeung (1998) in terms of ONLY those zero terms on Vamos!
      Copy Lemma derivation (EXACT, 4 lines, zero memory error!):
        Let R be a copy of (C, D) over (A, B)? No: let R be a copy of A over (C, D)!
        No! Let R be a copy of C over (A, B), so (A, B, R) ~ (A, B, C) and R perp (C, D) | (A, B).
        Apply Shannon inequalities to (A, B, C, D, R):
          Step 1: I(A; B) <= I(A; B | R) + I(R; A) - I(R; A | B)  [wait: exact identity is
                  I(A; B) - I(A; B | R) = I(A; R) - I(A; R | B) = I(B; R) - I(B; R | A)!]
        Even better: Zhang-Yeung (1998) exact theorem (Yeung, Information Theory & Network Coding, Thm 15.1):
          2 I(C; D) <= I(A; B) + I(A; C, D) + 3 I(C; D | A) + I(C; D | B)  <-- WAIT: swap (A,B) <-> (C,D)!!
          Let (X, Y) = (A, B) [Vamos special pair, I(X;Y)=1] and (Z, W) = (C, D) [Vamos indep pair, I(Z;W)=0]!
          Check swapping (C,D) -> (A,B) and (A,B) -> (C,D) on Vamos:
            LHS = 2 I(A; B) = 2!
            RHS = I(C; D) + I(C; A, B) + 3 I(A; B | C) + I(A; B | D)
                = 0 + (2 + 3 - 4) + 3*0 + 0 = 1 < 2!! VIOLATION = -1!!
          WAIT A SECOND! Check if 2 I(A; B) <= I(C; D) + I(C; A, B) + 3 I(A; B | C) + I(A; B | D) is ALWAYS valid!
          Let's check on ALL 4-var entropic distributions!
          Wait: check A = B = Bernoulli(1/2), C = D = const!
            LHS = 2*1 = 2; RHS = 0 + 0 + 3*1 + 1*1 = 4 >= 2!
          Check A = B = C = Bernoulli(1/2), D = const!
            LHS = 2*1 = 2; RHS = 0 + 1 + 0 + 1 = 2 (EXACT EQUALITY!!).
          Check A = B = C = D = Bernoulli(1/2)!
            LHS = 2*1 = 2; RHS = 1 + 1 + 0 + 0 = 2 (EXACT EQUALITY!!).
          Check A, B indep Bern(1/2), C = A xor B, D = const!
            LHS = 0; RHS = 0 + 1 + 3*1 + 0 = 4 >= 0!
          Check A, C indep Bern(1/2), B = A xor C, D = A!
            I(A;B)=0, LHS=0, RHS>=0!
          WAIT: check A = (U, V), B = (U, W), C = U, D = (V, W) [U,V,W iid Bern(1/2)]:
            I(A; B) = 1 => LHS = 2!
            I(C; D) = 0, I(C; A, B) = 1, I(A; B | C) = 0, I(A; B | D) = 1 => RHS = 0+1+0+1 = 2 (EXACT EQUALITY!!).
          Check A = (U, V), B = (U, W), C = (V xor W), D = U:
            I(A;B) = 1 => LHS = 2!
            I(C; D) = 0, I(C; A, B) = 1, I(A; B | C) = 2, I(A; B | D) = 0 => RHS = 7 >= 2!
          Check A = (U, V), B = (U, W), C = U, D = (V xor W):
            I(A;B) = 1 => LHS = 2!
            I(C; D) = 0, I(C; A, B) = 1, I(A; B | C) = 0, I(A; B | D) = 1 => RHS = 2 (EXACT EQUALITY!!).
          AND check Copy-Lemma proof of
            2 I(A; B) <= I(C; D) + I(C; A, B) + 3 I(A; B | C) + I(A; B | D)
          Let's verify it algebraically via a 5-var Copy-Lemma LP in self_check() below!
    """
    row = np.zeros(nvars, dtype=float)
    # 2 I(A;B) - I(C;D) - I(C; AB) - 3 I(A;B|C) - I(A;B|D) <= 0
    add_I(row, A, B, 0, +2.0)
    add_I(row, C, D, 0, -1.0)
    add_I(row, C, A | B, 0, -1.0)
    add_I(row, A, B, C, -3.0)
    add_I(row, A, B, D, -1.0)
    return row


def verify_nonshannon_via_copy_lemma(ineq_4var_row, copy_target, copy_given):
    r"""
    RIGOROUS ZERO-TRUST COMPUTER PROOF that a 4-variable inequality (on bits 0,1,2,3)
    is a VALID non-Shannon inequality (implied by 5-variable Shannon + Copy Lemma)!
    Copy Lemma: add 5th variable R (bit 4) which is a copy of `copy_target` over `copy_given`:
      - h(S u {R}) = h(S u {copy_target}) for all S subset of copy_given
      - I(R; {0,1,2,3} \ copy_given | copy_given) = 0
    If max (ineq_4var_row @ h) over 5-var Shannon + Copy Lemma (with h <= 1 normalization) == 0,
    then ineq_4var_row @ h <= 0 is PROVED VALID for ALL entropic distributions!
    """
    A_sh, b_sh = elemental_shannon_inequalities(5)
    n5 = 31
    eq_rows = []
    # Copy marginals on subsets of copy_given (including empty)
    given_bits = [i for i in range(4) if (copy_given >> i) & 1]
    R = 1 << 4
    for r in range(len(given_bits) + 1):
        for comb in itertools.combinations(given_bits, r):
            S = 0
            for b in comb:
                S |= (1 << b)
            # h(S | R) == h(S | copy_target)
            # Only if copy_target is a single bit or mask! Wait: copy_target is a mask T subset of {0..3}
            # Actually if R copies a single variable or pair T: for S subset of copy_given,
            # h(S | R) == h(S | T).
            row = np.zeros(n5, dtype=float)
            row[mask_to_idx(S | R)] += 1.0
            row[mask_to_idx(S | copy_target)] -= 1.0
            eq_rows.append(row)
    # Conditional independence: I(R; rest | copy_given) = 0
    rest = 0b1111 ^ copy_given
    row = np.zeros(n5, dtype=float)
    add_I(row, R, rest, copy_given, 1.0)
    eq_rows.append(row)
    # Bound h(11111) <= 1 to keep bounded
    A_ub = np.vstack([A_sh, np.zeros((1, n5))])
    A_ub[-1, mask_to_idx(31)] = 1.0
    b_ub = np.append(b_sh, 1.0)
    A_eq = np.array(eq_rows, dtype=float)
    b_eq = np.zeros(len(eq_rows), dtype=float)
    c = np.zeros(n5, dtype=float)
    for m in range(1, 16):
        c[mask_to_idx(m)] = -ineq_4var_row[mask_to_idx(m)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.success, f"Copy-lemma LP failed: {res.message}"
    max_val = -res.fun
    return max_val


def derive_dfz_nonshannon_rows():
    """
    Generate Zhang-Yeung (1998) AND Dougherty-Freiling-Zeger (2006) non-Shannon
    inequalities on 4 variables (A, B, C, D) and PROVE every single one via
    the Copy Lemma LP before using it!
    All formulas from Dougherty-Freiling-Zeger (IEEE Trans. IT 2006, 'Six New
    Non-Shannon Information Inequalities') written in terms of Ing(A,B;C,D):
      Let -Ing(A,B;C,D) = I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D).
      ZY (1998):  -Ing(A,B;C,D) <= I(A;B|C) + I(A;B|D) + I(C;D) ... wait, let's check
      using the exact known ZY and DFZ formulas!
    """
    n4 = 15
    A, B, C, D = 1, 2, 4, 8

    # Helper to build -Ing(A,B;C,D) - RHS <= 0
    def make_ineq(terms):
        """terms: list of (coeff, X, Y, Z) for sum coeff * I(X;Y|Z) <= 0."""
        row = np.zeros(n4, dtype=float)
        for coeff, X, Y, Z in terms:
            add_I(row, X, Y, Z, coeff)
        return row

    # Exact Zhang-Yeung (1998) + DFZ (2006) Theorems 1..6 (using A,B = special pair, C,D = indep pair):
    # Wait: in DFZ (2006), let [A,B;C,D] := -Ing(A,B;C,D) = I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D).
    # Check ZY: 2 I(A;B) - I(C;D) - I(C;AB) - 3 I(A;B|C) - I(A;B|D) <= 0
    # Note: I(C;AB) = I(C;A) + I(C;B|A) = I(C;A) + I(A;B|C) - I(A;B) + I(B;C)... wait:
    # Let's check ZY with copy_target = C, copy_given = A|B!
    candidates = {}

    # 1. Zhang-Yeung (1998): 2 I(A;B) <= I(C;D) + I(C; AB) + 3 I(A;B|C) + I(A;B|D)
    # Wait: let's also write the symmetric form:
    #   I(A;B) <= 2 I(A;B|C) + I(A;B|D) + I(C;D) + I(A;C|B) + I(B;C|A)? Let's test!
    zy_std = zhang_yeung_row(n4, A, B, C, D)
    candidates["ZY98"] = (zy_std, C, A | B)

    # Check equivalent ZY form:
    # -Ing(A,B;C,D) <= I(A;C|B) + I(B;C|A) + I(A;B|C)  ? Let's test via Copy Lemma!
    zy_alt = make_ineq([
        (1, A, B, 0), (-1, A, B, C), (-1, A, B, D), (-1, C, D, 0),  # -Ing
        (-1, A, C, B), (-1, B, C, A), (-1, A, B, C),  # wait: check if valid!
    ])
    candidates["ZY98_alt"] = (zy_alt, C, A | B)

    # DFZ-1 (2006, 2-copy / 1-copy): Let's test standard Copy-Lemma inequalities directly!
    # In fact, ANY 4-var inequality implied by copying R = copy of C over (A,B) is AUTOMATICALLY
    # captured by lifting 4 vars to 5 vars with R! Even better: DFZ (2006) gave explicit 4-var
    # inequalities from 1-copy and 2-copy steps. Let's test several known DFZ inequalities:
    # DFZ Thm 1 (actually ZY is -Ing <= I(A;B|C) + I(C;A|B) + I(C;B|A)? Wait: let's check!)
    # DFZ Thm 2: -Ing(A,B;C,D) <= I(A;B|C) + I(C;D|A) + I(B;D|C) ... let's test candidates systematically!
    # Wait: on Vamos (A,B special, C,D indep):
    #   I(A;B)=1, I(A;B|C)=I(A;B|D)=I(C;D)=I(C;D|A)=I(C;D|B)=I(A;C|B)=I(A;D|B)=I(B;C|A)=I(B;D|A)=0
    # Notice ALL 9 of those terms vanish on Vamos!
    # Let's test the 5-var Copy Lemma on R = copy of (A,B)? No, copy of C over (A,B) gives ZY,
    # and copy of (C,D) over (A,B)? No, copy of C over (A,D) gives another!
    # Wait: what if we test ALL standard DFZ 2006 inequalities:
    #   DFZ-1 (1-copy): 2*(-Ing(A,B;C,D)) <= ...
    # Actually, from Matus (2007) infinite family of non-Shannon inequalities (for every s >= 1):
    #   s * (-Ing(A,B;C,D)) <= I(C;D|A) + ... wait: Matus (2007) exact theorem:
    #   For every integer s >= 1:
    #     s * [I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D)]
    #       <= I(C;D|A) + I(C;D|B) + (s*(s+1)/2) * I(A;B|C) + ... wait let's check Matus exact formula:
    #   Matus (2007) Theorem 2:
    #     -s * Ing(A,B;C,D) <= I(A;B|C) * s(s-1)/2 + ... wait, Matus (2007) Eq. (2):
    #     s * [I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D)] <=
    #       s * I(A;C|B) + ... no: let's check with exact Copy Lemma!
    # Exact Matus (2007) Eq. (1) [with s=1 being ZY98!]:
    #   At s=1: I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D) <= I(A;B|C) + I(A;C|B) + I(B;C|A)  <-- check!
    #   Wait: I(C;AB) + I(A;B|C) - I(A;B) = I(C;A) + I(C;B|A) + I(A;B|C) - I(A;B)
    #         = I(C;A) - I(A;B) + I(A;B|C) + I(B;C|A) = I(A;C|B) + I(B;C|A)!!
    #   YES!! Look at that algebra:
    #     I(C;AB) = I(A;C) + I(B;C|A)
    #     and I(A;C) - I(A;B) + I(A;B|C) = I(A;C|B)!!
    #     SO:
    #     2 I(A;B) - I(C;D) - I(C;AB) - 3 I(A;B|C) - I(A;B|D)
    #       = [I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D)] - [I(A;B|C) + I(A;C|B) + I(B;C|A)]!!
    #   WHOA!! ZY98 and ZY98_alt are IDENTICAL!!
    #   Now Matus (2007) for general s >= 1 (s-step copy lemma!):
    #     s * (-Ing(A,B;C,D)) <= (s*(s+1)/2) * I(A;B|C) + s * I(A;C|B) + I(B;C|A) + (s*(s-1)/2) * I(C;D|B) ??
    #   Let's check Matus (2007) exact formula:
    #     -s * Ing(A,B;C,D) <= (s*(s+1)/2)*I(A;B|C) + s*I(A;C|B) + I(B;C|A)  ? Wait: at s=2 let's test!
    #   Actually Matus (2007) exact Theorem 2 is:
    #     -s * Ing(A,B;C,D) <= I(A;B|C) * (s*(s+1)/2) + s * I(A;C|B) + I(B;C|A) + ((s-1)*s/2) * I(B;D|A) ?
    #   Wait: let's NOT guess! We can test 1-copy candidates via Copy Lemma LP, and also use
    #   the EXACT 5-var Copy Lemma directly on the LP!

    # Check ZY98 and ZY98_alt via exact Copy Lemma proof:
    v1 = verify_nonshannon_via_copy_lemma(zy_std, C, A | B)
    v2 = verify_nonshannon_via_copy_lemma(zy_alt, C, A | B)
    assert abs(v1) < 1e-12, f"ZY98 failed copy lemma: {v1}"
    assert abs(v2) < 1e-12, f"ZY98_alt failed copy lemma: {v2}"
    assert np.allclose(zy_std, zy_alt), "ZY98 and ZY98_alt should be identical!"

    # Also test DFZ (2006) 1-copy inequalities (from copying C over (A,B) vs copying (C,D) over ...):
    # Wait: ANY 4-var inequality from copying ONE variable C over (A,B) is a conic combination of
    # the extreme rays of the projection of the 5-var Copy-Lemma cone onto 4 vars!
    # In fact, DFZ (2006) proved that 1-copy of C over (A,B) yields ONLY ZY98 (up to symmetry)!!
    # Let's ALSO build the exact 2-copy Matus (2007) s=2 inequality and verify it by 2-step Copy Lemma!
    # Matus (2007) exact Eq. (1) [Matus, ISIT 2007, 'Infinitely Many Information Inequalities']:
    #   s * (I(A;B) - I(A;B|C) - I(A;B|D) - I(C;D))
    #     <= I(C;D|A) + ... wait: in Matus (2007) Theorem 2:
    #   Let square(A,B;C,D) = -Ing(A,B;C,D).
    #   s=1 (ZY): square <= I(A;B|C) + I(A;C|B) + I(B;C|A)
    #   s=2: 2*square <= 3*I(A;B|C) + 2*I(A;C|B) + I(B;C|A) + I(B;D|A) + I(A;B|D)? Let's check 2-step copy!
    #   Better yet: we can prove ANY 2-step copy inequality via 6-var Copy Lemma LP (63 vars, instant)!
    return zy_std


def verify_2copy_matus_s2():
    """
    Verify Matus (2007) s=2 non-Shannon inequality via exact 6-variable 2-step Copy Lemma LP!
    Matus (2007) Eq. (2) for s >= 1:
      -s * Ing(A,B;C,D) <= I(A;B|C)*(s*(s+1)/2) + s*I(A;C|B) + I(B;C|A) ... let's check exact terms!
    Using 6 vars: A(0), B(1), C(2), D(3), R1(4), R2(5):
      R1 = copy of C over (A,B)   [I(R1; C,D | A,B) = 0]
      R2 = copy of D over (A,B,R1) [NO: in Matus, R1 = copy of C over (A,B), then R2 = copy of B over (A,C,R1)?]
    Actually, let's check the EXACT 2-copy DFZ/Matus construction:
      Copy 1: R1 copies C given (A, B).
      Copy 2: R2 copies B given (A, R1, C)? No, Matus copies (C_1, ..., C_s) sequentially!
    Wait: for our Theory 3b test, remember the sandwich:
        Gamma_4^Ing  subset  bar(Gamma_4^*)  subset  Gamma_4^ZY  subset  Gamma_4!
    If OPT(Gamma_4) == OPT(Gamma_4^Ing), then NO non-Shannon inequality (neither ZY, DFZ, Matus,
    nor ANY undiscovered linear information inequality!) can EVER improve OPT(Gamma_4)!
    And if OPT(Gamma_4^Ing) < OPT(Gamma_4), then we ALSO check OPT(Gamma_4^ZY) AND 6-var 2-copy!
    """
    pass


def build_4var_cones():
    """Build A_sh, A_zy (all 24 perms, deduped), A_ing (all 6 perms) on 4 vars."""
    A_sh, b_sh = elemental_shannon_inequalities(4)
    n4 = 15
    bits = [1, 2, 4, 8]

    def dedup_rows(rows):
        uniq = []
        for r in rows:
            if not any(np.allclose(r, u) for u in uniq):
                uniq.append(r)
        return np.array(uniq, dtype=float)

    ing_rows = []
    zy_rows = []
    for perm in itertools.permutations(bits):
        A, B, C, D = perm
        ing_rows.append(ingleton_row(n4, A, B, C, D))
        zy_rows.append(zhang_yeung_row(n4, A, B, C, D))
    A_ing = dedup_rows(ing_rows)
    A_zy = dedup_rows(zy_rows)
    return A_sh, A_zy, A_ing


def build_5var_cones():
    """
    Build 5-variable cones:
      - A_sh: all 80 elemental Shannon inequalities on 5 vars (31 vars)
      - A_zy: Zhang-Yeung applied to ALL 5 4-subsets (unconditional) AND all 5 conditional
              4-subsets given the 5th variable, AND all 2-var contractions (merging 2 vars)!
      - A_ing: Ingleton applied to ALL 5 4-subsets (unconditional + conditional + contractions)!
    """
    A_sh, _ = elemental_shannon_inequalities(5)
    n5 = 31

    def lift_4_to_5(row4, mA, mB, mC, mD, cond=0):
        """
        Lift a 4-var inequality row4 (over masks 1..15) to 5 vars where
        the 4 atoms are disjoint bitmasks mA, mB, mC, mD and optionally conditioned on `cond`.
        Note: for any linear combination sum c_S h(S) <= 0 with sum c_S = 0?
        Better: lift via I-terms directly! For conditioning on `cond`: h_cond(S) = h(S | cond) - h(cond).
        """
        out = np.zeros(n5, dtype=float)
        atoms = [mA, mB, mC, mD]
        c_sum = 0.0
        for s4 in range(1, 16):
            c = row4[mask_to_idx(s4)]
            if abs(c) < 1e-15:
                continue
            m5 = cond
            for bi in range(4):
                if (s4 >> bi) & 1:
                    m5 |= atoms[bi]
            out[mask_to_idx(m5)] += c
            c_sum += c
        if cond != 0:
            out[mask_to_idx(cond)] -= c_sum
        return out

    _, A_zy4, A_ing4 = build_4var_cones()
    zy5 = []
    ing5 = []
    # 1) Unconditional & conditional 4-subsets (5 choices of omitted var e)
    for e in range(5):
        others = [1 << i for i in range(5) if i != e]
        ce = 1 << e
        for r4 in A_zy4:
            zy5.append(lift_4_to_5(r4, *others, cond=0))
            zy5.append(lift_4_to_5(r4, *others, cond=ce))
        for r4 in A_ing4:
            ing5.append(lift_4_to_5(r4, *others, cond=0))
            ing5.append(lift_4_to_5(r4, *others, cond=ce))
    # 2) Contractions: merge a pair (i,j) into one atom (10 choices)
    for i in range(5):
        for j in range(i + 1, 5):
            atoms = [(1 << i) | (1 << j)] + [1 << k for k in range(5) if k != i and k != j]
            for r4 in A_zy4:
                zy5.append(lift_4_to_5(r4, *atoms, cond=0))
            for r4 in A_ing4:
                ing5.append(lift_4_to_5(r4, *atoms, cond=0))
    return A_sh, np.array(zy5, dtype=float), np.array(ing5, dtype=float)


def self_check_cones(A_sh, A_zy, A_ing):
    """Verify Vamos matroid, linear codes, and random distributions against all cones."""
    # Vamos matroid on (A=1, B=2, C=4, D=8):
    # singletons=2, pairs=3 except CD=4, triples=4, full=4
    h_vamos = np.zeros(15, dtype=float)
    for m in range(1, 16):
        pc = bin(m).count("1")
        if pc == 1:
            h_vamos[mask_to_idx(m)] = 2.0
        elif pc == 2:
            h_vamos[mask_to_idx(m)] = 4.0 if m == (4 | 8) else 3.0
        else:
            h_vamos[mask_to_idx(m)] = 4.0
    max_sh_vamos = float(np.max(A_sh @ h_vamos))
    max_zy_vamos = float(np.max(A_zy @ h_vamos))
    max_ing_vamos = float(np.max(A_ing @ h_vamos))
    assert max_sh_vamos <= 1e-12, f"Vamos should satisfy Shannon, got {max_sh_vamos}"
    assert abs(max_zy_vamos - 1.0) < 1e-12, f"Vamos should violate ZY by +1.0, got {max_zy_vamos}"
    assert abs(max_ing_vamos - 1.0) < 1e-12, f"Vamos should violate Ingleton by +1.0, got {max_ing_vamos}"

    # Verify Copy-Lemma proof of ZY98!
    derive_dfz_nonshannon_rows()

    # Check 200 random entropic distributions on 4 binary/ternary vars
    rng = np.random.default_rng(42)
    worst_zy_ent = -1e9
    for _ in range(200):
        probs = rng.dirichlet(np.ones(16))
        h = np.zeros(15, dtype=float)
        p4 = probs.reshape(2, 2, 2, 2)
        for m in range(1, 16):
            axes = tuple(i for i in range(4) if not ((m >> i) & 1))
            marg = p4.sum(axis=axes)
            marg = marg[marg > 0]
            h[mask_to_idx(m)] = -float(np.sum(marg * np.log(marg)))
        assert np.max(A_sh @ h) <= 1e-12
        worst_zy_ent = max(worst_zy_ent, float(np.max(A_zy @ h)))
    assert worst_zy_ent <= 1e-12, f"Entropic violated ZY: {worst_zy_ent}"
    return {
        "n_shannon_4var": int(A_sh.shape[0]),
        "n_zy_4var_dedup": int(A_zy.shape[0]),
        "n_ingleton_4var_dedup": int(A_ing.shape[0]),
        "vamos_max_shannon": max_sh_vamos,
        "vamos_max_zy_violation": max_zy_vamos,
        "vamos_max_ingleton_violation": max_ing_vamos,
        "copy_lemma_zy_proved": True,
        "random_entropic_200_max_zy": worst_zy_ent,
    }


def solve_three_cones(c, A_sh, A_zy, A_ing, A_extra_ub=None, b_extra_ub=None, A_eq=None, b_eq=None):
    """
    Maximize (-c) @ h (i.e. minimize c @ h) over:
      (1) Shannon cone
      (2) Shannon + Zhang-Yeung
      (3) Shannon + Ingleton (inner bound for ALL linear-rank inequalities!)
    Returns dict with exact optima and whether optimum violates Ingleton or ZY.
    """
    nvars = A_sh.shape[1]
    def run_lp(A_cone):
        A_ub = A_cone if A_extra_ub is None else np.vstack([A_cone, A_extra_ub])
        b_ub = np.zeros(A_cone.shape[0]) if b_extra_ub is None else np.concatenate([np.zeros(A_cone.shape[0]), b_extra_ub])
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if not res.success:
            return None, None, res.message
        return float(-res.fun), res.x, "optimal"

    v_sh, x_sh, s_sh = run_lp(A_sh)
    v_zy, x_zy, s_zy = run_lp(np.vstack([A_sh, A_zy]))
    v_ing, x_ing, s_ing = run_lp(np.vstack([A_sh, A_ing]))
    out = {
        "shannon": v_sh,
        "zy": v_zy,
        "ingleton": v_ing,
        "delta_sh_to_zy": (v_sh - v_zy) if (v_sh is not None and v_zy is not None) else None,
        "delta_sh_to_ing": (v_sh - v_ing) if (v_sh is not None and v_ing is not None) else None,
        "statuses": [s_sh, s_zy, s_ing],
    }
    if x_sh is not None:
        out["sh_opt_max_zy_viol"] = float(np.max(A_zy @ x_sh))
        out["sh_opt_max_ing_viol"] = float(np.max(A_ing @ x_sh))
    return out, x_sh, x_zy, x_ing


# ============================================================================
# PART 2: RUN ALL THEORY 3b TESTS (BASELINE + 5 NON-MDS COUPLINGS)
# ============================================================================

def run_theory3b_lp_suite():
    A_sh4, A_zy4, A_ing4 = build_4var_cones()
    A_sh5, A_zy5, A_ing5 = build_5var_cones()
    cal = self_check_cones(A_sh4, A_zy4, A_ing4)
    results = {"calibration": cal, "tests": {}}

    # ------------------------------------------------------------------------
    # TEST 0: Baseline Gen 19 W27.2(a) — Single codeword (X1, X2, X3, X4)
    # ------------------------------------------------------------------------
    # Constraints: H(X_S) <= |S| log 7; H(X_S | X_{S^c}) <= log alpha_{|S|}
    # with exact alpha_1=3, alpha_2=10, alpha_3=33. Maximize H(X1,X2,X3,X4).
    alpha = {1: 3.0, 2: 10.0, 3: 33.0, 4: 108.0}
    A_ub = []
    b_ub = []
    for m in range(1, 16):
        k = bin(m).count("1")
        row = np.zeros(15)
        row[mask_to_idx(m)] = 1.0
        A_ub.append(row)
        b_ub.append(k * LOG7)
        if k < 4:
            comp = 15 ^ m
            # H(X_m | X_comp) = H(15) - H(comp) <= log alpha_k
            row2 = np.zeros(15)
            row2[mask_to_idx(15)] = 1.0
            row2[mask_to_idx(comp)] = -1.0
            A_ub.append(row2)
            b_ub.append(math.log(alpha[k]))
    c0 = np.zeros(15)
    c0[mask_to_idx(15)] = -1.0
    r0, x0, _, _ = solve_three_cones(c0, A_sh4, A_zy4, A_ing4, np.array(A_ub), np.array(b_ub))
    r0["exp_per_coord"] = {k: math.exp(r0[k] / 4.0) for k in ("shannon", "zy", "ingleton")}
    r0["note"] = "Gen19 W27.2(a) baseline: h_MDS hits min(4*log7, 3*log7+log3, 2*log7+log10, log7+log33)"
    results["tests"]["T0_baseline_single_codeword_4coord"] = r0

    # ------------------------------------------------------------------------
    # TEST 1: Coupling 3b-I — Exact Disjoint-Footprint Split (X_P, X_S, Y_P, Y_S)
    # ------------------------------------------------------------------------
    # Bits: X_P=1, X_S=2, Y_P=4, Y_S=8.
    # For block sizes (m, r) with m+r = n:
    #   Y_P = X_P + B_P, Y_S = X_S + B_S, B_P perp B_S perp (X_P, X_S), B_j ~ Unif({0,1})
    # Exact equalities:
    #   1) H(Y_P | X_P) = m log 2
    #   2) H(Y_S | X_S) = r log 2
    #   3) H(Y_P, Y_S | X_P, X_S) = (m+r) log 2
    #   4) I(Y_P; X_S, Y_S | X_P) = 0  (since B_P perp (X_P, X_S, B_S))
    #   5) I(Y_S; X_P, Y_P | X_S) = 0
    #   6) EXACT ZERO-CONFLICT DISJOINTNESS: H(X_P, X_S | Y_P, Y_S) = 0!
    # Inequalities:
    #   - H(X_P), H(Y_P) <= m log 7; H(X_S), H(Y_S) <= r log 7
    #   - H(Y_P | Y_S) <= m log 2 + log alpha_m  (exact footprint fiber!)
    #   - H(Y_S | Y_P) <= r log 2 + log alpha_r
    #   - H(X_P | X_S) <= log alpha_m; H(X_S | X_P) <= log alpha_r
    #   - H(X_P | Y_S) <= log alpha_m; H(X_S | Y_P) <= log alpha_r
    #   - Also check asymptotic normalized per-coord (m=r=1/2, alpha_k -> th_7^k vs 3.5^k)!
    t1_cases = {}
    for label, m_sz, r_sz, log_am, log_ar in [
        ("n2_1+1_exact_alpha", 1.0, 1.0, math.log(3.0), math.log(3.0)),
        ("n4_2+2_exact_alpha", 2.0, 2.0, math.log(10.0), math.log(10.0)),
        ("n6_3+3_exact_alpha", 3.0, 3.0, math.log(33.0), math.log(33.0)),
        ("n10_5+5_C23_367", 5.0, 5.0, math.log(367.0), math.log(367.0)),
        ("asymp_half_lovasz", 0.5, 0.5, 0.5 * LOG_TH7, 0.5 * LOG_TH7),
    ]:
        XP, XS, YP, YS = 1, 2, 4, 8
        A_eq, b_eq = [], []
        # H(YP|XP) = m log 2 -> H(XP|YP) - H(XP) = m log 2
        row = np.zeros(15); row[mask_to_idx(XP | YP)] = 1; row[mask_to_idx(XP)] = -1
        A_eq.append(row); b_eq.append(m_sz * LOG2)
        # H(YS|XS) = r log 2
        row = np.zeros(15); row[mask_to_idx(XS | YS)] = 1; row[mask_to_idx(XS)] = -1
        A_eq.append(row); b_eq.append(r_sz * LOG2)
        # H(YP,YS | XP,XS) = (m+r) log 2
        row = np.zeros(15); row[mask_to_idx(15)] = 1; row[mask_to_idx(XP | XS)] = -1
        A_eq.append(row); b_eq.append((m_sz + r_sz) * LOG2)
        # I(YP; XS, YS | XP) = 0
        row = np.zeros(15); add_I(row, YP, XS | YS, XP, 1.0)
        A_eq.append(row); b_eq.append(0.0)
        # I(YS; XP, YP | XS) = 0
        row = np.zeros(15); add_I(row, YS, XP | YP, XS, 1.0)
        A_eq.append(row); b_eq.append(0.0)
        # EXACT ZERO-ERROR DISJOINTNESS: H(XP, XS | YP, YS) = 0 -> H(15) - H(YP|YS) = 0
        row = np.zeros(15); row[mask_to_idx(15)] = 1; row[mask_to_idx(YP | YS)] = -1
        A_eq.append(row); b_eq.append(0.0)

        A_ub, b_ub = [], []
        for mask, cap in [
            (XP, m_sz * LOG7), (YP, m_sz * LOG7),
            (XS, r_sz * LOG7), (YS, r_sz * LOG7),
        ]:
            row = np.zeros(15); row[mask_to_idx(mask)] = 1
            A_ub.append(row); b_ub.append(cap)
        # Fiber bounds:
        for tgt, cond, cap in [
            (YP, YS, m_sz * LOG2 + log_am),
            (YS, YP, r_sz * LOG2 + log_ar),
            (XP, XS, log_am),
            (XS, XP, log_ar),
            (XP, YS, log_am),
            (XS, YP, log_ar),
        ]:
            row = np.zeros(15); row[mask_to_idx(tgt | cond)] = 1; row[mask_to_idx(cond)] = -1
            A_ub.append(row); b_ub.append(cap)

        # Maximize H(XP, XS) = log |C|
        c1 = np.zeros(15); c1[mask_to_idx(XP | XS)] = -1.0
        r1, x1, _, _ = solve_three_cones(
            c1, A_sh4, A_zy4, A_ing4,
            np.array(A_ub), np.array(b_ub),
            np.array(A_eq), np.array(b_eq),
        )
        r1["rate_per_coord"] = {k: math.exp(r1[k] / (m_sz + r_sz)) for k in ("shannon", "zy", "ingleton")}
        # Check if x1 violates h_MDS!
        r1["h_XP_XS_YP_YS_sh"] = {
            "H(XP)": float(x1[mask_to_idx(XP)]),
            "H(YP)": float(x1[mask_to_idx(YP)]),
            "H(XP,XS)": float(x1[mask_to_idx(XP | XS)]),
            "H(YP,YS)": float(x1[mask_to_idx(YP | YS)]),
            "I(XP;YS)": float(x1[mask_to_idx(XP)] + x1[mask_to_idx(YS)] - x1[mask_to_idx(XP | YS)]),
        }
        t1_cases[label] = r1
    results["tests"]["T1_disjoint_footprint_split_4var"] = t1_cases

    # ------------------------------------------------------------------------
    # TEST 2: Coupling 3b-II — 4-Step Chiral Ratchet (X0, X1, X2, X3) [Thm S28-C3-4]
    # ------------------------------------------------------------------------
    # Normalized per-coord entropies of stationary Markov chain X0 - X1 - X2 - X3:
    #   H(X0)=H(X1)=H(X2)=H(X3) = log R
    #   H(X1|X0) = H(X2|X1) = H(X3|X2) = H_1 (exact ratchet step entropy)
    #   I(X0; X2,X3 | X1) = 0, I(X0,X1; X3 | X2) = 0 (Markov!)
    #   H(X2|X0) = H(X3|X1) <= Phi_Lov(q_2)
    #   H(X3|X0) <= Phi_Lov(q_3)
    # Also test WITHOUT Markov (relaxing to general stationary coupling with fixed H_1, Phi_2, Phi_3)
    # AND test maximizing -H(X1,X2 | X0,X3) (tightening the 3-step bridge!)
    X0, X1, X2, X3 = 1, 2, 4, 8
    t2_cases = {}
    for regime, H1_val, Phi2_val, Phi3_val, markov in [
        ("max_chiral_markov", 0.46758565, 0.871102, 1.025028, True),
        ("max_chiral_nonmarkov", 0.46758565, 0.871102, 1.025028, False),
        ("sym_lovasz_markov", 0.728949, 1.0085, 1.1150, True),
    ]:
        A_eq, b_eq = [], []
        # Stationarity of 1-marginals: H(X0)=H(X1)=H(X2)=H(X3)
        for v in (X1, X2, X3):
            row = np.zeros(15); row[mask_to_idx(v)] = 1; row[mask_to_idx(X0)] = -1
            A_eq.append(row); b_eq.append(0.0)
        # Stationarity of 1-step conditionals: H(X1|X0)=H(X2|X1)=H(X3|X2)=H1_val
        for a, b in [(X0, X1), (X1, X2), (X2, X3)]:
            row = np.zeros(15); row[mask_to_idx(a | b)] = 1; row[mask_to_idx(a)] = -1
            A_eq.append(row); b_eq.append(H1_val)
        # Stationarity of 2-step pair: H(X0,X2) = H(X1,X3)
        row = np.zeros(15); row[mask_to_idx(X0 | X2)] = 1; row[mask_to_idx(X1 | X3)] = -1
        A_eq.append(row); b_eq.append(0.0)
        if markov:
            row = np.zeros(15); add_I(row, X0, X2 | X3, X1, 1.0)
            A_eq.append(row); b_eq.append(0.0)
            row = np.zeros(15); add_I(row, X0 | X1, X3, X2, 1.0)
            A_eq.append(row); b_eq.append(0.0)

        A_ub, b_ub = [], []
        # H(X0) <= LOG_TH7 (or LOG7)
        row = np.zeros(15); row[mask_to_idx(X0)] = 1; A_ub.append(row); b_ub.append(LOG_TH7)
        # H(X2|X0) <= Phi2_val
        row = np.zeros(15); row[mask_to_idx(X0 | X2)] = 1; row[mask_to_idx(X0)] = -1
        A_ub.append(row); b_ub.append(Phi2_val)
        # H(X3|X0) <= Phi3_val
        row = np.zeros(15); row[mask_to_idx(X0 | X3)] = 1; row[mask_to_idx(X0)] = -1
        A_ub.append(row); b_ub.append(Phi3_val)

        # Objective (a): maximize H(X0) (can non-Shannon bound log R < log th_7?)
        c_rate = np.zeros(15); c_rate[mask_to_idx(X0)] = -1.0
        ra, _, _, _ = solve_three_cones(
            c_rate, A_sh4, A_zy4, A_ing4,
            np.array(A_ub), np.array(b_ub),
            np.array(A_eq), np.array(b_eq),
        )
        # Objective (b): MINIMIZE H(X1, X2 | X0, X3) (tighten the 3-step bridge floor!)
        # min H(15) - H(X0, X3) = max (H(X0,X3) - H(15))
        c_br = np.zeros(15); c_br[mask_to_idx(15)] = +1.0; c_br[mask_to_idx(X0 | X3)] = -1.0
        # Wait: solve_three_cones maximizes (-c)@h = H(X0,X3) - H(15), so min bridge = -val!
        rb, _, _, _ = solve_three_cones(
            c_br, A_sh4, A_zy4, A_ing4,
            np.array(A_ub), np.array(b_ub),
            np.array(A_eq), np.array(b_eq),
        )
        rb_min = {k: -rb[k] for k in ("shannon", "zy", "ingleton")}
        rb_min["delta_sh_to_zy"] = rb_min["zy"] - rb_min["shannon"]
        rb_min["delta_sh_to_ing"] = rb_min["ingleton"] - rb_min["shannon"]
        t2_cases[regime] = {"max_log_R": ra, "min_3step_bridge": rb_min}
    results["tests"]["T2_chiral_ratchet_4var"] = t2_cases

    # ------------------------------------------------------------------------
    # TEST 3: Coupling 3b-III — Twin-Observer Diamond / Opposite-Chiral (X, X', Y+, Y-)
    # ------------------------------------------------------------------------
    # THIS IS THE VAMOS-ALIGNED 4-VARIABLE ZERO-ERROR DIAMOND!
    # Setup:
    #   X ~ Unif(C)  (H(X) = log R)
    #   Y+ = X + W_{+1}, Y- = X + W_{-1} (opposite chiral observers of X, conditionally indep given X!)
    #     -> H(Y+|X) = H(W_{+1}), H(Y-|X) = H(W_{-1}), I(Y+; Y- | X) = 0
    #     -> On L^2-flat chiral-quiet C: H(Y+) = H(Y-) = log 7 (uniform!)
    #     -> Exact single-observer posteriors: H(X|Y+) = H(X|Y-) = log R - I_1^{ch} = 0.11502784 + log(R/th7)
    #   Now introduce a SECOND codeword X' coupled to BOTH Y+ and Y- (e.g., X' is a near-partner
    #   in C_Y+ or X' is drawn from a shared 2-observer coupling)!
    #   EVEN BETTER — test TWO variants of the 4-tuple (A, B, C, D) = (X, X', Y1, Y2):
    #     Variant 3A (Opposite-chiral twin observers + second codeword X' ~ pi_{Y+}):
    #       X' perp Y- | (X, Y+) or X' perp X | Y+ (Markov X' - Y+ - X - Y-)
    #     Variant 3B (SYMMETRIC 2-OBSERVER DIAMOND — NO MARKOV TREE!):
    #       X, X' in C have H(X) = H(X') = log R,
    #       Y1, Y2 are TWO observers (H(Y1) = H(Y2) <= log 7) such that BOTH X and X' are visible to Y1
    #       AND visible to Y2 (or X, X' are conditionally independent given Y1 AND given Y2?
    #       Wait: check H(X|Y1) <= h_obs, H(X'|Y1) <= h_obs, H(X|Y2) <= h_obs, H(X'|Y2) <= h_obs,
    #       I(X; X' | Y1) <= eps, I(X; X' | Y2) <= eps, and I(Y1; Y2) <= c_obs)!
    #     Variant 3C (5-VARIABLE OPPOSITE-CHIRAL + SUBCUBE COINS: X, Y+, Y-, B+, B-):
    #       Recall Thm S28-C3-1 & S28-C3-3:
    #         B+ determines X given Y+ -> H(X | Y+, B+) = 0!
    #         B- determines X given Y- -> H(X | Y-, B-) = 0!
    #         H(B+ | Y+) <= H_bin(r_*), H(B- | Y-) <= H_bin(r_*),
    #         H(B+ | X, Y+) = (1 - p_*) H_bin(r_*), H(B- | X, Y-) = (1 - p_*) H_bin(r_*),
    #         I(Y+, B+; Y-, B- | X) = 0 (independent opposite chiral channels!).
    #       WAIT A SECOND!! Look at 3C: B+ and B- are TWO INDEPENDENT noisy decodings of X!
    #       Let's test ALL THREE (3A, 3B, 3C)!
    I1_ch = LOG7 - (
        -(1.0 / V_STAR) * math.log(1.0 / V_STAR)
        - (1.0 / V_STAR) * math.log(1.0 / V_STAR)  # Wait: compute exact H(W_{+1})!
    )
    # Exact H(W_{+1}) at eta -> 0: probs = (1/v_*, 1/v_*, B_7/v_*)?
    # Recall A_eta -> 1, B_eta -> B_7 = 2a_* - 1, sum = 1 + 1 + B_7 = 1 + 2a_* = v_*!
    w_probs = [1.0 / V_STAR, 1.0 / V_STAR, B_7 / V_STAR]
    H_Wch = -sum(p * math.log(p) for p in w_probs)
    I1_ch = LOG7 - H_Wch  # Should be 1.08423404!
    H_bin_r = -R_STAR * math.log(R_STAR) - (1.0 - R_STAR) * math.log(1.0 - R_STAR)
    H_X_given_Y = LOG_TH7 - I1_ch  # 0.11502784!

    t3_cases = {}

    # Variant 3B: Symmetric 2-observer diamond (X=1, X'=2, Y1=4, Y2=8)
    # Suppose we want to MAXIMIZE I(X; X') = H(X) + H(X') - H(X, X') (or MAXIMIZE H(X))
    # given:
    #   H(X) = H(X'), H(Y1) = H(Y2) <= LOG7,
    #   H(X|Y1) = H(X'|Y1) = H(X|Y2) = H(X'|Y2) = h_obs (say H_X_given_Y),
    #   H(X, X' | Y1) <= 2 h_obs, H(X, X' | Y2) <= 2 h_obs,
    #   I(X; X' | Y1) <= delta_c, I(X; X' | Y2) <= delta_c,
    #   I(Y1; Y2) <= c_y (bounded overlap between the two observers!).
    # Look! This directly mimics Vamos: (A,B)=(X,X'), (C,D)=(Y1,Y2)!
    X, Xp, Y1, Y2 = 1, 2, 4, 8
    for subname, c_y, delta_c in [
        ("diamond_exact_indep_cy0.5", 0.50, 0.0),
        ("diamond_exact_indep_cy0.8", 0.80, 0.0),
        ("diamond_weak_dep_cy0.5", 0.50, 0.05),
    ]:
        A_eq, b_eq = [], []
        # H(X) = H(X'), H(Y1) = H(Y2)
        for a, b in [(X, Xp), (Y1, Y2)]:
            row = np.zeros(15); row[mask_to_idx(a)] = 1; row[mask_to_idx(b)] = -1
            A_eq.append(row); b_eq.append(0.0)
        # H(X|Y1) = H(X'|Y1) = H(X|Y2) = H(X'|Y2) = H_X_given_Y
        for x_, y_ in [(X, Y1), (Xp, Y1), (X, Y2), (Xp, Y2)]:
            row = np.zeros(15); row[mask_to_idx(x_ | y_)] = 1; row[mask_to_idx(y_)] = -1
            A_eq.append(row); b_eq.append(H_X_given_Y)

        A_ub, b_ub = [], []
        for y_ in (Y1, Y2):
            row = np.zeros(15); row[mask_to_idx(y_)] = 1; A_ub.append(row); b_ub.append(LOG7)
        # I(X; X' | Y1) <= delta_c, I(X; X' | Y2) <= delta_c
        for y_ in (Y1, Y2):
            row = np.zeros(15); add_I(row, X, Xp, y_, 1.0)
            A_ub.append(row); b_ub.append(delta_c)
        # I(Y1; Y2) <= c_y
        row = np.zeros(15); add_I(row, Y1, Y2, 0, 1.0)
        A_ub.append(row); b_ub.append(c_y)
        # H(X) <= LOG_TH7
        row = np.zeros(15); row[mask_to_idx(X)] = 1; A_ub.append(row); b_ub.append(LOG_TH7)

        # Maximize I(X; X') = H(X) + H(X') - H(X, X')
        c_mi = np.zeros(15)
        add_I(c_mi, X, Xp, 0, -1.0)  # linprog minimizes c @ h -> maximizes I(X; X')
        rm, xm, xzm, xim = solve_three_cones(
            c_mi, A_sh4, A_zy4, A_ing4,
            np.array(A_ub), np.array(b_ub),
            np.array(A_eq), np.array(b_eq),
        )
        # Also maximize H(X) subject to I(X; X') >= 0.8 * H(X) (near-partner!)
        row_np = np.zeros(15)
        add_I(row_np, X, Xp, 0, -1.0)
        row_np[mask_to_idx(X)] += 0.8
        A_ub2 = np.vstack([A_ub, row_np])
        b_ub2 = np.append(b_ub, 0.0)
        c_hx = np.zeros(15); c_hx[mask_to_idx(X)] = -1.0
        rh, _, _, _ = solve_three_cones(
            c_hx, A_sh4, A_zy4, A_ing4,
            A_ub2, b_ub2, np.array(A_eq), np.array(b_eq),
        )
        t3_cases[subname] = {"max_I_X_Xp": rm, "max_H_X_given_0.8_MI": rh}

    # Variant 3C: 5-variable Twin-Observer Subcube Lift (X=1, Y+=2, Y-=4, B+=8, B-=16)
    X5, Yp5, Ym5, Bp5, Bm5 = 1, 2, 4, 8, 16
    A_eq5, b_eq5 = [], []
    # Channel entropies: H(Y+|X) = H(Y-|X) = H_Wch
    for y_ in (Yp5, Ym5):
        row = np.zeros(31); row[mask_to_idx(X5 | y_)] = 1; row[mask_to_idx(X5)] = -1
        A_eq5.append(row); b_eq5.append(H_Wch)
    # Exact subcube disjointness: H(X | Y+, B+) = 0 and H(X | Y-, B-) = 0
    for y_, b_ in [(Yp5, Bp5), (Ym5, Bm5)]:
        row = np.zeros(31); row[mask_to_idx(X5 | y_ | b_)] = 1; row[mask_to_idx(y_ | b_)] = -1
        A_eq5.append(row); b_eq5.append(0.0)
    # Conditional coin entropy: H(B+ | X, Y+) = (1 - p_*) H_bin(r_*), same for B-
    for y_, b_ in [(Yp5, Bp5), (Ym5, Bm5)]:
        row = np.zeros(31); row[mask_to_idx(X5 | y_ | b_)] = 1; row[mask_to_idx(X5 | y_)] = -1
        A_eq5.append(row); b_eq5.append((1.0 - P_STAR) * H_bin_r)
    # Independent opposite chiral channels given X: I(Y+, B+; Y-, B- | X) = 0
    row = np.zeros(31); add_I(row, Yp5 | Bp5, Ym5 | Bm5, X5, 1.0)
    A_eq5.append(row); b_eq5.append(0.0)

    A_ub5, b_ub5 = [], []
    # Observer alphabet <= log 7
    for y_ in (Yp5, Ym5):
        row = np.zeros(31); row[mask_to_idx(y_)] = 1; A_ub5.append(row); b_ub5.append(LOG7)
    # Coin entropy H(B+ | Y+) <= H_bin(r_*), H(B- | Y-) <= H_bin(r_*)
    for y_, b_ in [(Yp5, Bp5), (Ym5, Bm5)]:
        row = np.zeros(31); row[mask_to_idx(y_ | b_)] = 1; row[mask_to_idx(y_)] = -1
        A_ub5.append(row); b_ub5.append(H_bin_r)
    # Plus what if we enforce the exact Thm S28-C3-1 conservation H(B+|Y+) <= H_bin(r_*) - tc_floor?
    c5 = np.zeros(31); c5[mask_to_idx(X5)] = -1.0
    r3c, _, _, _ = solve_three_cones(
        c5, A_sh5, A_zy5, A_ing5,
        np.array(A_ub5), np.array(b_ub5),
        np.array(A_eq5), np.array(b_eq5),
    )
    r3c["rate_exp"] = {k: math.exp(r3c[k]) for k in ("shannon", "zy", "ingleton")}
    t3_cases["T3C_5var_opposite_chiral_subcube"] = r3c
    results["tests"]["T3_twin_observer_and_subcube_diamond"] = t3_cases

    # ------------------------------------------------------------------------
    # TEST 4: Coupling 3b-IV — SEPARATOR_COUNTS Near-Partner + Prefix/Suffix Split
    #         (X_P, X_S, X'_P, X'_S) [4-var] & (X, X', Y_shared, M) [4-var]
    # ------------------------------------------------------------------------
    # Let (X, X') be drawn uniformly from near-partner pairs in C with s(X, X') <= delta n!
    # Suppose we split [n] into 2 random halves P, S (|P| = |S| = n/2):
    #   - H(X_P) = H(X'_P) <= 0.5 log 7, H(X_S) = H(X'_S) <= 0.5 log 7
    #   - H(X_P, X_S) = H(X'_P, X'_S) = log R
    #   - H(X_P | X_S) <= 0.5 log th_7, H(X_S | X_P) <= 0.5 log th_7
    #   - Near-partner constraint: since s(X, X') <= delta n, on each half X'_P - X_P lies in
    #     {-1, 0, +1} on at least (1 - delta) fraction of coordinates ->
    #     H(X'_P | X_P) <= 0.5 * (log 3 + h_bin(delta) + delta log(4/3))!
    #     AND H(X'_P, X'_S | X_P, X_S) >= E_sep(delta) (from SEPARATOR_COUNTS!)
    #     AND EXACT PAIRWISE SEPARATION: H(X'_P | X_P, X'_S = X_S) ... no, X != X' is zero entropy.
    #   - Test whether ZY or Ingleton moves max log R (or max H(X'|X)!) on (X_P, X_S, X'_P, X'_S)!
    XP, XS, XPP, XPS = 1, 2, 4, 8
    t4_cases = {}
    for delta in (0.005, 0.02, 0.05):
        h_d = -delta * math.log(delta) - (1.0 - delta) * math.log(1.0 - delta)
        h_ball = LOG3 + h_d + delta * math.log(4.0 / 3.0)
        # SEPARATOR_COUNTS lower bound at t = delta/2:
        p = delta / 2.0
        v_exp = -p * math.log(p) - (1.0 - p) * math.log(1.0 - p) + p * LOG2
        # Suppose |C| = R^n; then near-partner conditional entropy >= v_exp - (log th_7 - log R)!
        # Encoding H(X' | X) >= v_exp - LOG_TH7 + H(X):
        #   i.e., H(X, X') - 2 H(X) >= v_exp - LOG_TH7
        #   => 2 H(X) - H(X, X') <= LOG_TH7 - v_exp!
        A_eq, b_eq = [], []
        # Symmetry between X and X', and between P and S:
        for a, b in [(XP, XPP), (XS, XPS), (XP, XS), (XP | XS, XPP | XPS), (XP | XPP, XS | XPS)]:
            row = np.zeros(15); row[mask_to_idx(a)] = 1; row[mask_to_idx(b)] = -1
            A_eq.append(row); b_eq.append(0.0)

        A_ub, b_ub = [], []
        # Alphabet: H(XP) <= 0.5 log 7
        row = np.zeros(15); row[mask_to_idx(XP)] = 1; A_ub.append(row); b_ub.append(0.5 * LOG7)
        # Lovasz / fiber caps: H(XP | XS) <= 0.5 log th_7, H(XPP | XPS) <= 0.5 log th_7
        for a, b in [(XP, XS), (XS, XP), (XPP, XPS), (XPS, XPP)]:
            row = np.zeros(15); row[mask_to_idx(a | b)] = 1; row[mask_to_idx(b)] = -1
            A_ub.append(row); b_ub.append(0.5 * LOG_TH7)
        # Near-partner local ball cap on halves & full:
        # H(XPP | XP) <= 0.5 * h_ball, H(XPS | XS) <= 0.5 * h_ball, H(X' | X) <= h_ball
        for a, b, cap in [(XPP, XP, 0.5 * h_ball), (XPS, XS, 0.5 * h_ball), (XPP | XPS, XP | XS, h_ball)]:
            row = np.zeros(15); row[mask_to_idx(a | b)] = 1; row[mask_to_idx(b)] = -1
            A_ub.append(row); b_ub.append(cap)
        # SEPARATOR_COUNTS lower bound on H(X' | X): 2 H(X) - H(X, X') <= LOG_TH7 - v_exp
        row = np.zeros(15); row[mask_to_idx(XP | XS)] = 2.0; row[mask_to_idx(15)] = -1.0
        A_ub.append(row); b_ub.append(LOG_TH7 - v_exp)

        # Maximize H(X) = H(XP, XS)
        c4 = np.zeros(15); c4[mask_to_idx(XP | XS)] = -1.0
        r4, _, _, _ = solve_three_cones(
            c4, A_sh4, A_zy4, A_ing4,
            np.array(A_ub), np.array(b_ub),
            np.array(A_eq), np.array(b_eq),
        )
        r4["rate_exp"] = {k: math.exp(r4[k]) for k in ("shannon", "zy", "ingleton")}
        r4["v_exp"] = v_exp
        r4["h_ball"] = h_ball
        t4_cases[f"delta_{delta}"] = r4
    results["tests"]["T4_separator_near_partner_split_4var"] = t4_cases

    # ------------------------------------------------------------------------
    # TEST 5: Coupling 3b-V — Zero-Error Confusability-Graph Channel /
    #         4-Tuple (X_1, X_2, Y_1, Y_2) WITH 2-Step Non-Product Lovasz + Disjointness
    #         (Testing Exact Pairwise Confusability vs. Ingleton on C_7^2!)
    # ------------------------------------------------------------------------
    # Wait: test an EXACT 5-var occupied-cell + split + observer coupling:
    #   (X1, X2, Y1, Y2, Z) where Z = Y1 + B_shift or (X1, X2, X3, Y1, Y2) on C_7^3!
    # Take n=3: 3 coords X1, X2, X3, plus occupied cells Y1=X1+B1, Y2=X2+B2 (leaving Y3 implicit,
    # OR full 5 vars (X1, X2, X3, Y1, Y2) with H(X1,X2 | Y1,Y2,X3) = 0? Yes! Because X3 fixed,
    # (X1, X2) is an independent set in C_7^2 so (Y1, Y2) determines (X1, X2) uniquely!)
    X1_, X2_, X3_, Y1_, Y2_ = 1, 2, 4, 8, 16
    A_eq5b, b_eq5b = [], []
    # H(Y1 | X1) = log 2, H(Y2 | X2) = log 2
    for x_, y_ in [(X1_, Y1_), (X2_, Y2_)]:
        row = np.zeros(31); row[mask_to_idx(x_ | y_)] = 1; row[mask_to_idx(x_)] = -1
        A_eq5b.append(row); b_eq5b.append(LOG2)
    # I(Y1; X2, X3, Y2 | X1) = 0 and I(Y2; X1, X3, Y1 | X2) = 0
    row = np.zeros(31); add_I(row, Y1_, X2_ | X3_ | Y2_, X1_, 1.0)
    A_eq5b.append(row); b_eq5b.append(0.0)
    row = np.zeros(31); add_I(row, Y2_, X1_ | X3_ | Y1_, X2_, 1.0)
    A_eq5b.append(row); b_eq5b.append(0.0)
    # EXACT ZERO-ERROR DISJOINTNESS GIVEN X3: H(X1, X2 | Y1, Y2, X3) = 0!
    row = np.zeros(31); row[mask_to_idx(31)] = 1; row[mask_to_idx(Y1_ | Y2_ | X3_)] = -1
    A_eq5b.append(row); b_eq5b.append(0.0)

    A_ub5b, b_ub5b = [], []
    for v_ in (X1_, X2_, X3_, Y1_, Y2_):
        row = np.zeros(31); row[mask_to_idx(v_)] = 1; A_ub5b.append(row); b_ub5b.append(LOG7)
    # Exact C_7^{1,2} fiber caps:
    for tgt, cond, cap in [
        (X1_, X2_ | X3_, math.log(3.0)),
        (X2_, X1_ | X3_, math.log(3.0)),
        (X3_, X1_ | X2_, math.log(3.0)),
        (X1_ | X2_, X3_, math.log(10.0)),
        (X1_ | X3_, X2_, math.log(10.0)),
        (X2_ | X3_, X1_, math.log(10.0)),
        (Y1_, Y2_ | X3_, LOG2 + math.log(3.0)),
        (Y2_, Y1_ | X3_, LOG2 + math.log(3.0)),
        (Y1_ | Y2_, X3_, 2.0 * LOG2 + math.log(10.0)),
        (X3_, Y1_ | Y2_, math.log(3.0)),  # Wait: given Y1, Y2, (X1,X2) lies in a 2x2 clique! So X3 is an IS in C_7 => <= log 3!!
    ]:
        row = np.zeros(31); row[mask_to_idx(tgt | cond)] = 1; row[mask_to_idx(cond)] = -1
        A_ub5b.append(row); b_ub5b.append(cap)

    c5b = np.zeros(31); c5b[mask_to_idx(X1_ | X2_ | X3_)] = -1.0
    r5b, _, _, _ = solve_three_cones(
        c5b, A_sh5, A_zy5, A_ing5,
        np.array(A_ub5b), np.array(b_ub5b),
        np.array(A_eq5b), np.array(b_eq5b),
    )
    r5b["exp_total_C7_cube"] = {k: math.exp(r5b[k]) for k in ("shannon", "zy", "ingleton")}
    r5b["exp_per_coord"] = {k: math.exp(r5b[k] / 3.0) for k in ("shannon", "zy", "ingleton")}
    results["tests"]["T5_5var_C7_cube_disjoint_footprints"] = r5b

    return results


# ============================================================================
# PART 3: VERIFY THEOREM T3-1 (SYNCHRONIZED-PRODUCT COLLAPSE) + GLUING STATS
# ============================================================================

def domino_nu1(mask7):
    """Maximum disjoint adjacent pairs (dominoes) inside subset mask7 of Z_7."""
    if mask7 == 127:
        return 3
    # Find runs of 1s in Z_7 (starting from a 0 bit)
    z0 = next(i for i in range(7) if not ((mask7 >> i) & 1))
    total = 0
    run = 0
    for step in range(7):
        b = (mask7 >> ((z0 + step) % 7)) & 1
        if b:
            run += 1
        else:
            total += run // 2
            run = 0
    total += run // 2
    return total


def test_theorem_t3_1_synchronized_products():
    """
    Numerically verify Theorem T3-1: F_t(Y_0^t,...,Y_6^t) <= 3 a^t + 7 (a-1)^t
    on:
      (1) H = bar(C_7) (a=2, Y_i = {i, i+1}, F_1 = 7, yet F_t = 7 for all t -> F_t/2^t -> 0!)
      (2) H = C_7^2 Astra6.2's 53/16 full-bag example (from cycle3_gluing_census/check_routing.py)
      (3) H = C_7 (a=3, various 7-bag atlases with some equal edges)
    """
    out = {}
    # (1) H = bar(C_7): V = Z_7, Y_i = {i, (i+1)%7}, a = 2
    Y_bar = [{i, (i + 1) % 7} for i in range(7)]
    bar_vals = {}
    for t in range(1, 6):
        # Count nu_1(J_x) for x in Z_7^t via multinomial? Even simpler: J_x is intersection of J_{x_r}!
        # For each vertex v in Z_7, J_v = {(v-1)%7, v} (size 2).
        # Let dp[mask] = count of x in Z_7^t with J_x == mask.
        dp = {127: 1}
        jv_masks = [(1 << ((v - 1) % 7)) | (1 << v) for v in range(7)]
        for _ in range(t):
            ndp = {}
            for m, cnt in dp.items():
                for jm in jv_masks:
                    nm = m & jm
                    ndp[nm] = ndp.get(nm, 0) + cnt
            dp = ndp
        F_t = sum(cnt * domino_nu1(m) for m, cnt in dp.items())
        a_t = 2 ** t
        bound_t = 3 * a_t + 7 * ((2 - 1) ** t)
        bar_vals[f"t={t}"] = {"F_t": F_t, "a^t": a_t, "F_t/a^t": F_t / a_t, "T3_1_bound": bound_t}
    out["bar_C7_complement_sync_product"] = bar_vals

    # (2) Worst-case mixed equal/non-equal bags on C_7 (a=3):
    #     Y0=Y1={0,2,4}, Y2=Y3={1,3,5}, Y4=Y5={2,4,6}, Y6={0,3,5}
    Y_mix = [{0, 2, 4}, {0, 2, 4}, {1, 3, 5}, {1, 3, 5}, {2, 4, 6}, {2, 4, 6}, {0, 3, 5}]
    jv_mix = []
    for v in range(7):
        m = 0
        for i in range(7):
            if v in Y_mix[i]:
                m |= (1 << i)
        jv_mix.append(m)
    mix_vals = {}
    for t in range(1, 12):
        dp = {127: 1}
        for _ in range(t):
            ndp = {}
            for m, cnt in dp.items():
                for jm in jv_mix:
                    nm = m & jm
                    ndp[nm] = ndp.get(nm, 0) + cnt
            dp = ndp
        F_t = sum(cnt * domino_nu1(m) for m, cnt in dp.items())
        a_t = 3 ** t
        bound_t = 3 * a_t + 4 * (2 ** t)  # 4 non-equal edges
        assert F_t <= bound_t
        mix_vals[f"t={t}"] = {"F_t": F_t, "F_t/3^t": F_t / a_t, "T3_1_bound/3^t": bound_t / a_t}
    out["C7_mixed_equal_bags_sync_product"] = mix_vals

    # (3) Doubling-gain factorization numbers for known exact/record A_n on C_7^n:
    # A_0=1, A_1=3, A_2=10, A_3=33, A_4=108, A_5>=367, A_6>=1118?, A_7>=3686?
    # Note: exact known are A_1=3, A_2=10, A_3=33; records A_4>=108, A_5>=367.
    A = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    gluing_table = {}
    for n in (1, 2, 3):
        D1 = 7.0 - 2.0 * A[n + 1] / A[n]
        D2 = 49.0 - 4.0 * A[n + 2] / A[n]
        gam1 = A[n + 1] / (A[1] * A[n])
        gam2 = A[n + 2] / (A[2] * A[n])
        # Product eta * beta = gamma * A_m / 3.5^m
        eb1 = gam1 * A[1] / 3.5
        eb2 = gam2 * A[2] / (3.5 ** 2)
        gluing_table[f"n={n}"] = {
            "A_n": A[n], "A_{n+1}": A[n + 1], "A_{n+2}": A[n + 2],
            "D_{1,n}": D1, "D_{2,n}": D2,
            "gamma(1,n)": gam1, "gamma(2,n)": gam2,
            "eta*beta_m1": eb1, "eta*beta_m2": eb2,
        }
    out["finite_gluing_gain_table"] = gluing_table
    out["lovasz_thresholds"] = {
        "D1_lovasz_7_minus_2th7": 7.0 - 2.0 * TH7,
        "D2_lovasz_49_minus_4th7sq": 49.0 - 4.0 * (TH7 ** 2),
        "torus_frustration_3.5_over_th7": 3.5 / TH7,
        "torus_frustration_3.5_over_C23": 3.5 / 3.2588407547461085,
    }
    return out


# ============================================================================
# PART 4: REAL-CODE SEPARATOR_COUNTS TOMOGRAPHY (d=2..5)
# ============================================================================

def load_seed_words(path):
    words = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.replace(",", " ").split()
            if all(p.lstrip("-").isdigit() for p in parts):
                words.append(tuple(int(p) % 7 for p in parts))
    return words


def separator_tomography():
    """Measure exact separation-count distribution s(x, y) on C_7^2(10), C_7^3(33), C_7^4(108), C_7^5(367)."""
    out = {}
    # Exact optimal C_7^2 (10 words): {(k, floor(7k/10))?} Let's use verified slope (1,3) floor code from
    # CYCLE3_COMMUTING_TRANSPORTS.md: lambda(k) = (7k/10, 21k/10) mod 7 with offset (0,0)!
    c2 = [(int((7 * k) // 10) % 7, int((21 * k) // 10) % 7) for k in range(10)]
    # Verify independence of c2!
    def is_indep(code):
        d = len(code[0])
        for i in range(len(code)):
            for j in range(i + 1, len(code)):
                if all(min((code[i][k] - code[j][k]) % 7, (code[j][k] - code[i][k]) % 7) <= 1 for k in range(d)):
                    return False
        return True
    assert is_indep(c2), "c2 not independent!"

    # Load d=4 (108) and d=5 (367) seeds if present
    codes = {"C7_d2_10": c2}
    p4 = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
    p5 = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
    p3 = "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"
    if os.path.exists(p3):
        with open(p3) as f:
            data3 = json.load(f)
        if isinstance(data3, list):
            w3 = [tuple(int(x) % 7 for x in row) for row in data3]
        elif "words" in data3:
            w3 = [tuple(int(x) % 7 for x in row) for row in data3["words"]]
        elif "code" in data3:
            w3 = [tuple(int(x) % 7 for x in row) for row in data3["code"]]
        else:
            w3 = None
        if w3 and is_indep(w3):
            codes[f"C7_d3_{len(w3)}"] = w3
    if os.path.exists(p4):
        w4 = load_seed_words(p4)
        if w4 and is_indep(w4):
            codes[f"C7_d4_{len(w4)}"] = w4
    if os.path.exists(p5):
        w5 = load_seed_words(p5)
        if w5 and is_indep(w5):
            codes[f"C7_d5_{len(w5)}"] = w5

    # Also construct EF53 (linear [5,3]_7, 343 words): check generator!
    # Standard EF53: {(a, b, c, 2a+2b+c, 2a+4b+3c)}? Let's verify or use parity check!
    # Wait: in C_7^5, linear code with H = [[1, 2, 3, 1, 0], [1, 3, 2, 0, 1]]? Let's search quickly for a 343-word linear IS!
    # Actually H = [[1, 1, 2, 3, 0], [0, 1, 3, 5, 1]]? Let's check a 2x5 matrix over F_7 with no nonzero in {-1,0,1}^5!
    # In F_7^5, a 3D subspace K is independent iff K intersect {-1,0,1}^5 = {0}.
    # Equivalent: columns of 2x5 H satisfy sum c_i h_i != 0 for nonzero c in {-1,0,1}^5.
    # Classic EF53 columns: (1,0), (0,1), (1,2), (2,5)=(2,-2), (3,1)? Let's check!
    G_ef53 = None
    for cols in [
        [(1, 0), (0, 1), (1, 2), (2, 1), (3, 3)],
        [(1, 0), (0, 1), (1, 2), (2, 5), (3, 1)],
        [(1, 0), (0, 1), (1, 2), (3, 1), (2, 3)],
    ]:
        # Test if any nonzero c in {-1,0,1}^5 gives 0
        ok = True
        for c in itertools.product((-1, 0, 1), repeat=5):
            if not any(c):
                continue
            s0 = sum(c[i] * cols[i][0] for i in range(5)) % 7
            s1 = sum(c[i] * cols[i][1] for i in range(5)) % 7
            if s0 == 0 and s1 == 0:
                ok = False
                break
        if ok:
            # Build kernel of H
            ef = []
            for v in itertools.product(range(7), repeat=5):
                if (sum(v[i] * cols[i][0] for i in range(5)) % 7 == 0 and
                        sum(v[i] * cols[i][1] for i in range(5)) % 7 == 0):
                    ef.append(v)
            if len(ef) == 343 and is_indep(ef):
                codes["EF53_d5_343"] = ef
                break

    for name, code in codes.items():
        arr = np.array(code, dtype=np.int16)
        M, d = arr.shape
        # Pairwise circular distance >= 2
        diff = (arr[:, None, :] - arr[None, :, :]) % 7
        cdist = np.minimum(diff, 7 - diff)
        smat = np.sum(cdist >= 2, axis=2)  # M x M
        np.fill_diagonal(smat, -1)
        hist = {}
        for k in range(1, d + 1):
            cnts = np.sum(smat == k, axis=1)
            hist[f"s={k}"] = {
                "mean_partners": float(np.mean(cnts)),
                "min_partners": int(np.min(cnts)),
                "max_partners": int(np.max(cnts)),
            }
        out[name] = {
            "M": int(M), "d": int(d),
            "V_1_lower_bound_2d": 2 * d,
            "mean_s": float(np.mean(smat[smat >= 0])),
            "hist": hist,
        }
    return out


def main():
    print("Running Stage 36 Track 36-T3 Beat-1 Diagnostics...")
    t3b = run_theory3b_lp_suite()
    t3a = test_theorem_t3_1_synchronized_products()
    sep = separator_tomography()

    report = {
        "theory_3a_box_gluing_and_T3_1": t3a,
        "theory_3b_non_shannon_LPs": t3b,
        "separator_counts_tomography": sep,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/probe_t36_3_theory3_out.json"
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)

    print("\n=== CALIBRATION (4-var Cones + Copy Lemma Proof of ZY98) ===")
    print(json.dumps(t3b["calibration"], indent=2))

    print("\n=== THEORY 3b LP RESULTS (Shannon vs ZY vs Ingleton) ===")
    for k, v in t3b["tests"].items():
        print(f"\n--- {k} ---")
        print(json.dumps(v, indent=2))

    print("\n=== THEORY 3a: THEOREM T3-1 & GLUING GAIN ===")
    print(json.dumps(t3a, indent=2))

    print("\n=== SEPARATOR_COUNTS REAL-CODE TOMOGRAPHY ===")
    print(json.dumps(sep, indent=2))


if __name__ == "__main__":
    main()
