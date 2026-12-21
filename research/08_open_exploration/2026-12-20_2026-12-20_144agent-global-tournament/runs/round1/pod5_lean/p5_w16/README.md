# p5_w16 — Bucket 15: Biorthogonal Lovasz Collapse Lemma (Pure Lean 4.32.2)

- **Pod:** `pod5_lean`
- **Status:** `proved (Lean)` (barrier/collapse lemma confirming Bucket 15 kill; `is_candidate: false`)
- **Staging module:** `runs/round1/pod5_lean/staging/Bucket15Biorthogonal.lean`
- **Local copy:** `Bucket15Biorthogonal.lean` (byte-for-byte identical)
- **Verification log:** `lean_verify.log` (Lean 4.32.2, zero external imports, zero `sorry`, zero warnings, exit code 0)

## What Is Proved (Pure Lean 4.32.2 Kernel, `Init` Only)

1. **`Bucket15.IntVec` (`[propext, Quot.sound]`):**
   - `lagrange_identity`: exact identity `||u||^2 ||v||^2 - <u, v>^2 = sum_{0 <= i < j < n} (u_i v_j - u_j v_i)^2`.
   - `cauchy_schwarz_int`: `<u, v>^2 <= ||u||^2 ||v||^2`.
   - `biorthogonal_collapse_int`: `<u, v> = 1` and `||u||^2 ||v||^2 <= 1` force `||u||^2 ||v||^2 = 1`, `lagrangeRHS = 0`, `u_i v_j = u_j v_i` for all `i, j < n`, `||u||^2 = ||v||^2 = 1`, and exact equality `u_i = v_i`.
   - `biorthogonal_nonedge_collapse_int`: `<u, w> = <v, w>` for every vector `w`.
   - `mul_dot_eq_normSq_mul`: `u_i <u, v> = ||u||^2 v_i` for proportional vectors.
   - `normSq_sub`: `||u - v||^2 = ||u||^2 + ||v||^2 - 2 <u, v>`.
2. **`Bucket15.NatVec` (`[propext, Quot.sound]`):**
   - `lagrange_identity_nat` and `biorthogonal_collapse_nat` lifted from `IntVec`.
3. **`Bucket15.RatVec` (`[propext, Classical.choice, Quot.sound]`):**
   - `lagrange_identity` and `cauchy_schwarz_rat` directly over `Rat`.
   - `biorthogonal_collapse_rat`: `<u, v> = 1` and `||u||^2 ||v||^2 <= 1` force `||u||^2 ||v||^2 = 1`, `0 < ||u||^2`, `0 < ||v||^2`, `u_i v_j = u_j v_i`, `v_i = (||u||^2)^{-1} u_i`, and `u_i = (||v||^2)^{-1} v_i`.
   - `biorthogonal_unit_collapse_rat`: equal norms (`||u||^2 = ||v||^2`) force `||u||^2 = ||v||^2 = 1` and `u_i = v_i`.
   - `umbrella_invariant_rat`: `<c, u> <c, v> = (||u||^2)^{-1} <c, u>^2` for any handle `c`.
   - `biorthogonal_rep_collapse`: every bounded `BiorthogonalRep` of a graph collapses to a symmetric orthogonal representation `u` (`<u_k, u_l> = 0` on non-edges) with identical umbrella handle products.
   - `biorthogonal_indep_bessel_rat`: for every independent set `I`, `sum_{k in I} <c, u_k> <c, v_k> <= ||c||^2`.
4. **`Bucket15.Examples`:**
   - Scaled non-equal proportional witness `u = (2, 1)`, `v = (2/5, 1/5)` (`<u, v> = 1`, `||u||^2 = 5`, `||v||^2 = 1/5`, `u_0 != v_0`, `u_i v_j = u_j v_i`).
   - Strict non-collapse counterexample `u = (1, 1)`, `v = (1, 0)` (`<u, v> = 1`, `||u||^2 ||v||^2 = 2 > 1`, `lagrangeRHS = 1`, `u_0 v_1 != u_1 v_0`, zero axioms).

## What Is Only Numerical

None. Every claim in this deliverable is kernel-verified in pure Lean 4.32.2.

## What Was Killed (Closed-Bucket Check)

- **Closest buckets:** Bucket 15 (`Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz`, `exp107`) and Bucket 3 (`Hilbert-Space / PSD / Orthogonal Rep`).
- **Exact kill confirmed:** Bounded biorthogonal handles (`<u_k, v_k> = 1`, `||u_k||^2 ||v_k||^2 <= 1`) cannot escape symmetric orthogonal Lovasz representations (Bucket 3) and therefore cannot beat `vartheta(C_7) = 3.3176672073940954`. The hypothesis `||u||^2 ||v||^2 <= 1` is sharp (`u = (1, 1), v = (1, 0)` fails proportionality at product `2`).
- This module does **not** prove any new upper bound below `vartheta(C_7)` (no Species 1/2 candidate gate run applies).
