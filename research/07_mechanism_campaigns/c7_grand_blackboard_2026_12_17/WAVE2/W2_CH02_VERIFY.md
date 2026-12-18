# W2-CH02 independent verification report

**Verifier:** w2-ch02-verifier (independent Verification Lead, no shared code)  
**Timeline:** tree-bba8c42c2ad1a828 / task w2-ch02-v; shared team task task-30  
**Date:** 2026-12-17  
**Scope:** s = 3/5 only. No commit. Only this file was written.

## Verdict: FAIL — the exact certificate does not establish A_{3/5} ∈ Γ3

The bundle's exact rational linear algebra, slacks, and PSD blocks all check out, and the intended implication Γ3 ⇒ COP_49 is valid. However, the polynomial map stored in the bundle is **orbit-summed**, while the target coefficients `a_γ` are **per-monomial** coefficients. The checker compares them without dividing the map rows by the orbit size. Consequently the certified Gram form is not P_{A_{3/5}}; it is wrong by the G-orbit size on every one of the 7,639 rows. An exact one-line counterexample is at y = e_0 (equivalently x = e_0): the certificate's SOS form gives B_0[0,0] = a_0/49, whereas P_{A_{3/5}}(e_0) = M_00 = a_0.

Because the polynomial identity fails, this certificate does **not** prove A_{3/5} ∈ Γ3, does **not** prove A_{3/5} ∈ COP_49, and does **not** establish global optimality of m_2(3/5) = 143104/1534511. The exact upper bound at p* is independently confirmed; the missing piece is exactly the lower-bound certificate.

---

## 1. Artifact integrity (PASS)

- File: `W2-CH02_exact_certificate.pkl.gz`; SHA-256 `c84b0398373171446b16a0fbd6540a718cb7054d47b6e3d3b0647ee25abf72ca`; size 1,845,201 bytes — matches meta/report.
- Keys: `a_den, a_num, block_sizes, map_K, map_cols, map_rows, meta, orbit_reps, slacks, sqrows, x_blocks`.
- `block_sizes = [181,156,156,132,300]`; `len(x_blocks) = [16471,12246,12246,8778,45150] = [m(m+1)/2]`; every entry is a `Fraction`; 94,891 total block variables.
- 5,061 `slacks` are all `Fraction`; `sqrows = [2578,...,7638]` exactly equals the 5,061 squarefree representatives among the 7,639 `orbit_reps`.
- Sparse map: 492,073 entries, 94,891 distinct columns covering 0..94,890, rows covering 0..7638; no duplicated `(row,col)` pairs.
- `a_num/a_den`: 7,639 entries, all nonzero; 2,908 negative (all on squarefree rows).

## 2. Exact arithmetic checks of the advertised equation (PASS as stated, but wrong coefficient scale — see §3)

Ran the supplied `W2-CH02_check_certificate.py` from scratch without edits:

```
nonsq exact failures 0
sq exact failures / nonpositive 0 min slack 1.3955440617238978e-07
```

An independent `Fraction` recomputation from `x_blocks`, `map_K`, `a_num/a_den`, `sqrows`, `slacks` agrees exactly:

- 2,578 / 2,578 non-squarefree equations `sum_c map_K[r,c] x_c = (8/49) a_r` hold with zero defect.
- 5,061 / 5,061 squarefree slacks satisfy exactly `slack_j = a_{sqrows[j]} - (49/8) sum_c map_K[.] x_c`; all are > 0. Exact minimum: `21414777137/153451100000000000 = 1.3955440617238978e-7`.
- The certificate entries and the equations are exact rational/integer arithmetic; no floating-point decision is used in those checks.

These checks verify that the stored `x_blocks` solve the stored linear system. They do not by themselves show that the stored system is the coefficient system of `P_{A_{3/5}}`; that is where §3 fails.

## 3. Fatal defect: orbit-sum map vs per-monomial target

### 3.1 What `a` is (independently verified)

The intended polynomial is, with y_i = x_i²,

`P_M(y) = (sum_i y_i)^3 * y^T M y`,  M = A_{3/5} = W_{3/5}^{⊗2} - (143104/1534511) J_49.

I independently expanded `(sum_i y_i)^3 y^T M y` by direct multinomial enumeration for every one of the 7,639 representatives. The result matches `a_num[r]/a_den[r]` for **7,639 / 7,639** representatives (0 mismatches). Thus `a_γ` is the coefficient of the single monomial `y^γ`. In particular at γ0 = (5,0,...,0) (representative `(0,0,0,0,0)`):

`a_0 = 1391407/1534511 = M_00`, and `P_M(e_0) = a_0`.

### 3.2 What the bundle's map rows are

The map was constructed by summing the coefficient contribution over all monomials in each G-orbit (scratch `build_map.py`: `np.bincount(orb5[...], weights=...)`; the author's own scratch `validate3.py` correspondingly evaluates the map polynomial with a division by orbit size: `np.sum(poly*E/osize)`). This is also directly visible in the certificate:

- Row 0 is the orbit of `(0,0,0,0,0)` = all 49 monomials `y_v^5` (verified orbit size 49).
- In `map_K`, row 0 has exactly one nonzero entry: `(col 0, value 8)`, i.e. `V_row0 = 8*(49/8) = 49`.
- Column 0 is block 0, entry (0,0) = `B_0[0,0]`. The trivial-B2 basis column is `U_0[:,0] = e_{(0,0)}` with value 1, so the Gram contribution of this variable is `B_0[0,0] * sum_v y_v^5`: per-monomial coefficient `B_0[0,0]`, orbit total `49*B_0[0,0]`.
- The checker's row-0 equation is `8*x_0 = (8/49)*a_0`, hence `x_0 = a_0/49 = 1391407/75191039` (which is exactly `x_blocks[0][0]`).

Evaluating the certificate's SOS form at x = e_0 (all bases except the (0,0) trivial-basis row vanish; all other block row-0 entries are zero) gives

`Q(e_0) = B_0[0,0] = 1391407/75191039 = a_0/49 ≈ 0.018504957751681022`,

while the required target is `P_M(e_0) = a_0 = 1391407/1534511 ≈ 0.90674292983237`. The ratio is exactly **1/49**.

### 3.3 It is not a row-0 accident

I independently recomputed all orbit sizes under `G = D7 wr S2` (|G| = 392):

`#orbits sizes: 49 × 7, 98 × 33, 196 × 575, 392 × 7024`; total = 2,869,685 = C(53,5); all 7,639 representatives have distinct canonical orbit minima; minimum orbit size is 49.

For every representative row r with orbit size s_r, the target requires the total coefficient on that orbit to be `s_r * a_r`. The supplied equation instead enforces

`(49/8) sum_c map_K[r,c] x_c + slack_r = a_r` (with slack_r = 0 on non-squarefree rows),

i.e. the certificate's total on the orbit equals `a_r`, not `s_r*a_r`. Since `s_r ≥ 49` and all 7,639 `a_r` are nonzero, the required orbit-total equality fails on **7,639 / 7,639 rows**. (This is an independent exact count using the recomputed s_r.)

As a second independent numeric sanity check, at a random positive y the direct Gram/SOS evaluation of the certificate's blocks is `1082.7590304934477`, whereas `P_{A_{3/5}}(y) = 368322.5389399031` (ratio 0.0029397); the author's scratch `validate3.py` only matched direct evaluation after its division by orbit size, confirming that the map is built as orbit sums.

## 4. What does pass: PSD blocks, orbit enumeration, upper bound

### 4.1 PSD blocks (PASS)

Supplied checker with `psd` argument, run from scratch (`/usr/bin/time -p python3 -B -u W2-CH02_check_certificate.py psd`), completed in 639.71 s with:

```
block 0 m 181 Bareiss PD True
block 1 m 156 Bareiss PD True
block 2 m 156 Bareiss PD True
block 3 m 132 Bareiss PD True
block 4 m 300 Bareiss PD True
```

As an independent cross-check of the Bareiss implementation I ran an unpivoted exact `Fraction` LDL^T on block 3 (132×132): all pivots > 0, minimum pivot `0.000143324598106735` (28.5 s). This confirms block 3 by a second exact algorithm; the other four blocks are the supplied checker's exact integer Bareiss runs.

### 4.2 Orbit enumeration and target formula (PASS)

- `G` size 392; all `orbit_reps` are sorted 5-tuples and form 7,639 distinct G-orbits covering all 2,869,685 degree-5 monomials.
- 5,061 squarefree orbits, first at row 2578; `sqrows` matches exactly.
- Independent direct expansion of P_M equals `a_num/a_den` on all 7,639 representatives.

### 4.3 Exact upper bound m_2(3/5) ≤ 143104/1534511 (PASS)

From W1-TCS §7 and the recorded S20 support, using exact `Fraction` arithmetic I recomputed `W_SS^{-1} 1` (S20 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]), obtaining:

- `m = 1 / (1^T W_SS^{-1} 1) = 143104/1534511`;
- `p* ≥ 0`, `sum p* = 1`, `min_{i in S20} p*_i > 0`;
- `max_{i in S20} |(W p*)_i - m| = 0`; off-support minimum `(W p*)_i - m = 51358/7672555 > 0`;
- `p*^T W p* = m` exactly.

Thus `min_{p∈Δ49} p^T W_{3/5}^{⊗2} p ≤ m` is exact. The missing direction is the lower bound from Γ3, which the defective certificate does not supply.

## 5. Sign/indexing audit of the intended implication (sound but premise not met)

If a valid Gram representation of `P_M(x) = (sum_i x_i^2)^3 sum_{a,b} M_{ab} x_a^2 x_b^2` as a sum of squares exists, then `P_M(x) ≥ 0` for all real x. For any x ≥ 0 put y_i = x_i² ≥ 0; then `P_M(x) = (sum_i y_i)^3 (y^T M y) ≥ 0`, and for x ≠ 0 this gives `y^T M y ≥ 0`, i.e. M is copositive on R_+^49. Hence `p^T A_{3/5} p ≥ 0` on the simplex, so `p^T W^{⊗2} p ≥ 143104/1534511`. I found no sign or index error in this implication or in the definition of A_{3/5}. The failure is solely that the supplied blocks do not represent the required P_M.

## 6. Bottom line and needed repair

**Result: FAIL.** The exact rational point solves the stored system with strict positive slacks and all five blocks are PD exactly, but the stored map is missing the G-orbit-size normalization relative to the per-monomial target coefficients. Therefore the statement `exact rational certificate proves A_{3/5} ∈ Γ3, hence global optimality of m2(3/5)=143104/1534511` is **not verified**; it is false as established by this bundle.

Repair: construct the map with per-monomial coefficients (divide each orbit-sum row by its orbit size s_r; under an orbit-sum convention the right-hand side `a_r` must be replaced by `s_r a_r` and the squarefree scalar columns scaled by `s_r`). Then re-solve the SDP and regenerate/re-audit the exact rational certificate. The existing `x_blocks` fails the corrected orbit-total equations on all 7,639 rows, so the repaired bundle is not a mere relabeling.

---

### Verification artifacts used (read-only)

- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH02.md`
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH02_exact_certificate_meta.json`
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH02_check_certificate.py`
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH02_exact_certificate.pkl.gz`
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TCS.md` (for S20/p* upper bound)
- `/tmp/w2ch02/` (author scratch; read only for map-construction audit; e.g. `build_map.py`, `validate3.py`, `Ubases.npz`)

No shared code from the author was imported for the independent equality, coefficient, orbit, or upper-bound checks; the only re-used author data were the certificate bundle and the S20 support list used by W1-TCS §7.
