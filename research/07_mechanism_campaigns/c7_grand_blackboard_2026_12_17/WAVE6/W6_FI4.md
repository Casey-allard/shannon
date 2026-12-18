# W6_FI4 — Wave 6: FI-4 genuine n=4 triple-cover Λ3 test

**Timeline:** tree-bba8c42c2ad1a828 · task w6-fi4  
**Shared task:** task-62 (claimed; completed with this file)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_FI4.md` only. No commit. No other repository file modified.  
**Corridor (unchanged; no corridor claim):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and equality remain open.

**Inputs read:** `WAVE5_INTEGRATION.md` (W6-09 and F4/Lambda3 sections), `WAVE1/W1_IT.md` (W1-IT-03 card), `WAVE5/W5_LAMBDA.md`, `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md` (§6/§8), and the existing pair-cover record `research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_2_108_out.json`. Compute was CPU-only on `ssh wick`; no corridor claim, no ledger/crossref edit, no admission.

---

## 0. Bottom line

1. **Ran the pre-registered W1-IT-03 n=4 triple-cover test on genuine uniform-code marginals.** The code is the known 108-word independent code `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` (all `C(108,2)=5778` word pairs verified nonadjacent in `C7^⊠4`). The cover is the four coordinate triples `B_j=[4]\{j}`, `j=0,1,2,3`, each with weight `alpha=1/3` (each coordinate lies in three triples, so every coordinate is covered to `3*(1/3)=1`). All four `q_j` are the actual uniform-law three-coordinate marginals; none is a KKT marginal.
2. **This is not a tautological n=3 single-block test.** The marginal supports contain many strong-product edges of `C7^⊠3`: 293, 285, 238, 366 conflict edges respectively (supports 104, 103, 94, 104). Hence none of the `q_j` is uniform on an independent set and `Lambda3(q_j) < H(q_j)` strictly (deficit 0.955 to 1.107). The W1-IT-03 single-block identity from `W5_LAMBDA.md` therefore does not apply.
3. **Outcome: NO KILL; FI-4 survives this genuine test (NUMERICAL).** The weighted RHS is `(1/3) sum_j Lambda3(q_j)`. SCS theta-body values give the numerical window `[4.7198751691, 4.7199388908]` (sum bracket `[14.15962551, 14.15981667]` before division by 3), while `log|C| = log108 = 4.68213122712422`. The RHS margin over `log108` is therefore in `[+0.0377439420, +0.0378076637]` nats (point value `+0.0377450393`). The window lies entirely above `log108`: no violation from this code/cover.
4. **Near-tight but numerically decisive here.** `(1/3) sum_j H(q_j) = 6.127317106072299`, so the Shearer defect is `D_Sh = 1.445185878948079`. The total theta-saving is `S = (1/3) sum_j (H(q_j)-Lambda3(q_j)) = 1.40744083966983` using point values, leaving `D_Sh - S = +0.03774503927825`. The RHS bracket width is 6.37e-5, about 590x smaller than the positive margin. This remains an SCS numerical bracket, not a rational certificate and not a proof of FI-4.
5. **Secondary diagnostic (not an FI-4 kill):** the literal symmetric CMI-charge allocation proposed in W1-IT-03 fails on this cover/code: `sum_j alpha_j I(U_{B_j}; U_{B_j^c}) = 2.4775405730 > D_Sh = 1.4451858789` (difference `(1/3)(sum_i H(U_i)-log108) = 1.0323546940`). Per W1-IT-03 this kills only that allocation, not FI-4.
6. **Status:** FI-4 remains OPEN; no proof, no opposite counterexample, no corridor claim. The n=3 single-block tautology was not rerun as evidence and no KKT-candidate diagnostic was used as a code law.

---

## 1. The n=4 triple-cover object and the genuine marginals

FI-4 (W1-IT-03) for this instance is

`log|C| <= (1/3) sum_{j=0}^3 Lambda_3(q_j)`,

where `q_j` is the marginal on the triple `B_j=[4]\{j}` of the uniform law on `C`, and

`Lambda_B(q) = H(q) + max_{x in TH(C7^{\boxtimes |B|})} sum_v q_v log x_v = inf_{w>0} [log theta_B(w) - <q,log w>]`.

### 1.1 Code and marginal descriptors

Seed: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`, 108 lines of 4 symbols in `Z_7`, sha256 `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`. Independence was checked over all 5778 unordered pairs: no pair has all coordinate differences in `{0,1,6} mod 7` (`bad_pairs=0`).

| block `j` (omitted coord) | block cols | support | `H(q_j)` | support conflicts (edges of `C7^⊠3` inside support) | max count |
|---:|---|---:|---:|---:|---:|
| 0 | [1,2,3] | 104 | 4.630786991527184 | 293 | 2 |
| 1 | [0,2,3] | 103 | 4.617950932627926 | 285 | 2 |
| 2 | [0,1,3] | 94 | 4.502426402534603 | 238 | 2 |
| 3 | [0,1,2] | 104 | 4.630786991527184 | 366 | 2 |

The inverse-image counts per triple state are 1 or 2 (4, 5, 14, 4 duplicate-projection values respectively). The q-array hashes (`sha256[:16]` of the float64 vector, little-endian) are `02d2c811a937f723`, `2add03ee4ebc35e1`, `b441280256eefedd`, `5a7c2edf7380dcc7` for `j=0,1,2,3`. The marginal index convention is `idx = c_a*49 + c_b*7 + c_c` for increasing block columns; this is the same indexing as the graph used in `W5_LAMBDA.md`.

**Shearer check (necessary, passes).** `sum_j H(q_j)/3 = 6.127317106072299 > log108 = 4.68213122712422`, with defect `D_Sh=1.445185878948079`. This is only the entropy inequality, not FI-4; most of this defect is consumed by the theta-savings in the Lambda terms.

---

## 2. Lambda3 theta-body computation

`G=C7^⊠3` has `N=7^3=343` vertices and `E=4459` edges (the code asserted `E==4459`). I reused the sparse conic dual formulation of `W5_LAMBDA.md` (`/tmp/w5lambda/scs_lambda3b.py` on wick), changing only the q source to the four saved `q_omit{j}.npy` files and adding an iteration count in the output (`/tmp/w6fi4/triple_scs.py`). For each marginal q:

`min mu + sum_i beta_i` subject to `M(mu,lambda,gamma,nu) >= 0` (344x344 PSD) and `beta_i >= -q_i + q_i log(q_i/gamma_i)` for `i in S=supp(q)`, with the same `M` pattern as `W5_LAMBDA.md` §2. This is the dual of `max_{x in TH(G)} sum_i q_i log x_i`; the returned value `Lam = H(q) + dual_objective` is an upper numerical estimate of `Lambda3(q)`.

For diagnostics I also evaluated the dual PSD value `Y`: `lowerLam = H(q) + sum_{i in S} q_i log(Y[0,i])`, plus `Y_00`, `lambda_min(Y)`, `max |diag(Y)-row0(Y)|` on coordinates 1..N, and `max |Y_ij|` on strong-product edges. This is the same lower/upper bracketing convention as W5_LAMBDA. Because `Y` is an SCS dual iterate with small residual, treat `[min(Lam,lowerLam), max(Lam,lowerLam)]` as a numerical window, not a rigorous rational interval.

Solver: SCS 3.3.2 through CVXPY 1.9.3, CPU-only on `ssh wick`, `eps_abs=eps_rel=eps`, `max_iters=200000`. Every solve returned status `optimal`. Runs: `j=0,2,3` at `eps=1e-6` (2600, 3700, 1625 iterations; 58.6 s, 65.8 s, 35.2 s; peak RSS ~181-182 MB). `j=1` is reported at `eps=1e-5` (1850 iterations, 43.9 s, 185.6 MB): a cold `eps=1e-6` refinement of this one marginal ran for 18 min at 100% CPU without returning, so that refinement was stopped and the optimal `eps=1e-5` solve is used; its wider window is still far above the kill threshold. The other three windows were solved directly at `eps=1e-6`.

---

## 3. Results

| j | support | `H(q_j)` | `Lambda3` (SCS dual value) | numerical window `[lo,hi]` | `H(q_j)-Lambda3` | SCS/PSD diagnostics |
|---:|---:|---:|---:|---:|---:|---|
| 0 | 104 | 4.630786991527 | 3.546505727033 | [3.546505724944, 3.546505727033] | 1.084281264495 | Y00 1.0000000246; min eig -4.2e-14; diag-row0 1.56e-7; edge 7.9e-7; eps 1e-6 |
| 1 | 103 | 4.617950932628 | 3.541363032574 | [3.541363032574, 3.541530569365] | 1.076587900054 | Y00 1.0000111173; min eig -2.5e-14; diag-row0 1.78e-5; edge 7.3e-6; eps 1e-5 |
| 2 | 94 | 4.502426402535 | 3.547694198546 | [3.547690908731, 3.547694198546] | 0.954732203989 | Y00 0.9999994919; min eig -1.2e-13; diag-row0 1.41e-6; edge 3.9e-7; eps 1e-6 |
| 3 | 104 | 4.630786991527 | 3.524065841055 | [3.524065841055, 3.524086177527] | 1.106721150472 | Y00 0.9999985083; min eig -1.2e-14; diag-row0 2.39e-7; edge 1.8e-7; eps 1e-6 |

All four `Lambda3(q_j)` are strictly below `H(q_j)` and below the theta-body ceiling `log theta(C7^3)=3.597785662740174`; the `Lambda3(q_j)` spread is 3.5241-3.5477. The bracket endpoints are the min/max of the dual objective and the `Y`-evaluation as described above (for j=1 and j=3 the raw lower evaluation exceeds the raw dual objective by 1.7e-4 and 2.0e-5 respectively, which is why the symmetric window is used).

**Aggregates (point SCS dual values):**

- `sum_j H(q_j)/3 = 6.127317106072299`; `D_Sh = 1.445185878948079`.
- `sum_j Lambda3(q_j) = 14.15962879920741`; `RHS = sum/3 = 4.71987626640247`.
- `log108 = 4.68213122712422`; **margin** `RHS - log108 = +0.03774503927825`.
- **Window on RHS:** `[14.159625507303865/3, 14.159816672471074/3] = [4.719875169101289, 4.719938890823691]`; window on margin **`[+0.037743941977069, +0.037807663699471]`**. The lower end exceeds zero (equivalently, exceeds `log108`) by ~0.03774 nats.
- Total theta-savings `S = (1/3) sum_j (H(q_j)-Lambda3(q_j)) = 1.40744083966983`; `D_Sh - S = +0.03774503927825` (same margin by construction).

**Verdict under W6-09 / W1-IT-03.** This is a genuine independent-code marginal test and it does **not** yield `RHS < log|C|`. No KILL; FI-4 remains open. The near-equality (about 0.8% of `log108`, or 0.0377 of a 1.445 Shearer defect) is the main numerical signal.

---

## 4. Reading, limits, and side diagnostics

- **Not a proof, not a corridor move.** FI-4 is theta-strength only in the sense of W1-IT-03; a pass on one finite code/cover gives no asymptotic theorem and no strict gap `Theta(C7) < vartheta(C7)`. No claim is made that `Theta = vartheta` either.
- **No n=3 tautology used as evidence.** The exact `Lambda3(q)=H(q)=log|C|` identity for a single block only applies when q is uniform on an independent set of `C7^3`; the n=4 triple marginals here have conflicting supports, so this test is non-vacuous. The W5_LAMBDA KKT candidates (`p33,p73,p85,p83`) are not used (they are not code laws).
- **CMI-charge allocation diagnostic (kills only that allocation).** For this code, the four-triple CMI sum is `sum_j (1/3) I(U_{B_j};U_{B_j^c}) = 2.477540572995239`, which is strictly greater than `D_Sh=1.445185878948079`. The gap is exactly `(1/3)(sum_i H(U_i)-log108)=1.0323546940471593`. Thus the particular symmetric charge inequality proposed in W1-IT-03 fails here (it is not a statement about FI-4).
- **Near-boundary caution.** The primal/dual SCS windows are numerical and un-certified; they are nevertheless well below the positive margin for j=0,2,3 (their windows are 2e-9, 3.3e-6, 2.0e-5 wide), and the wider j=1 window is still about 220x smaller than the margin itself (its contribution to the RHS window is 5.6e-5, about 670x smaller than the margin). A future exact-rational or dual-solver check could certify the window, but nothing in this run suggests a sign reversal.
- **Not run / follow-up.** The distinct second 108-word code in `research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json` and other n=4 independent sets were not tested; no claim is made about them. The next genuine stress tests would be those additional codes/covers and larger n. No corridor or admission claim.

---

## 5. Reproduction / files (wick CPU, `/tmp/w6fi4`)

- `prep.py` — decodes the 108-code, verifies all pairs, saves `q_omit0..3.npy` and `desc.json` (sha256s above). Command: `PYTHONDONTWRITEBYTECODE=1 ~/shannon/.venv/bin/python -B /tmp/w6fi4/prep.py`.
- `triple_scs.py` — W5_LAMBDA-identical sparse dual Λ3 SDP, taking `q_path tag eps`; writes `res_<tag>.json`, `Y_<tag>.npy`, `z_<tag>.npy`. Example: `OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 ~/shannon/.venv/bin/python -u /tmp/w6fi4/triple_scs.py /tmp/w6fi4/q_omit0.npy omit0 1e-6`.
- `diag.py` — support-conflict counts, Shearer defect, single-coordinate entropies and CMI diagnostic. `collect.py` — aggregate bracket calculation.
- Raw SCS JSONs: `res_omit0.json`, `res_omit1e5.json`, `res_omit2.json`, `res_omit3.json`; logs `log_omit*.txt`. Only `/tmp` and this report were written; no repository file beyond `WAVE6/W6_FI4.md`; no commit.

*End of W6_FI4. No corridor claim; no commit.*
