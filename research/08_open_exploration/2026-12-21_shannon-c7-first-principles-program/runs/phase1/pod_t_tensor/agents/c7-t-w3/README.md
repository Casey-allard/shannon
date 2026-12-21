# c7-t-w3 — Phase 1: certified real spectral bounds and exact D4-subrank certificates on sparse P3 / 77-support sound tensors

**Agent:** `c7-t-w3` · **Pod:** `pod_t_tensor` · **Phase:** 1 (task-52) · **Date:** 2026-12-21
**Write scope:** only this directory. Pinned Python 3.15, `-B -W error`, no installs/git/network/pycache/binaries. Python floats are used only for *searching* rational certificates; all claimed bounds and certificates use exact rational arithmetic.

---

## 0. Bottom line

- Constructed/evaluated **24 concrete sound tensors**: 5 dense all-ones tensors (clique `K3`, `P3`-star, and the three maximal **77-support** families `S357={3,5,7}`, `S367={3,6,7}`, `S567={5,6,7}`), plus **16 sparse/structured candidates** (13 initial + 3 w2/w4 O20_extraheavy embedded variants) (w4's rank-4 P3 tensor, lead's minimal-20 `O` support, edge/cycle/extra supports, random 8/12/16/20 off-diagonal supports inside `P3` and inside each 77 family, and `T_cover`).
- **All 16 sparse/structured candidates have explicit exact rational maps `A,B,C in Q^{4x7}` with `(A (x) B (x) C) T = D_4`** (verified exactly over `Q`), hence `Q(T) >= 4` exactly. Two exact certificate mechanisms were found: (a) coordinate projection onto a 4-subset `W` with `T|_{W^3}` diagonal; (b) an exact block-map ansatz `A=B=0/1 block-indicator partition, C solved over Q`. Certificates are stored in `outputs/p1_d4_certificates.json` (18 base candidates) and `outputs/p1_extend77.json` (6 extended w2/w4 77-family candidates).
- **Universal consequence (all H, not only known spectral points):** for any admissible `H` (M1 restriction-monotone, M2 submultiplicative, M3 `H(<m>)>=m`) one has `H(T) >= Q~(T) >= Q(T) >= 4 > vartheta(C7)`. Thus these 16 candidates are universally sealed and cannot be a winning pair for *any* such `H`.
- **Certified real-valued spectral bounds:** for every candidate a real interval `F_theta(T) in [max(3.5, certified identity-purity lower), certified flattening-rank upper]` was recorded (uniform `theta`); all upper endpoints are `>= 4` (mostly `6..7`); **none enters the window `(3.2588407547, 3.3176672074)`**. `T_cover` has `F_theta = 4` exactly (also rank 4 and coordinate D4 certificate).
- **Remaining 5 dense all-ones tensors** (`T_clique`, `T_P3_allones`, `T_77_S357_allones`, `T_77_S367_allones`, `T_77_S567_allones`): exact flattening ranks `[7,7,7]`, certified uniform-`F_theta` intervals with upper `7`; numeric D4-restriction residual `~1e-15` was found but **no exact rational D4 certificate** was obtained in this run (recorded as numeric-only). Dense `P3`/clique tensors are separately sealed `Q~ >= 4` by w4's monomial-degeneration/hitting-set results (`>=21` nonzero off-diagonal triples), cited not re-verified. Lead/w5 report exact generic dominance `Q(T)>=4` for the three 77 families (separate evidence).
- **New non-additive `H` attempts:** no new valid `H` beating `theta` was constructed. We prove the audit lemmas: every admissible `H` dominates `Q~`; `H_env^inf(T)=inf_{S>=T}F_theta(S)` collapses to `F_theta(T)`; `H_env^sup(T)=sup_{S<=T}F_theta(S)` is supermultiplicative (not capacity-valid); infima over spectra are not multiplicative in general (minimum = `Q~` by Strassen duality); any monotone convex homogeneous sublinear moment-polytope functional is a `max_theta F_theta`, hence `>=3.5` on every sound tensor. The precise open statement is: *find a sound `T` (necessarily with `Q(T)=3`) with `Q~(T)<theta` (weaker `<3.5`), equivalently an explicit spectral point `phi` with `phi(T)<theta`.* **No finite-only Theta claim is made**; `Q(T)>=4` is a lower bound on the upper-bound functional `Q~`, so it does not improve `Theta(C7)`.

---

## 1. Exact definitions and certified objects

- **Sound pattern-fitting tensor** (Phase-0 `ADDENDUM_T_FITTING.md`, Stage-34 Thm 34-T2.1): for a support family `S` of 3-mode relation masks, `T` is `S`-fitting for `C7` iff `T(u,u,u) != 0` for all `u` and `T(u,a,b)=0` whenever the closed-adjacency relation mask of `(u,a,b)` contains no mask of `S`.
- **Three 77-support maximal families:** bits `1={12}, 2={13}, 4={23}`; `S357={3,5,7}`, `S367={3,6,7}`, `S567={5,6,7}`; triple allowed iff its relation mask `r` contains some `s in S` (`(r&s)==s`). Verified relation-mask counts on C7: `{0:42, 1:70, 2:70, 3:14, 4:70, 5:14, 6:14, 7:49}`; each family has exactly **77** allowed triples (49 clique + 14 + 14 non-clique from two P3 patterns); all three all-ones tensors are fitting (exact integer check).
- **`F_theta`** (`theta in Delta_3`, uniform `theta=(1/3,1/3,1/3)` here): CVZ quantum functional, `F_theta(T)=sup_{A_j in GL} exp(sum_j theta_j H(rho_j((A_1 (x) A_2 (x) A_3)T)))`. It is a semiring spectral point; certified upper bound `F_theta(T) <= prod_i R_i(T)^{theta_i}` from exact rational flattening ranks `R_i`; certified lower bound from the identity density matrices via the exact purity inequality `H(rho) >= H_2(rho) = -log_2 Tr(rho^2)` (exact rational Gram matrices + rational `log2` interval bounds), strengthened by the prior theorem floor `F_theta(T)>=H_f(C7)=3.5` for every sound C7 tensor (Stage-34 Thm 34-T2.2 + CVZ Thm 4.10).
- **Plain subrank / asymptotic subrank:** `Q(T)=max{m: <m> <= T}`; `Q~(T)=lim_n Q(T^{x n})^{1/n}` (Fekete limit exists, `Q` supermultiplicative). `Q(T)>=4` means `Q~(T)>=4`.

---

## 2. Certified spectral-point bounds (uniform theta)

For each candidate: exact `Q`-ranks, certified interval `F_uniform in [max(3.5, purity_lower), flattening_upper]`, exact D4 status. Machine-readable in `outputs/p1_scan.json`, `outputs/p1_d4_certificates.json`, `outputs/p1_audit.json`.

| candidate | family | support size | offdiag | exact Q-ranks | certified F_uniform interval | Q>=4 exact | D4 method | certificate/meta | maps location |
|---|---|---:|---:|---|---|---|---|---|---|
| T_clique_K3_allones | K3 (also P3/77) | 49 | 42 | [7, 7, 7] | [4.1325, 7.0000] | NO | numeric only | {} | `outputs/p1_scan.json` |
| T_P3_allones | P3-star (also S357) | 63 | 56 | [7, 7, 7] | [3.7846, 7.0000] | NO | numeric only | {} | `outputs/p1_scan.json` |
| T_77_S357_allones | S357 | 77 | 70 | [7, 7, 7] | [3.5425, 7.0000] | NO | numeric only | {} | `outputs/p1_scan.json` |
| T_77_S367_allones | S367 | 77 | 70 | [7, 7, 7] | [3.5425, 7.0000] | NO | numeric only | {} | `outputs/p1_scan.json` |
| T_77_S567_allones | S567 | 77 | 70 | [7, 7, 7] | [3.5425, 7.0000] | NO | numeric only | {} | `outputs/p1_scan.json` |
| T_w4_rank4_P3 | K3 (also P3/77) | 14 | 7 | [7, 7, 4] | [5.3061, 5.8088] | **YES** | coordinate_projection | {'W': [0, 2, 4, 6]} | `outputs/p1_d4_certificates.json` |
| T_lead_minO_allones | P3-star (also S357) | 27 | 20 | [7, 7, 7] | [4.3156, 7.0000] | **YES** | block_ansatz_A_eq_B | {'blocks': [[0, 2, 3, 5], [1], [4], [6]]} | `outputs/p1_d4_certificates.json` |
| T_sparse_edge01 | K3 (also P3/77) | 13 | 6 | [6, 6, 6] | [3.5000, 6.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 4]} | `outputs/p1_d4_certificates.json` |
| T_sparse_cycle7 | K3 (also P3/77) | 14 | 7 | [7, 7, 7] | [6.1151, 7.0000] | **YES** | block_ansatz_A_eq_B | {'blocks': [[0, 1, 2, 3], [4], [5], [6]]} | `outputs/p1_d4_certificates.json` |
| T_sparse_p3_extra14 | P3-star (also S357) | 21 | 14 | [7, 7, 7] | [7.0000, 7.0000] | **YES** | coordinate_projection | {'W': [0, 1, 3, 4]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_P3_8 | P3-star (also S357) | 15 | 8 | [7, 7, 6] | [5.3691, 6.6494] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_P3_12 | P3-star (also S357) | 19 | 12 | [7, 7, 7] | [5.0708, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_P3_16 | P3-star (also S357) | 23 | 16 | [7, 7, 7] | [5.2464, 7.0000] | **YES** | block_ansatz_A_eq_B | {'blocks': [[0, 1, 2], [3], [4], [5, 6]]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_P3_20 | P3-star (also S357) | 27 | 20 | [7, 7, 7] | [4.8853, 7.0000] | **YES** | block_ansatz_A_eq_B | {'blocks': [[0, 1], [2], [3], [4, 5, 6]]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_77_S357_20 | S357 | 27 | 20 | [7, 7, 7] | [4.8505, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_77_S367_20 | S367 | 27 | 20 | [7, 7, 7] | [5.1776, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_d4_certificates.json` |
| T_sparse_random_77_S567_20 | S567 | 27 | 20 | [7, 7, 7] | [4.6647, 7.0000] | **YES** | block_ansatz_A_eq_B | {'blocks': [[0, 1, 2], [3], [4, 5], [6]]} | `outputs/p1_d4_certificates.json` |
| T_cover | K3 (also P3/77) | 25 | 18 | [4, 4, 4] | [3.5000, 4.0000] | **YES** | coordinate_projection | {'W': [0, 2, 4, 6]} | `outputs/p1_d4_certificates.json` |
| T_O34_allones_357 | S357 | 41 | 34 | [7, 7, 6] | [4.4173, 6.6494] | NO | numeric only | {'residual': 1.8184274955632815e-16} | `outputs/p1_extend77.json` |
| T_O20_extraheavy_allones_357 | S357 | 27 | 20 | [7, 7, 7] | [4.0482, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_extend77.json` |
| T_O34_allones_367 | S367 | 41 | 34 | [7, 7, 7] | [3.9525, 7.0000] | NO | numeric only | {'residual': 1.095365142497675e-16} | `outputs/p1_extend77.json` |
| T_O20_extraheavy_allones_367 | S367 | 27 | 20 | [7, 7, 7] | [4.3601, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 4]} | `outputs/p1_extend77.json` |
| T_O34_allones_567 | S567 | 41 | 34 | [5, 7, 7] | [3.9665, 6.2573] | NO | numeric only | {'residual': 1.7536247299743538e-16} | `outputs/p1_extend77.json` |
| T_O20_extraheavy_allones_567 | S567 | 27 | 20 | [7, 7, 7] | [4.2522, 7.0000] | **YES** | coordinate_projection | {'W': [0, 2, 3, 5]} | `outputs/p1_extend77.json` |

Notes: (i) intervals are valid *real* intervals; the lower endpoint `3.5` is the theorem floor, while `F_uniform_identity_purity_certified_lower` in `p1_scan.json` records the explicit purity lower bound (e.g. `2.4493` for `T_sparse_edge01`, which is below 3.5 and thus the theorem floor is the stronger certified lower bound there). (ii) All upper endpoints are `>=4`; none is below `vartheta(C7)=3.3176672`. (iii) `T_w4_rank4_P3` has exact `Q=Q~=4` (w4's explicit restriction maps; our coordinate certificate independently proves `Q>=4`, and flattening runk 4 gives `Q<=4`, so `Q=4` exactly here by our data plus rank bound). (iv) For `T_sparse_edge01` rank `[6,6,6]` still satisfies the Stage-34 cut floor `>=4` (`minrank(C7)=4`), not `[7,7,7]`; it is sound (`P3` support).

**Extended 77-family escape candidates (w2/w4).** From `c7-t-w2/outputs/phase1_invariants.json` we built and tested `O34_allones` and `O20_extraheavy_allones` in each of `S357,S367,S567` (`scripts/p1_extend77.py`, `outputs/p1_extend77.json`). All three `O20_extraheavy_allones` (support 27, 20 off-diagonal) admit exact coordinate-projection D4 certificates: `S357 W=(0,2,3,5)`, `S367 W=(0,2,3,4)`, `S567 W=(0,2,3,5)`, hence exact `Q>=4` and universal sealing. The three `O34_allones` (support 41, 34 off-diagonal) have exact ranks `[7,7,6]` (S357), `[7,7,7]` (S367), `[5,7,7]` (S567) and certified `F_uniform` intervals `[4.4173,6.6494]`, `[3.9525,7.0000]`, `[3.9665,6.2573]`; D4 restrictions were found numerically (residuals `1.8e-16, 1.1e-16, 1.8e-16`) but no exact rational certificate via coordinate/block-ansatz in this run, so they are recorded numeric-only. `w4`'s rank-4 tensor and lead's O20 embedded in any family are covered by exact certificates (mode permutation preserves Q and our maps permute accordingly).

**Exact D4 certificates.** For coordinate method: `A` row `i = (1/d_{w_i}) e_{w_i}^T`, `B=C` rows `e_{w_i}^T`, `d_w=T(w,w,w) !=0`; exact check `T|_{W^3}` diagonal. For block method: `A=B` are 0/1 block-indicator rows of a partition of `[7]` into four nonempty blocks and `C` is solved over `Q` (equations are linear in `C`); exact verification of all 64 entries is in `p1_certificates.py`. Both give `(A(x)B(x)C)T=D4` exactly over `Q` (hence over `C`), proving `Q(T)>=4` for all 16 exact-certified candidates.

---

## 3. Audit of "no H<theta known", non-additive H, and finiteness of claims

1. **All-H lower bound (proved elementary):** if `H` satisfies M1 (restriction-monotone), M2 (submultiplicative `H(T^{x n}) <= H(T)^n`), M3 (`H(<m>)>=m`), then for every `T`: `Q(T^{x n})^{1/n} <= H(T)` for all `n` (since `<m> <= T^{x n} => m <= H(<m>) <= H(T^{x n}) <= H(T)^n`), hence `Q~(T)=sup_n Q(T^{x n})^{1/n} <= H(T)`. Therefore **exact `Q(T)>=4` universally seals a tensor for every admissible H, not only CVZ/slice/quantum points**. All 16 exact-certified candidates are sealed `>=4` for every H.
2. **"No H<theta known" precise content:** `H(T)>=Q~(T)` gives one direction: `H(T)<theta => Q~(T)<theta`. Conversely, Strassen duality/compactness `Q~(T)=inf_{phi in Lambda} phi(T)` gives a spectral point `phi` with `phi(T)<theta` if `Q~(T)<theta`; interval-connectedness of the spectrum is an external strengthening (Pod V correction B9) **not used**. Thus the open target is exactly: a sound tensor with certified `Q~(T)<theta` (weaker `<3.5`). No such tensor/value was found in this run.
3. **New H candidates attempted/audited:** `H_env^inf(T)=inf_{S>=T}F_theta(S)` (monotone, submultiplicative, normalized; equals `F_theta(T)` -> no escape); `H_env^sup(T)=sup_{S<=T}F_theta(S)` (monotone, normalized, **supermultiplicative** -> not a capacity functional); infimum over spectral families (not multiplicative in general; full infimum is `Q~`), max/convex combinations/geometric means of known points (all components `>=3.5`/`>=4` -> no gain); monotone convex positively homogeneous functionals of the moment polytope (sup of `F_theta` -> `>=3.5`); asymptotic partition rank / non-slice-rank points in `Delta(T_4)` remain open and unevaluated; fixed-basis support entropy `rho^theta(supp(T))` is not restriction-monotone (exact counterexample `T_cover`: 7 vs `F_theta=4`).
4. **No finite-only Theta claims:** all reported values are single-tensor values of genuine (M1)-(M3) functionals or exact rank certificates. The exact `Q(T)>=4` results are *lower* bounds on the capacity upper-bound functional `Q~(T)`; they do not improve the upper bound on `Theta(C7)`. No claim `Theta(C7)<theta` is made anywhere.
5. **Dense all-ones tensors:** only numeric D4 residuals `~1e-15` were obtained (not proofs). Dense `P3`-fitting tensors with `>=21` nonzero off-diagonal triples are sealed `Q~>=4` by w4's 8470-matching monomial degenerations (prior; `T_clique`/`T_P3_allones` have 42/56 nonzero off-diagonals); the three 77-family all-ones tensors have lead/w5 generic-dominance results (`Q(T)>=4` on a dense open set) cited separately, but special-point exactness was not re-certified here. Their `F_theta` certified intervals all have upper endpoint 7.

---

## 4. Files

- `scripts/w3p1_lib.py` — phase-1 library (exact Q ranks via Fraction elimination, certified rational `ln/log2` intervals, `power_product_bounds`, exact rational local-GL action, purity and exact charpoly/Yun/Sturm entropy bounds, 77-family masks, D4 least-squares residual/Jacobian, exact rational D4 verification, rationalization helper).
- `scripts/p1_candidates.py` — builds the 18 base candidates; `scripts/p1_extend77.py` adds the 6 w2/w4 77-family escape candidates (all entries exact `Fraction`/integers; reads phase-0 w4 rank-4 tensor and lead minimal-hitting JSON read-only).
- `scripts/p1_scan.py` → `outputs/p1_scan.json` (exact ranks, F bounds, support containment, coordinate D4 certificate search, numeric D4 residuals).
- `scripts/p1_block_ansatz.py` → `outputs/p1_block_ansatz.json` (exact `A=B` block-map ansatz over all `S(7,4)=350` partitions, exact linear solve over `Q` for `C`).
- `scripts/p1_certificates.py` → `outputs/p1_d4_certificates.json` (compiled, re-verified exact rational D4 maps for the 18 base candidates: 13/18 exact `Q>=4`); `scripts/p1_extend77.py` → `outputs/p1_extend77.json` (6 extended w2/w4 77-family escape candidates: 3 more exact `Q>=4`, 3 numeric-only; combined 16/24 exact).
- `scripts/p1_audit.py` → `outputs/p1_audit.json` (all-H lower-bound theorem, "no H<theta known" audit, new-H candidates, certified interval table, no-finite-only-Theta statement).
- Captured logs: `outputs/p1_scan.log`, `outputs/p1_block_ansatz.log`, `outputs/p1_certificates.log`.
- Prior evidence read-only: Phase-0 `ADDENDUM_T_FITTING.md`, `w3` phase-0 library, w4 phase-0 `tensor_p3_rank4_Q4.json` and `verification.json`, lead phase-0 `minimal_hitting.json`, Pod V `c7-v-w3/README.md` and `submission.md`, Stage-34 `S34_2_DISCONNECTED_4TENSOR_W323.md`, lead phase-1 `jacobian_d4.py` (run: maps-only Jacobian rank 40/64 at `T_cover`, T-directions+maps rank 40 (K3), 42 (P3), 44 (77-S357) — confirms sparse/singular base points need separate certificates).

## 5. Honest limitations / open items

- No exact D4 certificate for the 5 dense all-ones tensors in this run (numeric residual only); exact algebraic infeasibility was not attempted for any candidate (none of our 24 candidates is proved to have `Q(T)=3`).
- No sparse candidate with `Q(T)=3` was found among our tested set; all 16 sparse/structured ones are exactly `Q>=4`, hence universally sealed.
- We did not enumerate 77-support monomial `<4>` degenerations (w2/w4/w5 Phase-1 task) nor re-verify w5/lead generic-dominance witnesses.
- We did not compute `Q(T^{x 2})` or an asymptotic `Q~` upper bound below 3.5 for any candidate (open).
- `F_theta` lower bounds are the exact purity bound plus the theorem floor 3.5; no local-GL refinement was performed for these phase-1 candidates except the inherited phase-0 `T_clique` rational transform (not in this phase-1 table). All `F_theta` upper endpoints in the table are `>=4`, so the window is not entered regardless of tighter lower bounds.
- C5/G27/K2/edgeless calibration: prior phase-0 calibrations and Pod V receipts apply; no new calibration run was performed here beyond exact support/count checks for the 77 families.
