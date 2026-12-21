# c7-e-w3 — Phase 7: analytic weak-TRMI via entropy / Fourier / polynomial method

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-84`) |
| Phase-7 target | prove any uniform `beta>0` on `[u1,3/5]` for global minimizers, or isolate a clean sufficient entropy/collision lemma; verify/extend the polynomial-method lemma for `ker R_n∩Δ` |
| Status | `partial` — no all-n proof of weak TRMI. **Proved:** polynomial-method entropy floor `H(p)≥(2/3)n ln7` for every distribution whose Fourier support lies in a **linear** subspace `K⊆A_allowed` (with `dim K≤n/3`), sharp at hyperplane blocks. **Isolated clean sufficient conjecture:** `‖p‖₂²≤7^{-2n/3}` (equivalently `H₂(p)=−ln‖p‖²≥(2/3)n ln7`, equivalently on the `u1` face `q_x≤(ϑ/7^{2/3})^n`) for all `p∈ker R_n∩Δ`; it implies the entropy floor `H≥(2/3)n ln7` for global minimizers on the window and hence `TRMI(β₀)` with `β₀=.0817265571>1/16`. Verified on all known candidates, sharp at `n=3` hyperplane H and `n=6` H⊗H direct sums; general nonlinear face proof remains open. |
| Corridor | unchanged; no Θ(C7) bound claimed. EOH out of scope. |

---

## 0. Summary

1. **Polynomial-method lemma verified and turned into an entropy theorem for linear Fourier support.** Let `A_allowed={k∈F7^n : k=0 or some k_i∈{3,4}}`. For a linear subspace `K⊆A_allowed` of dimension `k`, `g_i(x)=x_i²−2` vanishes iff `x_i∈{3,4}`; `P=∏_{i=1}^n g_i` has degree `2n`, vanishes on `K\{0}` and `P(0)=(−2)^n≠0`. On `K`, `P|_K=(−2)^n δ_0` with `δ_0(y)=∏_{j=1}^k(1−y_j^6)` of degree `6k`; comparing reduced polynomial degrees gives `6k≤2n`, i.e. **`dim K≤n/3`**.
   Consequently, if the Fourier support of a probability `p` is contained in a linear `K⊆A_allowed`, then `p` is constant on cosets of `K^⊥` (`|K^⊥|=7^{n−k}`): `p=Σ_C w_C Uniform_C` with `w_C≥0,Σw_C=1`, so
   `H(p)=H(w)+(n−k)ln7≥(n−k)ln7≥(2/3)n ln7`.
   Equality is attained by `k=n/3` direct sums of the hyperplane `H` blocks (`H^⊥=span(1,2,3)`, `k=1,n=3`; `H×H`, `k=2,n=6`).
2. **Cleanest sufficient lemma for weak TRMI — L2-face / H₂ floor conjecture.**
   For all `n≥1` and `p∈ker R_n∩Δ` (equivalently all `p` in the `u1` global face), conjecture
   ```
   ||p||_2^2 <= 7^{-2n/3}   <=>   H_2(p):=-ln||p||^2 >= (2/3)n ln7
   <=>   q_x = ||p||^2/m <= (vartheta/7^{2/3})^n   (on face m=theta^{-n}).
   ```
   Since `H(p)≥H_2(p)`, this implies the entropy floor `H(p)≥(2/3)n ln7` on the whole `u1` face and, by global minimality, on window global minimizers. Sharp: `n=3` H (uniform on 49-set) has `||p||²=1/49=7^{-2}`, `H=H₂=ln49=2ln7`; `n=6` `H×H` has equality. Verified numerically on all known points (table below; n=2 max sampled `||p||²=.06317` vs bound `.07468`, n=3 random face max `.01543` vs bound `.020408`, H exactly at bound; ascent from H finds no improvement).
3. **Quantitative shallow consequence (conditional on the floor).** For any global minimizer on `[u1,3/5]`, phase-1 gives `m_n(s)≥θ^{-n}`, so `L_n=−lnm_n≤nlnθ`; if `H(p)≥(2/3)n ln7`, then
   ```
   Delta_n=(H-L_n)/n >= delta0 := (2/3)ln7 - ln theta = .098011545123484.
   ```
   Also `I_q/n = L_n/n − Λ_n ln(1/s) ≤ lnθ` (universal), hence
   ```
   Delta_n >= beta0 * (I_q/n),  beta0 = delta0/lnθ = .0817265570919272 > 1/16 = .0625
   ```
   (margin `+.01922656`). This is `TRMI(β₀)` for all global minimizers on the window. It automatically implies non-crystallinity on the window. Conditional on `TRMI(β₀)` the phase-1 integration formula would give `Θ(C7)<θ`; we did not carry out a new rigorous integral audit in this member report.
4. **Why the H-floor/L2 floor is sharp / consistent with the Phase-6 refutation.** H at `u1` has `H=H₂=ln49=(2/3)·3ln7`, `Δ=δ0`, `q_x=(θ/7^{2/3})^3=.7452506790` (equality in the collision form), `TRMI(1/8)` ratio `.09341109`; it **satisfies** the weak floor and `TRMI(β₀)` with margin (`.093411>.081727`), and it saturates the proposed L2/collision/H2/H floor. Direct sums of H-blocks (`n=6`, etc.) saturate all of them with the same ratio. So the Phase-6 counterexample caps strong `beta` at `.093411` but does **not** contradict the weak target `β₀≈.08173`.

---

## 1. Polynomial method: independent verification

Script `scripts/01_polynomial_linear_lemma.py` → `outputs/01_polynomial_linear_lemma.json`:
- `x²−2 mod7` zeros exactly `{3,4}`, `g(0)=−2`.
- Exhaustive RREF enumeration of subspaces of `F7^n` contained in `A_allowed`:
  - `n=3`: 57 lines total, **8 allowed**; 57 two-dimensional subspaces total, **0 allowed** (max dim 1=n/3).
  - `n=4`: 400 lines total, **128 allowed**; 2850 two-dimensional subspaces total, **0 allowed** (max dim 1=⌊n/3⌋).
- `n=3`, `K=span(1,2,3)`: `P` degree 6, `P(0)=6`≡`−8` mod7, `P` zero on all 6 nonzero multiples, `δ₀` degree 6; equality `2n=6k=6`.
- `n=6`, `K=span((1,2,3,0,0,0),(0,0,0,1,2,3))`: `|K|=49`, all nonzero codewords in `A_allowed`; `P` degree 12, `P(0)=1`, zero on `K\{0}`, `δ₀` degree 12; equality `2n=6k=12`; `K^⊥` has size `7^4=2401` and `H=4ln7=(2/3)·6ln7`.
The proof (degree argument) is all-n; enumeration is an independent finite check.

**Limits of the linear-support theorem.** General face points need not have Fourier support in any allowed linear subspace. `p1` (n=1 vertex) has Fourier support `{0,±3}={0,3,4}`, which is not closed under addition (`3+3=6∉A`); its linear span is all of `F7`, not contained in `A_allowed`. Thus `p1,p2` are not covered by the linear-subspace argument, even though they satisfy the H₂/L2 floor with margin. Extending from linear Fourier support to arbitrary `p∈ker R_n∩Δ` is the missing analytic step.

---

## 2. Quantitative checks on all known candidates

`scripts/02_entropy_checks.py` → `outputs/02_entropy_checks.json`. Constants: `δ₀=.098011545123484`, `β₀=.0817265570919272`, floor `H≥H₂≥(2/3)nln7` with `(2/3)ln7=1.2972734327`, norm bound `7^{-2n/3}`, collision bound `(θ/7^{2/3})^n` with base `.9066384364`.

| point | n,s | H | H₂ | H−floor | H₂−floor | `q_x` | `q_x` bound | `Δ≥δ₀` | TRMI ratio |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| p1 n=1 vertex |1,u1|1.527638|1.465983|+.230364|+.168709|.765887|.906638|yes|.309380|
| p2 n=2 u1 min |2,u1|2.846534|2.761876|+.251987|+.167329|.695342|.821993|yes|.206456|
| p3=p1⊗p2 |3,u1|4.374172|4.227859|+.482352|+.336038|.532553|.745251|yes|.240263|
| uniform n=1,2,3 |n,u1|nln7|nln7|large|large|θ^{-n}|≤bound|yes|.839410|
| **H n=3** |3,u1|3.891820|3.891820|**.000000**|**.000000**|.7452507|.7452507|yes|.093411|
| **H×H n=6** |6,u1|7.783641|7.783641|**.000000**|**.000000**|.5553986|.5553986|yes|.093411|
| S20 |2,.6|2.735466|2.655683|+.140919|+.061136|.7533|.821993|yes|.163601|
| p* |3,.6|4.048400|3.908727|+.156580|+.016907|.70561|.745251|yes|.145288|
| S62 (local KKT) |3,.6|3.968633|3.904715|+.076813|+.012894|.70109|.745251|yes|.127298|
| S65 (local KKT) |3,.6|3.998575|3.927399|+.106755|+.035579|.68467|.745251|yes|.137190|
| n1 BranchA |1,.6|1.511664|1.442444|+.214391|+.145171|.765887|.906638|yes|.310747|
| n2 crystal |2,.7|2.302585|2.302585|−.291962|−.291962|1.0|.821993|no|0 (fails)|

Every known window candidate satisfies `H≥(2/3)nln7`, `H₂≥(2/3)nln7`, `‖p‖²≤7^{-2n/3}`, `q_x≤(θ/7^{2/3})^n`, and `Δ≥δ₀`; the outside-window crystal fails all, as it must. The equality points are exactly H at `n=3` and direct sums `H^{⊗m}` at `n=3m` (and products with?); these also saturate the proposed L2/collision/H2 bounds. Face sampling in Phase 6 found no point with larger `‖p‖²` than H at n=3 (ascent from H is stationary at H; random starts reach `.01543` vs H `.020408`).

---

## 3. What is proved, what is open, least falsifiers

**Proved.**
- Polynomial-method dimension bound `dim K≤n/3` for linear `K⊆A_allowed`; entropy floor `H(p)≥(n−dimK)ln7≥(2/3)nln7` for all distributions with Fourier support in such K (all n). Sharp at `n=3m` direct sums of H-blocks.
- Finite checks of the polynomial identities and exhaustive `n=3,4` subspace enumerations.
- Conditional chain: if `H(p)≥(2/3)nln7` for all window global minimizers, then `Δ≥δ₀=.0980115451` and `TRMI(β₀)` with `β₀=.0817265571>1/16`. (For all global minimizers `L_n≤nlnθ` by `m_n(s)≥θ^{-n}`.)
- All known candidates pass the proposed L2/H2/H entropy/collision floors; H and H×H saturate them; outside crystal fails.

**Open (cleanest missing lemmas).**
1. **L2-face / H₂ floor conjecture:** for all `n≥1` and all `p∈ker R_n∩Δ`, `‖p‖²≤7^{-2n/3}` (equiv. `H₂(p)≥(2/3)nln7`, or on the face `q_x≤(θ/7^{2/3})^n`). Then `H≥(2/3)nln7` on the u1 face. Linear Fourier support case is proved; general nonlinear face (e.g. p1,p2) is open.
2. **Global entropy floor:** `H(p)≥(2/3)nln7` for all window global minimizers at `s>u1` (or directly `H−L_n≥δ₀ n`, `Δ≥c>0`, or `TRMI(β₀)`). At `s>u1` global minimizers are not in the u1 face; a proof might use global minimality beyond KKT (H at `s=.6` is KKT and satisfies H floor equality, so H floor does not by itself fail; weak TRMI is not refuted by H).
3. A weaker but still positive `beta` would suffice; any uniform `beta>0` closes `Θ(C7)<θ` conditionally via phase-1 integration. `β₀=.08172656` is the clean constant from the `(2/3)nln7` floor.

**Least falsifiers.**
- A face point `p∈ker R_n∩Δ` with `‖p‖²>7^{-2n/3}` (refutes L2/H₂ conjecture; may still satisfy H floor), or with `H(p)<(2/3)nln7` / `Δ<δ₀` at `u1` (refutes entropy floor).
- A certified-global minimizer in `(u1,3/5]` with `H<(2/3)nln7` or `Δ<β₀(I_q/n)` or `8nΔ<β₀ I_q`; an exact crystal global minimizer in the window.
- Note: `TRMI(beta)` for `beta>.09341109195` is already refuted at u1 by H; `beta` in `(0,.08172656]` remains a live weak target compatible with all known points.

---

## 4. Artifacts and reproduction

Under `runs/phase7/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_polynomial_linear_lemma.py` → `outputs/01_polynomial_linear_lemma.json` | g_i zeros; RREF exhaustive lines/2D subspaces for n=3,4; polynomial P and δ₀ degree checks; n=3 hyperplane and n=6 direct-sum extremiser |
| `scripts/02_entropy_checks.py` → `outputs/02_entropy_checks.json` | constants δ₀,β₀; H,H₂,‖p‖²,qx,Δ,TRMI ratios for p1,p2,p3,uniform,H,H×H,S20,p*,S62,S65,n1 branch, crystal; floor checks |
| `scripts/03_face_collision_bound.py` → `outputs/03_face_collision_bound.json` | heuristic linear-oracle ascent for max `‖p‖²` on u1 face: n=2 max `.063173` vs bound `.074680`; n=3 max H `.020408` = bound `.020408` (H start stationary; random starts lower) |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run with pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-5 w3 `01_stationary_class.json`, phase-6 w3 `01_kkt_coverage.json`, `03_h_counterexample.json`. No pycache, no network, no writes outside this member directory. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `g_i=x_i²−2` vanishes iff `x_i∈{3,4}`; linear `K⊆A_allowed` ⇒ `dim K≤n/3` via degree `6k≤2n`; entropy `H(p)≥(n−k)ln7≥(2/3)nln7` if Fourier support `⊆K` | exact all-n (linear-support case) | §1; `01_polynomial_linear_lemma.json`; exhaustive n=3,4 subspace counts |
| Direct-sum hyperplanes n=3,6 attain `dim K=n/3` and `H=(2/3)nln7`; H at u1 saturates L2/collision/H2/H floors and weak TRMI(β₀) holds | exact/numeric | §1, §2; `02_entropy_checks.json` |
| `‖p‖²≤7^{-2n/3}` (H₂ floor) on all `p∈ker R_n∩Δ`; equivalently qx bound; implies H floor and `Δ≥δ₀` | **conjecture**, verified all known candidates; n=3 ascent max = H; general nonlinear face open | §2; `02_entropy_checks.json` |
| `TRMI(β₀)` with `β₀=.0817265571>1/16` follows from H floor/global minimality; all known window candidates pass (`min ratio .093411` at u1 H) | conditional proof + numeric | §0; `02_entropy_checks.json` |
| Full all-n proof of weak TRMI / H₂ floor / H floor | **OPEN** | §3 |
| More than `beta=.093411` at u1 / strong TRMI(1/8) | refuted (phase 6 H) | phase-6 `03_h_counterexample.json` |
| Any Θ(C7) corridor movement | none | — |
