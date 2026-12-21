# c7-e-w3 — Phase 10: Fourier/vertex/derivative mechanisms for the u1-face collision floor

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-96`) |
| Phase-10 target | Fourier positivity/correlation, vertex/character and derivative/moment proof of `‖p‖²≤7^{-2n/3}` or entropy floor on `u1` face; extension to `s>u1` |
| Status | `partial` — no all-n proof; no counterexample. **New evidence/obstructions:** exact `a`-distribution (`a=#adjacent coords`) and derivative identities for candidates; H hyperplane is the two-point extremal `a∈{0,n}` and attains equality in both Paley–Zygmund and the trivial `a²≤na` bound (`PZ=qx=1−Λ`); p*/S62/S65 have interior `a` mass; random `n=3` face LP vertices (25) all have full support `T=125`, `H≈4.49–4.55>ln49`, `‖p‖²≈.0123–.0135<1/49`. Vertex/box-character and Fourier-energy mechanisms are restated with exact obstructions. No extension to `s>u1` obtained. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 0. Outcome

1. **No proof of `‖p‖²≤7^{-2n/3}` / `H₂≥(2/3)nln7` on the general `u1` face, and no proof of `H≥(17/16)L_n` at `s>u1`.** No certified counterexample found. The n=3 random vertex computation reinforces the conjecture: 25 generic LP vertices all have full support `T=125=5^3`, high entropy `4.493–4.548 > ln49=3.8918`, and norms `.0123–.0135 < 1/49=.020408`; the known sparse vertex H (`T=49`, equality) is special and not hit by generic random objectives.
2. **Exact `a`-distribution and derivative identities (new phase-10 checks).** For fixed `p`, `m_p(s)=pᵀW_s^{⊗n}p=Σ_{a=0}^n c_a s^a` with `c_a=Σ_{x,y:a(x,y)=a}p_xp_y≥0`. Under `q`, `w_a=c_a s^a/m_p(s)` is a probability on `{0,…,n}` with
   - `q_x=w_0=c_0/m_p(s)`,
   - `E_q[a]=s m_p'(s)/m_p(s)=nΛ_n`,
   - `E_q[a²]=E_q[a]+s² m_p''(s)/m_p(s)`.
   Verified to `≤1.4e−17` on p1, p2, H (u1 and .6), S62, S65, p*. The `a`-supports are:
   - p1 n1: `{0,1}` (binary) ⇒ PZ equality `PZ=qx=.765887`;
   - p2 n2: `{0,1,2}`, `w=(.695342,.221249,.083410)`, PZ `.72860 > qx .69534`;
   - **H n3 u1: `{0,3}`, `w=(.745251,0,0,.254749)`**, `PZ=qx=.745251=1−Λ`;
   - **H n3 s=.6: `{0,3}`, `w=(.698324,0,0,.301676)`**, `PZ=qx=.698324`;
   - S62: `w≈(.701091,.163008,.066001,.069900)`;
   - S65: `w≈(.684669,.181098,.058202,.076032)`;
   - p*: `w≈(.705607,.210024,.074272,.010098)`.
3. **Obstruction from the extremal H distribution.** For a random variable `a∈{0,…,n}` with mean `μ`, the maximum second moment is `nμ` (two-point at `0,n`); H at both `u1` and `.6` **realises** the two-point extremal `a∈{0,n}`. Hence:
   - the trivial bound `a²≤n a` gives `E₂≤nμ` and `PZ≥1−μ/n=1−Λ`; H has equality in both, so no universal bound stronger than `E₂≤nμ` can be proved from `a∈[0,n]` and the mean alone;
   - any proof of the PZ sufficient condition `E₂≤μ²/(1−m_n^{1/16})` must use additional structure that distinguishes H (equality in `a²≤na`, yet still passes the target numerically: at u1 `PZ=.74525≤.79863`, at .6 `.69832≤.80188`) from interior-`a` points such as p*, S62, S65 where `E₂<nμ` is essential (trivial `1−Λ` fails their targets);
   - at `u1`, H is a global minimizer, so this is not a KKT-only issue.
4. **Fourier positivity / box-character energy.** On `P_n`, `\hat p(0)=1`, `\hat p|_{B^n\setminus\{0\}}=0`, `B={0,±1,±2}`, `|B|=5`. With `φ(x)=1+2cos(2πx/7)+2cos(4πx/7)=[5,1.8019377,−1.2469796,.4450419,.4450419,−1.2469796,1.8019377]`, the box kernel `K_B^{⊗n}(x,y)=∏φ(x_i−y_i)` satisfies `⟨p,K_B^{⊗n}p⟩=Σ_{k∈B^n}|\hat p(k)|²=1`. `K_B^{⊗n}` is PSD with eigenvalues `5^n` on `U^{⊗n}` and 0 on its complement (`U^{⊗n}` dim `5^n`); this gives only `‖p‖²≥5^{-n}` (verified `≥.008` at n3 vs H `.020408`), not an upper bound. No zero-moment combination/higher Fourier energy identity producing an upper bound was found.
5. **Vertex/character structure.** Vertices have `T≤5^n`, independent box-character columns and unique positive solution; nonlinear `p1,p2` exist; linear Fourier-support polynomial theorem is not applicable to `p1` (Fourier support `{0,3,4}` non-additive). n=3 random LP vertex sample: 25/25 support `T=125`, `H∈[4.492678,4.547828]`, `‖p‖²∈[.012335,.013481]`; all pass norm/entropy floors. No low-support vertex `<49` was found. A support lower bound alone is still not an entropy proof (`H≤lnT`; see Phase 9 correction).
6. **Moments/derivative route status.** The polynomial `m_p(s)=Σc_a s^a` is absolutely monotone with nonnegative coefficients, and its log is convex in `t=ln s`; but for a global minimizer only the value/tangent of the envelope `m_n(s)` is controlled, and `m_n(s)=min_p m_p(s)` need not retain log-convexity/absolute monotonicity across minimizer switches. Coefficient positivity yields the trivial moment bound only (`a²≤na`); no upper bound on `E₂` or `c_0=qx m` follows without extra global-minimality information. `H` shows the two-point extremal for the moment problem.

---

## 1. Detailed obstruction: why the vertex/entropy and Fourier-energy routes fail as stated

- **Support/entropy:** Entropy is concave, so its minimum over `P_n` is at a vertex. But a support lower bound `T≥7^{2n/3}` only gives `H≤ln T`; p1 (`T=5, H=1.527638<ln5=1.609438`) and p2 (`T=21, H=2.846534<ln21=3.044522`) are strict nonuniform examples. Even `T=49` plus cap `p_x≤θ^{-3}` allows entropy `3.607123<3.891820` (36 atoms at cap, one remainder, 12 atoms→0; phase 9). Hence support or cap counting alone cannot prove the floor.
- **Box-kernel PSD:** `K_B^{⊗n}` is the orthogonal projection onto `U^{⊗n}` (dimension `5^n`); `⟨p,K_B^{⊗n}p⟩=1` for every face p. It gives `1≤5^n‖p‖²`, i.e. a lower norm bound. For an upper norm bound one needs nonnegativity/face structure beyond this quadratic identity; the naive degree-2 PSD/SOS defect on `ker A` has the wrong sign (`−‖v‖²<0`, phase-9 brief).
- **Character/Vandermonde:** At a vertex `M_T p=e_0` with `M_T` the `5^n×T` box-character submatrix of full column rank and `p>0`. This characterises vertices but gives no lower bound on entropy of the positive solution; no determinant lower bound on weights was obtained. Generic n=3 LP vertices have full support125 and high entropy, while H has support49 and equality; both satisfy the floors.
- **Non-MTP2 correlations:** `K_T⪰0` (SOSC association) is the only general correlation inequality available (W is MTP2 in no vertex order, phase 2); it yields e.g. quadratic association for functions of X,Y, but no entropy/collision upper bound. Tried second-moment `E₂` and box-character moments; no new inequality beyond the trivial mean bound.
- **s>u1:** H at `s=.6` is KKT non-global with `H=H₂=ln49` equality and `a`-support `{0,3}`; it satisfies the weak floors and PZ bound. Thus any proof at `s>u1` must use global minimality beyond KKT/coverage; the a-distribution extremality does not by itself separate global from KKT.

---

## 2. Quantitative tables

### 2.1 `a`-distribution and PZ (`01_derivative_moment_checks.py` → `outputs/01_derivative_moment_checks.json`)

| point | a-support | `E_q[a]` | `E_q[a²]` | `Var` | `q_x` | PZ | `PZ−q_x` |
|---|---|---:|---:|---:|---:|---:|---:|
| p1 n1 | {0,1} | .2341 | .2341 | .1793 | .765887 | .765887 | 0 (equality) |
| p2 n2 | {0,1,2} | .3881 | .5549 | .4043 | .695342 | .72860 | +.03326 |
| H n3 u1 | {0,3} | .7642 | 2.2927 | 1.7085 | .745251 | .745251 | 0 (equality) |
| H n3 s=.6 | {0,3} | .9050 | 2.7151 | 1.8960 | .698324 | .698324 | 0 (equality) |
| S62 | {0,1,2,3} | .5047 | 1.0561 | .8014 | .701091 | .75880 | +.05771 |
| S65 | {0,1,2,3} | .5256 | 1.0982 | .8219 | .684669 | .74845 | +.06378 |
| p* | {0,1,2,3} | .3889 | .5980 | .4468 | .705607 | .74713 | +.04152 |

For H, `w_0=1−Λ=qx` and `w_n=Λ`, so `E₂=nμ` and both `PZ` and `1−Λ` coincide with `q_x`. For p*, S62, S65, `E₂<nμ`, so PZ improves over `1−Λ`; this improvement is essential because `1−Λ` exceeds `m_n^{1/16}` at those points.

### 2.2 Random n=3 face LP vertices (`02_n3_vertex_sample.py` → `outputs/02_n3_vertex_sample.json`)

`P_3` kernel basis dim219; 25 random linear objectives solved by HiGHS; 25 distinct vertices, all support `T=125`, entropy `4.492678–4.547828`, `‖p‖²=.012335–.013481`, min weight `1e−5–1.5e−4`, max weight `.02297–.02539`. All satisfy `‖p‖²<.020408=1/49`, `H>3.891820=ln49`, and `H≤ln125`. The special H vertex (`T=49`, `H=ln49`, `‖p‖²=1/49`) was not hit by random objectives. This is evidence, not proof, for the general face floor.

---

## 3. Open / missing lemma / least falsifiers

**Primary open (strong floor):** for all `n≥1`, all `p∈ker R_n∩Δ`, `‖p‖²≤7^{-2n/3}` (equiv `H₂≥(2/3)nln7`; on face `q_x≤(θ/7^{2/3})^n`, collision form). Proved for n=1 (complete vertex enumeration) and linear Fourier-support subspace; nonlinear `p1,p2` and general vertices open. A support lower bound alone is not enough; a weight-sensitive vertex/character or SOS argument is needed.

**Primary open (weak gap / s>u1):** `H(p)≥(17/16)L_n`, equivalent via H₂ to `q_x≤m_n^{1/16}` (`E₂≤(nΛ)²/(1−m_n^{1/16})` would suffice by PZ), for all window global minimizers. H shows the PZ/mean bound cannot improve beyond `E₂≤nμ` from `a∈[0,n]` alone; extra global-minimality structure is needed.

**Least falsifiers.**
- Face vertex/point with `‖p‖²>7^{-2n/3}` (refutes H₂ floor) or `H<(2/3)nln7`/`Δ<δ₀` at u1.
- Certified-global window minimizer with `q_x>m_n^{1/16}`, `E₂>(nΛ)²/(1−m_n^{1/16})`, `H<(17/16)L_n`, or `Δ<β₀(I_q/n)`.
- Exact crystal global minimizer in the window. Known outside n=2 crystal s=.7 fails all (phase 8).
- Known constraints: H at u1 is a global-minimizer equality point for the strong H/H₂/norm floors and for the two-point moment extremal; it still satisfies the weak `(17/16)L_n` gap with room.

No unconditional Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts and reproduction

Under `runs/phase10/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_derivative_moment_checks.py` → `outputs/01_derivative_moment_checks.json` | a-distribution, `m_p(s)=Σc_a s^a` identity residuals, `E[a],E[a²],Var,qx,PZ` on p1,p2,H(u1,.6),S62,S65,p* |
| `scripts/02_n3_vertex_sample.py` → `outputs/02_n3_vertex_sample.json` | 25 random LP vertices of n=3 face: support, H, H₂, norms, min/max weights |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `outputs/n2_minimizers.json`, `scripts/entropy_lib.py`; prior exact `c1_exact_check.py`, `n2_minimizers.json`. No pycache, no network, no writes outside this member dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| a-distribution/derivative identities for candidates; H has a-support {0,3}, p1 {0,1}, p2 {0,1,2}, p*/S62/S65 {0,1,2,3} | exact/numeric | `01_derivative_moment_checks.json` |
| H saturates two-point moment extremal a∈{0,n}: E₂=nμ, PZ=1−Λ=qx at u1 (.745251) and .6 (.698324); universal E₂≤nμ cannot be improved from a∈[0,n] alone | exact | `01_derivative_moment_checks.json` |
| n=3 random face LP vertices: 25 distinct, all support125, H 4.492678–4.547828, norm² .012335–.013481 <1/49; no low-support<49 found | numeric (random LP) | `02_n3_vertex_sample.json` |
| Box-character identity/K_B PSD gives only ‖p‖²≥5^{-n}; support/entropy direction obstruction H≤lnT and cap example H_min≈3.607<3.891820 | exact/numeric | phase-9 outputs + §1 |
| All-n proof of general face norm/H floor, PZ second-moment condition, or s>u1 entropy gap; no certified counterexample | **OPEN** | §3 |
| Any Θ(C7) corridor movement | none | — |
