# c7-e-w3 — Phase 9: vertex/support/entropy and second-moment mechanisms for the entropy/collision floor

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-92`) |
| Phase-9 target | analytic vertex/support/entropy approach on `u1` face; new mechanisms for `H≥(17/16)L_n`, `q_x≤m_n^{1/16}`, or any `H≥L_n+c n`; handle nonlinear vertices `p1,p2` |
| Status | `partial` — no all-n proof. **Correction:** the proposed route "support lower bound `T≥7^{2n/3}` ⇒ `H≥log T`" has the wrong entropy direction; `H≤ln T` always, and a cap-defect example shows `T=49` + cap `p_x≤θ^{-3}` still allows `H≈3.607 < (2/3)·3ln7=3.89182`. **New positive mechanism:** the Paley–Zygmund/second-moment bound `q_x≤1−(nΛ)²/E_q[a²]` numerically suffices for the `(17/16)L_n` collision target at all 16 checked points (including S62/S65/p*/H), whereas the phase-1 bound `q_x≤1−Λ` fails at five of them; isolated sufficient lemma `E_q[a²]≤(nΛ)²/(1−m_n^{1/16})`. Vertex/box-character structure and the box-kernel identity are verified for `n=1,2,3`. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 0. Outcome in one screen

1. **Entropy direction correction (important).** For any distribution with support size `T`, `H(p)≤ln T` (maximum entropy is uniform); nonuniform vertices have strict inequality. A support **lower** bound `T≥7^{2n/3}` therefore gives an **upper** bound on entropy, not `H≥ln T`. Explicit: `p1` has support `T=5=5^1`, `H=1.527638 < ln5=1.609438`; `p2` has `T=21`, `H=2.846534 < ln21=3.044522`; `H` has `T=49`, `H=ln49=3.891820` (uniform equality only). So route (a) `T` lower bound ⇒ entropy floor is invalid as stated. Moreover even knowing `T=49` and the vertex cap `p_x≤m=θ^{-3}` does not force the floor: a support-49 distribution with 36 atoms at `m=θ^{-3}=.0273843`, one atom at `1−36m=.0141654`, and 12 atoms →0+ has `H≈3.607123 < 3.891820=(2/3)·3ln7` (cap-defect bound). Any support argument needs an additional **lower bound on weights / entropy per atom**, not just `T`.
2. **Vertex/box-character structure verified.** On `P_n=ker R_n∩Δ`, Fourier vanishes on `B^n\{0}`, `B={0,±1,±2}`, `|B|=5`. Vertices have support `T≤5^n` with independent box characters and unique positive solution. Single-coordinate box kernel `φ(x)=1+2cos(2πx/7)+2cos(4πx/7)` takes values `[5,1.8019377,−1.2469796,.4450419,.4450419,−1.2469796,1.8019377]`, and every face point satisfies `⟨p,K_B^{⊗n}p⟩=Σ_{k∈B^n}|\hat p(k)|²=1`; verified to `≤6e−15` on `p1,p2,H`. Since `K_B^{⊗n}` is PSD with max eigenvalue `5^n`, this identity gives only the **lower** norm bound `‖p‖²≥5^{-n}` (opposite direction; at n=3 `5^{-3}=.008` vs H `.020408`).
   - n=1: 7 vertices, all support `T=5=5^1`, entropy `1.527638`; max norm `.230851`.
   - n=2: known nonlinear vertex `p2` support `T=21<25`, nonuniform weights (`H=2.846534`); 80 random LP vertices had `T∈{23,24,25}`, `H∈[2.92677,3.07588]`, `max ‖p‖²=.060713<.074680`. Every sampled vertex exceeds the support floor `7^{4/3}=13.3905`, and `H>floor=2.594547`.
   - n=3: hyperplane vertex H support `T=49=7^{2}<5^3=125`, `H=H₂=ln49=3.891820` equal to the floor, `‖p‖²=1/49` equal to `7^{-2}`.
   All known vertices satisfy support floor, entropy floor and norm floor; but the support floor alone does not imply the entropy floor.
3. **New mechanism — second-moment/Paley–Zygmund bound (`02_pz_moment_test.py`).** Let `a=#{i:X_i~Y_i}` under `q`, `μ=E_q[a]=nΛ_n`, `E₂=E_q[a²]=Var_q(a)+μ²`. Since `a≥0` integer and `a≥1` on `{a≥1}`,
   ```
   q_x = Pr_q[a=0] <= 1 − μ²/E₂ = Var_q(a)/(Var_q(a)+μ²).
   ```
   The trivial `a²≤n a` gives `E₂≤nμ` and recovers `q_x≤1−Λ` (phase 1). The empirical PZ bound is strictly better when `E₂<nμ`.
   - Target for the `(17/16)L_n` route is `q_x≤m_n^{1/16}`. **The PZ bound passes this at all 16 tested window points** (phase-0 n=1/n=2/n=3 rows, plus exact S62/S65 and H at u1 and s=.6); the phase-1 `1−Λ` bound fails at five (`n=3 s=.56,.58,.6`, S62, S65). Examples: p* at .6 `PZ=.74713≤target .80051` (while `1−Λ=.87038` fails); S62 `PZ=.75880≤.80104` (`1−Λ=.83176` fails); S65 `PZ=.74845≤.80109`; H u1 `PZ=.74525=.79863` margin; H s=.6 `PZ=.69832≤.80188`; n=2 s=.6 `PZ=.77863≤.86219`.
   - **New sufficient second-moment lemma:** for every window global minimizer,
     ```
     E_q[a²] <= (nΛ_n)² / (1 − m_n(s)^{1/16})
     ```
     would imply `q_x≤m_n^{1/16}` ⇒ `H₂=L_n+ln(1/q_x)≥(17/16)L_n` ⇒ `H≥H₂≥(17/16)L_n` ⇒ `TRMI(1/16)`. This is a clean new analytic target in variables `(Λ_n,E_q[a²],m_n)`, distinct from the failed entropy-cap/vertex-count routes. It is **unproved** all-n; no counterexample among tested points.
   - PZ does **not** by itself prove the stronger `(2/3)n ln7` floor: PZ passes the strong target `q_x≤exp(L_n−(2/3)nln7)` at only 13/16 tested points (fails p*, S62, S65 as a bound), though the **actual** `q_x` passes there (H₂ margin in phase 8). So PZ is naturally a `(17/16)L_n`/`TRMI(1/16)` mechanism.
4. **Other mechanisms attempted and their obstructions.**
   - *Entropy concavity:* minimum entropy over `P_n` is at a vertex (exact, phase 8), so it suffices to bound entropy/norm at vertices. But vertices are nonuniform positive solutions of independent box-character systems; no lower bound on weights or entropy yet. `p1,p2` are nonlinear extreme points; linear Fourier-support polynomial theorem (phase 7/8) does not cover them (support `{0,3,4}` non-additive). The box-character kernel identity is PSD and gives only a lower norm bound.
   - *SOS/copositivity on face:* want `7^{-2n/3}(1^Tp)²−‖p‖²≥0` on `p∈V_A∩R_+`. Equivalently a copositivity/SOS certificate restricted to `V_A`; the `K_B` identity is one quadratic relation but does not upper-bound `‖p‖²`. No all-n SOS certificate found.
   - *Positive linear gap `H≥L_n+c n`:* equivalent (via `H₂`) to `q_x≤e^{-c n}`; all known candidates have `nΔ=H−L_n≥.2940346` at u1 H (`c≥.0980115`) and larger on other candidates, but no proof of a uniform positive c. The PZ lemma above would give `c` at least `lnθ/16` (for `(17/16)` gap) if the second-moment bound were proved.
   - *s>u1 global minimality:* `p_H` at `s=.6` is KKT non-global with `H=H₂=ln49` and `q_x=.69832`, `PZ=.69832≤.80188`; it satisfies the weak floors and PZ, so KKT/coverage alone does not separate global minimizers; a proof of the second-moment/entropy floor still needs global minimality beyond KKT (as in phase 8).
5. **Missing lemma / least falsifiers.**
   - **Missing analytic lemma (new preferred target):** prove `E_q[a²]≤(nΛ_n)²/(1−m_n^{1/16})` for all window global minimizers (or directly `q_x≤m_n^{1/16}`, `‖p‖²≤m_n^{17/16}`, `H₂≥(17/16)L_n`). A proof would give `TRMI(1/16)` ⇒ conditional `Θ≤3.3141480544<θ` via phase 7; any positive gap gives some `β>0`.
   - **Alternative:** prove `‖p‖²≤7^{-2n/3}` (equiv `H₂≥(2/3)nln7`) on `u1` face; support-count alone is invalid, and cap+`T=49` allows `H≈3.607<floor`, so a weight-sensitive vertex/character proof is needed.
   - **Least falsifiers:** face vertex or face point with `‖p‖²>7^{-2n/3}` or `H<(2/3)nln7`; certified-global window minimizer with `q_x>m_n^{1/16}` (or `E_q[a²]` above the PZ threshold), `H<(17/16)L_n`, or `Δ<β₀(I_q/n)`; exact crystal global minimizer in window. Known outside-window n=2 crystal `s=.7` violates all floors (`E₂` PZ test should fail? It is outside window; PZ value not targeted).
   - No unconditional Θ(C7) claim; corridor unchanged.

---

## 1. Vertex/support details (`01_face_vertex_structure.py` → `outputs/01_face_vertex_structure.json`)

- Box kernel `φ` values exactly `5, 1.8019377358, −1.2469796037, .4450418679, .4450418679, −1.2469796037, 1.8019377358`; identity `⟨p,K_B^{⊗n}p⟩=1` residuals: p1 `1.0+4e−16`, p2 `1.0−1.6e−15`, H `1.0−5.8e−15`.
- Support/entropy/norm:
  - `p1`: T=5, H=1.527638, lnT=1.609438, H−lnT=−.081800; min weight? (branch-A weights a,b,b,a,c with a,b < c=m; nonuniform), max norm `.230851`.
  - `p2`: T=21, H=2.846534, lnT=3.044522, H−lnT=−.197988; min weight `.007442`, max `.084430`; norm `.063173`.
  - `H`: T=49, H=3.891820=lnT; weights uniform; norm `.020408`.
  - n=2 80 LP vertices: support `23–25`, H `2.926770–3.075879`, `max ‖p‖²=.060713`; all above floor `2.594547` and below norm bound `.074680`.
- Cap-defect example: `n=3,T=49,m=θ^{-3}=.0273842934`, 36 atoms at `m`, remainder `.014165437` on one atom, 12 atoms→0: `H_min≈3.607123 <3.891820`.
- `K_B^{⊗n}` PSD max eigenvalue `5^n`; identity implies only `‖p‖²≥5^{-n}`. It gives no upper norm bound.

---

## 2. Paley–Zygmund second-moment details (`02_pz_moment_test.py` → `outputs/02_pz_moment_test.json`)

For all 16 window rows tested (`n=1,2,3` phase-0 candidates plus exact S62/S65 and H at u1 and s=.6):

- `PZ=1−μ²/E₂` with `μ=nΛ_n`, `E₂=Var_q(a)+μ²`.
- PZ≤`m_n^{1/16}`: **16/16 pass**; trivial `1−Λ≤m_n^{1/16}`: **11/16 pass**, failing `n3 s=.56,.58,.6`, S62, S65.
- Selected values:

| point | μ=nΛ | E₂ | q_x | PZ | 1−Λ | target `m^{1/16}` |
|---|---:|---:|---:|---:|---:|---:|
| p* n3 .6 | .3889 | .5980 | .70561 | .74713 | .87038 | .80051 |
| S62 n3 .6 | .5047 | 1.0561 | .70109 | .75880 | .83176 | .80104 |
| S65 n3 .6 | .5256 | 1.0982 | .68467 | .74845 | .82480 | .80109 |
| H n3 u1 | .7642 | 2.2927 | .74525 | .74525 | .74525 | .79863 |
| H n3 .6 | .9050 | 2.7151 | .69832 | .69832 | .69832 | .80188 |
| n2 .6 | .2998 | .4060 | .75330 | .77863 | .85010 | .86219 |

- Sufficient second-moment lemma to prove: `E₂ ≤ μ²/(1−m_n^{1/16})`. At the checked points actual `E₂` is below this threshold; equivalently `PZ≤target`. This lemma is **not proved**; `a²≤n a` only gives `E₂≤nμ` and recovers `1−Λ`.
- Strong target `q_x≤exp(L_n−(2/3)nln7)`: PZ passes 13/16, failing p*, S62, S65 (where the actual `q_x` still passes); so PZ is not a strong-floor proof.

---

## 3. Artifacts and reproduction

Under `runs/phase9/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_face_vertex_structure.py` → `outputs/01_face_vertex_structure.json` | φ values, box-kernel identity on p1,p2,H, support/entropy/norm for n1/n2/n3 vertices, 80 n=2 LP vertices, support-direction correction, cap-defect example |
| `scripts/02_pz_moment_test.py` → `outputs/02_pz_moment_test.json` | `μ,E₂,Var_q(a)` and PZ vs trivial bounds on 16 window points; new second-moment sufficient lemma statement |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `outputs/inequality_tests.json`, `outputs/n2_minimizers.json`, `scripts/entropy_lib.py`; prior exact `c1_exact_check.py` supports. No pycache, no network, no writes outside this dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Support lower bound `T≥7^{2n/3}` does not imply entropy floor; `H≤lnT` and p1,p2 strict; T=49+cap m allows H≈3.607<3.89182 | exact/direction correction + numeric example | §1; `01_face_vertex_structure.json` |
| Vertex characterization / box-character kernel φ and identity `Σ_{B^n}|hat p|²=1` on face; PSD kernel gives only `‖p‖²≥5^{-n}` | exact/numeric verification | §1; `01_face_vertex_structure.json` |
| Vertex support/entropy/norm data: p1 T5 H1.5276; p2 T21 H2.8465; H T49 H=3.89182; 80 n2 LP T23–25 H≥2.9268 norm≤.060713 | numeric | `01_face_vertex_structure.json` |
| Paley–Zygmund bound `q_x≤1−μ²/E₂`; passes `q_x≤m_n^{1/16}` at 16/16 tested window points while `q_x≤1−Λ` fails at 5 | proved bound + numeric test | §2; `02_pz_moment_test.json` |
| Sufficient lemma `E_q[a²]≤(nΛ)²/(1−m_n^{1/16})` would imply `q_x≤m_n^{1/16}`, `H₂≥(17/16)L_n`, `H≥(17/16)L_n`, `TRMI(1/16)` | conditional proof; lemma OPEN | §2 |
| All-n proof of any entropy floor / PZ second-moment bound / `H≥L_n+cn`; no certified counterexample | **OPEN** | §0; blocker |
| Any Θ(C7) corridor movement | none | — |
