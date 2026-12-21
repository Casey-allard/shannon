# c7-e-w3 — Phase 6: boundary-KKT and `s=u1` face — COUNTEREXAMPLE FOUND

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-78`) |
| Phase-6 target | analytic boundary-KKT / `s=u1` face proof of TRMI(1/8), RENYI(3/2), RENYI-LP, or exact rational counterexample |
| **Status** | **TRMI(1/8), RENYI(3/2), RENYI-LP and the `s=u1` face entropy/collision floors are REFUTED on the closed window `[u1,3/5]`** by the exact hyperplane construction `H={x∈F7³:x0+2x1+3x2=0}`, `p=1/49` on H. At `s=u1` this is a **global minimizer**; at `s∈(u1,.6]` the same p is an exact first-order **KKT point** and still violates TRMI/RENYI/LP. Boundary-KKT TRMI is false for `s>u1` too. The only surviving target is TRMI/RENYI on the **global-minimizer class for the open-left window `s∈(u1,3/5]`** (plus non-crystallinity), which is not refuted by this p. |
| Corridor | unchanged; no Θ(C7) bound claimed. EOH out of scope. |

---

## 0. Immediate corrections (read first)

1. **Correction to my phase-5 report/face expectation.** Phase 5 said "no face counterexample found; `s=u1` face reduces to the open floor `Δ_n≥lnϑ/8` or `q_x≤ϑ^{-n/8}`". That floor is **false**. The hyperplane point `p=1/49` on `H` lies in `ker R_3∩Δ`, is a global minimizer at `s=u1`, and has
   `Δ_3=.0980115451 < lnϑ/8=.1499077359`, `q_x=.7452506790 > ϑ^{-3/8}=.6378046665`,
   `H(p)=ln49=3.891820298 < (9/8)·3lnϑ=4.047508871`.
   Our phase-5/phase-6 sampled face points missed it; they are not the minimum. The earlier numerical min-entropy picture `≈.224` was a sampling artifact.
2. **KKT-universal TRMI is refuted for `s>u1` as well.** The same `p` is KKT for all tested `s∈[u1,.6]`; at `s=3/5` the KKT check is exact rational (`m=179/6125`, on-support `Wp=179/6125`, off-support `Wp=192/6125>m`). At `s=3/5` its TRMI ratio is `.11694495<1/8`, RENYI(3/2) ratio `.90317281<1`, RENYI-LP margin `−.307963<0`. So the phase-6 task "prove TRMI for all boundary-KKT points" is impossible; the correct remaining question is global minimizers for `s∈(u1,3/5]`.
3. **What still survives.** For `s>u1`, `p_H` is KKT but **not** a global minimizer: at `u1` its energy derivative is `.0377117245` while the face point `p_1⊗p_2` has smaller slope `.0307014267`, and at `s=.6` the global candidate `p*` has `m=.02843799 < m_H=.02922449`. All computed **global candidates** for `s∈(u1,3/5]` still pass TRMI/RENYI(3/2)/RENYI-LP (phase-4/5; p* TRMI `.145288`, RENYI `1.153203`, LP margin `+.515857`). Global TRMI on the open-left interval is not refuted; `RENYI-LP` remains the sharp unproved sufficient sublemma there.

---

## 1. The counterexample `H` (exact/numeric verification)

`H = {x∈F7³ : x0+2x1+3x2≡0 (mod 7)}`, `|H|=49`, `p_x=1/49` for `x∈H`, else 0. Script `scripts/03_h_counterexample.py` → `outputs/03_h_counterexample.json`. Independent of lead/w2/w5, we re-verified:
- `H` is a subgroup of `F7³`; its Fourier transform is supported on `H^⊥={0}∪{k(1,2,3):k=1..6}`. Every nonzero multiple `(k,2k,3k)` has at least one coordinate in `{3,4}` (k=1: (1,2,3); k=2:(2,4,6); k=3:(3,6,2); k=4:(4,1,5); k=5:(5,3,1); k=6:(6,5,4)); hence `p∈ker R_3`. At `s=u1`, `R_3=W_{u1}^{⊗3}−ϑ^{-3}J^{⊗3}⪰0` and `R_3 p=0`, so `p∈Argmin_3(u1)` is a **global minimizer**, `m=ϑ^{-3}=.0273842934`, `W_{u1}^{⊗3}p=ϑ^{-3}1` (max residual `1.4e−17`; exact field verification by lead).
- Stats at `s=u1` (`n=3`):

| quantity | value | required for TRMI/RENYI-LP |
|---|---:|---:|
| `H(p)` | `ln49=3.891820298` | `≥4.047508871` (failed) |
| `Δ_3` | `.0980115451` | `≥.1499077359` (failed) |
| `q_x` | `.7452506790` | `≤.6378046665` (failed) |
| `Λ_3` | `.2547493210` | — |
| `I_q` | `3.1477486157` | — |
| `nΔ/I_q` (TRMI ratio) | **`.09341109195`** | `≥.125` (refuted) |
| `D_{3/2}` | `3.2740858587` | `8nΔ=8(ln49−lnm)=2.352277`; ratio `8nΔ/D_{3/2}=.718453084<1` (RENYI refuted) |
| RENYI-LP `8nΔ−B_LP` | `−.921809` | `≥0` (refuted) |

(`D_{3/2}=3.27408586`, `8nΔ=8(ln49−lnm)=2.352277`; ratio `2.352277/3.274086=.71845308`.) So `TRMI(1/8)` fails by a large margin at the closed-window endpoint `s=u1`; `RENYI(3/2)` and `RENYI-LP` fail there too. This is a certified-global counterexample at `n=3,s=u1`.

### 1.1 Exact rational KKT counterexample at `s=3/5` (inside `(u1,3/5]`)

The same `p=1/49·1_H` remains KKT for `s>u1`. At `s=3/5`, using exact `Fraction` arithmetic for `W_{3/5}`:
- `m = p^T W_{3/5}^{⊗3}p = 179/6125 = .02922448979591837`.
- `(W_{3/5}^{⊗3}p)_x =179/6125` for **all** `x∈H` (on-support equality exact);
- `(W_{3/5}^{⊗3}p)_z =192/6125 > m` for **all** `z∉H` (off-support slack exact); only two distinct values on all 343 states.
Thus `p_H` is an **exact rational first-order KKT point** with support size 49 at `n=3,s=3/5`, inside the window. Its stats at `s=3/5`:

| quantity | value |
|---|---:|
| `m` | `.0292244898 =179/6125` |
| `H(p)=ln49` | `3.891820298` |
| `Δ_3` | `.11969069` |
| `Λ_3` | `.30167598` |
| `q_x` | `.698324` |
| `I_q` | `3.07043677` |
| TRMI ratio `3Δ/I_q` | **`.11694495 < .125`** (REFUTED) |
| `D_{3/2}` | `3.18053922` |
| RENYI(3/2) ratio `8·3Δ/D` | **`.90317281 <1`** (REFUTED) |
| RENYI-LP margin | **`−.307963 <0`** (REFUTED) |

Along the grid: `s=u1` ratio `.093411`; `.56 .095906`; `.58 .106154`; `.60 .116945`; RENYI(3/2) ratio `.718453,.737922,.818171,.903173`; LP margin `−.921809,−.855265,−.585757,−.307963`; KKT check holds at every tested s (on-support range `0/3.5e−18`, off/min `1.000000,1.008573,1.041495,1.072626`). Hence **boundary-KKT TRMI(1/8), RENYI(3/2), RENYI-LP are refuted for all tested `s∈[u1,.6]`**, including exact rational `s=3/5`.

Why `p_H` is not a global minimizer for `s>u1`: `m_{p_H}(s)` derivative at `u1` is `.0377117245`, while face point `p_1⊗p_2` has slope `.0307014267` (and at `s=.6`, global candidate `p*` has `m=.02843799<m_H=.02922449`). So `p_H` is a non-global boundary-KKT counterexample, not a refutation of global-minimizer TRMI for `s>u1`.

---

## 2. Boundary-KKT support identities and off-support coverage (proved; `scripts/01_kkt_coverage.py`)

For KKT `p` with support `S`, `W_SS p_S=m1_S`, `p_S>0`, `(Wp)_z≥m` for `z∉S`:
1. **Aggregate identity:** `(1+2s)^n = 1^TWp = m|S| + Σ_{z∉S}(Wp)_z`.
2. **Energy upper bound:** every off-support term `≥m` gives `m·7^n ≤(1+2s)^n`, i.e. **`m ≤ m_unif := ((1+2s)/7)^n`** (strict for boundary KKT; equality at full-support uniform stationary).
3. **Support lower bound:** `p_y≤m` on S (from `W_{yy}=1` and positivity) gives `1=Σ_S p_y≤|S|m`, so **`|S|≥1/m≥(7/(1+2s))^n`**.
4. **Weighted coverage necessity:** for `z∉S`, `m≤(Wp)_z=Σ_{y∈S}W_zy p_y≤m Σ_{y∈S}W_zy` (using `p_y≤m`), hence **`Σ_{y∈S}s^{a(z,y)}≥1`** for every `z∉S`; equivalently with `r_y=p_y/m∈(0,1]`, `Σ_{y∈S}W_zy r_y≥1`, while `W_SS r=1`. This is purely combinatorial and is what fails for a non-KKT support-stationary pair.
5. **Contrast — independent pair:** `S={0,2}` at `n=1,s=.6`: `W_SS=I_2`, `p=(1/2,1/2)`, `m=1/2`, `Δ=0`, `I_q=ln2`, TRMI ratio `0` (fails), RENYI(3/2) ratio `0`, LP margin negative; coverage `cov(3)=W_{3,2}=.6<1` and slack `(Wp)_3/m=.6<1`. Thus coverage/KKT excludes this trivial failure. But — decisively — **coverage is not sufficient**: `p_H` satisfies all identities/coverage/KKT at `s=3/5` and still fails TRMI (`ratio .116945`). So KKT+coverage alone cannot prove TRMI(1/8).

Numerical audits (`outputs/01_kkt_coverage.json`, `outputs/01_run.log`):
- n=1 exhaustive KKT: 9 at u1, 15 at .56–.6; all satisfy `m/m_unif≤1` (min `.976598`), support bound, coverage (`cov_min≥1.2`), 0 coverage/slack failures; min TRMI `.29153`. No n=1 counterexample.
- n=2/n=3 scans by projected-gradient/polish (which found only second-order local KKT, not saddles): n=2 248 points, min TRMI `.152143`, min `m/m_unif=.944131`, min coverage `1.2`, min normalized slack `1.00320`, 0 failures; n=3 70 points, min TRMI `.148446`, min `m/m_unif=.922412`, min coverage `1.176`, min normalized slack `1.00001`, 0 failures. Selected binding points at `s=.6`: n1 Branch-A `m/m_unif=.976598`, cov `1.2`, TRMI `.310747`; n2 S20 `m/m_unif=.944131`, cov `1.44`, TRMI `.163601`; n3 p* `m/m_unif=.916062`, cov `1.176`, TRMI `.145288`; S62 `m/m_unif=.925669`, cov `1.2`, normslack `1.001233`, TRMI `.127298`; S65 `m/m_unif=.926611`, cov `1.2`, TRMI `.137190`.
- The H counterexample has support49, smaller than the local-minimum supports found (n=3 scan supports 69–101), and is missed by local descent; the n=2/n=3 scans are therefore **not** exhaustive and their 0 violations do not contradict the refutation. H at s=.6 ratio `.116945` is lower than S62 `.127298`.

---

## 3. `s=u1` face — structure and refutation of the entropy/collision floors

`W_{u1}=ϑ^{-1}J+R`, `R⪰0`, `R1=0`; `R_n=W_{u1}^{⊗n}−ϑ^{-n}J^{⊗n}=Σ_{terms with ≥1 R}J⊗...R...J⪰0`, `R_n1=0`; `ker R_n∩Δ=Argmin_n(u1)` (phase 5 proof, unchanged). Fourier characterization: `p∈ker R_n` iff `\hat p` is supported on `{0}` plus all modes with at least one coordinate frequency `±3` (i.e. `3` or `4`); `H^⊥` is exactly such a set, giving the counterexample. (Script `02_face_search.py` checks Fourier-forbidden coefficients `≤1e-17`, `R_n p` residual `≤4e-16`, and samples face points/vertices; known `p1,p2,p3` and 300 random n=2/80 random n=3/n=2 300 LP vertices all had `Δ≥.224/.253` and `q_x≤.6953`, but H has `Δ=.098012`, `q_x=.74525` — the sampled minima were not global and the earlier entropy-floor picture is false.)

At `s=u1` the closed window includes the exact global counterexample `H`; so **TRMI(1/8) on `[u1,3/5]` is false**, and every claimed sufficient bound `Δ≥lnϑ/8`, `H≥(9/8)nlnϑ`, `q_x≤ϑ^{-n/8}`, RENYI(3/2), RENYI-LP fails there. No rescue at `u1` by face structure is possible.

---

## 4. What remains open / least falsifiers

**Open (only surviving window target).** Prove TRMI(1/8) (or RENYI(3/2), or the sharp RENYI-LP sufficient lemma) for **global minimizers** on the **open-left window `s∈(u1,3/5]`**, with no crystal minimizers; equivalently prove RENYI-LP `8nΔ_n≥L_n+2lnF_n` there. All computed global candidates in `(u1,3/5]` pass with margin (n=3 p* at `s=.6`: TRMI `.145288`, RENYI(3/2) `1.153203`, LP margin `+.515857`; phase-4 grid s=.56–.60 ratios `.234327,.192130,.164061,.154905,.145288`). The left endpoint `u1` itself must be **excluded or the TRMI constant lowered to ≤`.09341109195`** (at `u1`; on the open interval the infimum of global ratios is unknown and could jump: `p_H` is not the global minimizer for `s>u1`).

**What is now refuted.**
- Closed-window TRMI/RENYI(3/2)/RENYI-LP at `s=u1`, `n=3` (global counterexample H).
- KKT-universal TRMI/RENYI(3/2)/RENYI-LP for all tested `s∈[u1,3/5]` (exact rational KKT counterexample at `s=3/5`).
- `s=u1` face floors `Δ≥lnϑ/8`, `H≥(9/8)nlnϑ`, `q_x≤ϑ^{-n/8}` (H violates all).
- "Off-support coverage/KKT identities imply TRMI" (H satisfies them and fails; independent pair shows coverage is necessary to rule out trivial support-stationary failures).

**Least falsifiers for the surviving global-open-interval claim.**
- A certified-global minimizer at `n≥3`, `s∈(u1,3/5]`, with `8nΔ<I_q`, or `<D_{3/2}`, or `<B_LP`.
- An exact crystal global minimizer at any `s∈(u1,3/5]`.
- Or a proof of RENYI-LP / a new entropy lower bound exploiting global minimality (not merely KKT/coverage) on `(u1,3/5]`.

---

## 5. Artifacts and reproduction

Under `runs/phase6/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_kkt_coverage.py` → `outputs/01_kkt_coverage.json`, `outputs/01_run.log` | KKT identities `m≤m_unif`, `|S|≥(7/(1+2s))^n`, coverage necessity; independent-pair contrast; n=1 exhaustive and n=2/n=3 local-KKT coverage/ratios |
| `scripts/02_face_search.py` → `outputs/02_face_search.json`, `outputs/02_run.log` | `s=u1` Fourier/kernel checks; known face points; random face samples; n=2 LP vertices (sampling only; superseded by H) |
| `scripts/03_h_counterexample.py` → `outputs/03_h_counterexample.json`, `outputs/03_run.log` | exact H construction; global stats at u1; exact rational KKT certificate at s=3/5; grid s∈[u1,.6]; derivative slopes; thresholds |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only prior-phase inputs: phase-0 w1 `n2_minimizers.json`, `scripts/{entropy_lib,opt_lib}.py`, `c1_exact_check.py` (not needed by 03). No pycache, no network, no writes outside this member directory. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 6. Status ledger (phase 6)

| Claim | Status | Evidence |
|---|---|---|
| H at n=3, s=u1 is a global minimizer with Δ=.0980115, q_x=.745251, TRMI ratio .0934111, RENYI ratio .7184531, LP margin −.921809 | exact/numeric verified | `03_h_counterexample.json`; lead/w2/w5 exact field verification |
| H at s=3/5 is an exact rational first-order KKT point (m=179/6125, on-support Wp=m, off-support 192/6125>m), TRMI .11694495, RENYI .90317281, LP margin −.307963 | exact rational | `03_h_counterexample.json` exact_rational_s3over5 |
| KKT identities m≤m_unif, |S|≥(7/(1+2s))^n, coverage Σ_{S}s^{a}≥1; independent pair fails coverage/TRMI; coverage not sufficient (H) | proved all n + audits | §2; `01_kkt_coverage.json` |
| n=1 exhaustive KKT in window: no counterexample; n=2/n=3 local-KKT scans: no violations among 248/70 local minima | numeric/exact n1 | `01_kkt_coverage.json` |
| s=u1 face floors and stationary-face TRMI: **REFUTED** by H | refuted | `03_h_counterexample.json` |
| Closed-window TRMI(1/8); KKT-universal TRMI for s>u1 | **REFUTED** | H global at u1; H KKT at s=3/5 |
| Global-minimizer TRMI/RENYI/RENYI-LP on open-left `(u1,3/5]` | **OPEN** (all known global candidates pass) | §4 |
| Any Θ(C7) corridor movement | none | — |
