# c7-e-w3 — Phase 5: TRMI(1/8) on the stationary and KKT classes

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-72`) |
| Phase-5 target | stationary class `W_s^{⊗n}p=m1` (classification, uniform exact bounds, `s=u1` face) and KKT class `(Wp)_x=m` on supp, `≥m` off supp; exact rational falsifiers or KKT-universal proof |
| Status | `partial` — stationary class fully classified: for `s∈(u1,1]` unique uniform stationary point and TRMI(1/8), RENYI(3/2), RENYI-LP **proved for all n**; at `s=u1` stationary = global-minimizer face `ker R_n∩Δ`, where TRMI reduces to an entropy/collision floor (open, no counterexample). KKT class: exhaustive exact n=1 search and extended n=2/n=3 scans find **no TRMI(1/8)/RENYI(3/2)/RENYI-LP counterexample** in the window; no KKT-universal proof. No Θ bound; EOH out of scope. |
| Corridor | unchanged. |

---

## 0. Outcome in one screen

1. **Stationary classification verified rigorously.** `W_s` has eigenvalues `1+2s cos(2πk/7)`: `k=0,1,2` are positive for all `s>0`; `k=3` gives `1−2s cos(π/7)`, zero exactly at `s=u1=1/(2cos(π/7))` and negative for `s>u1`. Hence for `s∈(u1,1]`, `W_s` is invertible (also at `s=1`), and `W_s^{⊗n}p=m1` has the unique solution `p≡7^{-n}`, `m=(1+2s)^n/7^n`.
2. **Uniform stationary point: TRMI(1/8), RENYI(3/2), RENYI-LP proved for all n and all `s∈[u1,1]`.**
   `Δ_n=ln(1+2s)` (independent of n); `q=q_1^{⊗n}`, `I_q/n=I_1(s)=(1/w)ln(7/w)+(2s/w)ln(7s/w)`, `w=1+2s`. Since `I_q≤H(p)=n ln7` and `8Δ_n≥8ln(1+2u1)=5.973186>ln7=1.945910>I_q/n`, TRMI holds with huge margin (ratio `Δ/(I_q/n)=.83941` at `s=u1`). RENYI(3/2): `D_{3/2}≤D_∞=ln(7/w)≤lnϑ=1.199262<5.973186≤8Δ_n`. RENYI-LP: `F_n≤1 ⇒B_LP≤L_n=n ln(7/w)`, and `8Δ_n≥L_n` iff `9ln(1+2s)≥ln7`; minimum at `s=u1` is `9ln(1+2u1)−ln7=4.774>0`.
3. **`s=u1` face.** `W_{u1}=ϑ^{-1}J+R` with `R⪰0`, `R1=0`; `R_n:=W_{u1}^{⊗n}−ϑ^{-n}J^{⊗n}⪰0`, `R_n1=0`. Any stationary `p` satisfies `R_np=(m−ϑ^{-n})1`; since `1∈ker R_n` and `R_n` is symmetric, solvability forces `m=ϑ^{-n}`, so `p∈ker R_n∩Δ`. Conversely every `p∈ker R_n∩Δ` satisfies `W_{u1}^{⊗n}p=ϑ^{-n}1`, hence **stationary points at u1 = `Argmin_n(u1)` = `ker R_n∩Δ`** (all are global minimisers). On this face, `I_q/n≤lnϑ`; therefore **`Δ_n≥lnϑ/8=0.14990774` would imply TRMI(1/8) at u1**, and by the phase-1 bound `Δ_n≥ln(1/q_x)/n` a sufficient collision bound is **`q_x≤ϑ^{-n/8}`**. Known face points satisfy it with room: n=1 vertex `q_x=.765887≤.860787`, `Δ=.328376`; n=2 phase-0 minimiser `q_x=.695342≤.740955`, `Δ=.224005`; n=3 `p_1⊗p_2` `q_x=.532553≤.637805`, `Δ=.258795` (all TRMI ratios `.309,.206,.240`, RENYI(3/2) ratios `2.44,1.63,1.89`, LP margins `+1.55,+1.38,+2.93`). No face counterexample found; the all-n entropy/collision floor is open (phase-0 numerical minimum entropy at u1 ≈.224 per coord, well above .1499).
4. **KKT class:** `(Wp)_x=m` on supp, `≥m` off supp. Exact n=1 exhaustive over all 127 supports: at `s=u1` 9 KKT (all second-order, min TRMI ratio `.30938`); at `s=.56,.58,.6,.7` 15 KKT each (7 second-order + 8 saddles), **0 TRMI/RENYI/LP violations** (min TRMI `.30974,.31065,.291527,.17844`; at s=.6 exact rational KKT verification for all 15 supports). At `s=1` 15 KKT, 14 violate TRMI (crystals etc; outside window). n=2/n=3 scans at `s=.6` gave 248 / 70 distinct first-order KKT points (all second-order local in these runs; no saddles found), **0 violations** of TRMI(1/8), RENYI(3/2), RENYI-LP; min TRMI ratios `.152143/.148446`, min RENYI ratios `1.199269/1.172293`, min LP margins `+.437236/+.569430`. Exact S62 (`s=.6,n=3`, strict-local KKT from phase 0, not reached by these starts) remains the closest point (`TRMI .127298`, `RENYI 1.004390`, LP margin `.011765`). So no KKT counterexample in the window was found, but no KKT-universal proof either; n=2/n=3 support search is not exhaustive.
5. **Exact missing statements.** (i) Stationary `s=u1` face: prove `Δ_n≥lnϑ/8` (or the collision bound `q_x≤ϑ^{-n/8}`, or directly TRMI) on `ker R_n∩Δ` for all n. (ii) KKT class: prove TRMI(1/8)/RENYI(3/2)/RENYI-LP for all KKT points in the window, or find an exact rational first-order KKT falsifier (n=1 none; n=2/n=3 not exhausted). A KKT-universal constant cannot exceed `.127298` (S62). Least falsifiers: certified-global (or exact rational KKT) window point with `8nΔ<I_q`; or an exact crystal global minimiser at `s∈(u1,3/5]`.

---

## 1. Stationary class details

### 1.1 Eigenvalues / invertibility

`W_s=I+sA(C7)` is circulant; eigenvalues `λ_k(s)=1+2s cos(2πk/7)`, `k=0,1,2,3` (multiplicities 1,2,2,2). Explicitly `2cos(2π/7)=1.2469796`, `2cos(4π/7)=−0.4450419`, `2cos(6π/7)=−1.8019377=−1/u1`.
- `λ_0=1+2s>0`.
- `λ_1=1+1.2469796s>0`.
- `λ_2=1−0.4450419s≥1−0.44504>0` for `s≤1`.
- `λ_3=1−1.8019377s`: zero iff `s=u1=0.5549581320873712`; negative for `s>u1`; at `s=1`, `λ_3=−0.801938`.
Thus `W_s` is invertible iff `s≠u1` (within `[u1,1]`): singular only at `u1`. For `s∈(u1,1]`, `W_s^{⊗n}p=m1 ⇒ p=m(W_s^{⊗n})^{-1}1`; since `1` is an eigenvector of `W_s` with eigenvalue `w=1+2s`, `(W_s^{⊗n})^{-1}1=w^{-n}1`; normalisation `Σp=1` gives `m=w^n/7^n`, `p_x=7^{-n}`. Unique.

### 1.2 Uniform stationary ratios (all n)

`p≡7^{-n}`, `m=w^n/7^n`; `H(p)=n ln7`; `nΔ_n=H+lnm=nln7+nlnw−nln7=nlnw`, so `Δ_n=lnw`, `L_n=nln(7/w)`.
`q=q_1^{⊗n}` with `q_1(x,y)=W_s(x,y)/(7w)`: diagonal `1/(7w)` (7 entries), adjacent `s/(7w)` (14 ordered entries). Then
```
I_1(s)=Σ q_1 ln(49 q_1) = (1/w) ln(7/w) + (2s/w) ln(7s/w),
I_q=n I_1(s),   TRMI ratio = Δ_n/(I_q/n) = ln(w)/I_1(s).
```
At `s=u1`: `w=1+2u1=7/ϑ=2.109916`, `Δ=.746648`, `I_1=.889492`, ratio `.83941`; at `s=1`: `w=3`, `Δ=1.098612`, `I_1=.847298`, ratio `1.296607` (script: uniform rows). Since `I_q=H(Y)−H(Y|X)≤H(Y)=n ln7`, `8Δ_n≥8ln(1+2u1)=5.973186>ln7=1.945910`; TRMI holds for all n. For RENYI(3/2): `D_{3/2}/n=D_{3/2}^{(1)}=2ln(((1+2s^{3/2})/7)/((w/7)^{3/2}))`; and `D_{3/2}≤D_∞=ln(max q_1/(1/49))=ln(7/w)≤ln(7/(1+2u1))=lnϑ=1.199262<5.973186`. For RENYI-LP: `q_x=Pr_q[X=Y]=w^{-n}`, `η=1−w^{-n}`, `Λ=2s/w`, `F_n≤1` (as a weighted average of `q_x` and numbers ≤1); hence `B_LP=L_n+2lnF_n≤nln(7/w)`, while `8nΔ_n=8nlnw≥nln(7/w)` iff `9lnw≥ln7`, whose minimum on `[u1,1]` at `u1` is `4.774>0`. Tensor exact values in `outputs/01_stationary_class.json` (`uniform_stationary.rows`).

### 1.3 The `s=u1` face

`W_{u1}=ϑ^{-1}J+R`, `R=W_{u1}−ϑ^{-1}J⪰0` (eigenvalues `{0,0,0,0.753020×2,1.692021×2}`; min eigen `0`, `R1=0`). `R_n=W_{u1}^{⊗n}−ϑ^{-n}J^{⊗n}=Σ_{terms with ≥1 R}J^{⊗...}R^{⊗...}J...⪰0`, `R_n1=0`. For `p∈Δ`:
`W_{u1}^{⊗n}p=m1 ⇒ ϑ^{-n}J^{⊗n}p+R_np=m1 ⇒ R_np=(m−ϑ^{-n})1`. Because `R_n` is symmetric and `R_n1=0`, `1^T R_np=0 ⇒ m=ϑ^{-n}`; then `R_np=0`, so `p∈ker R_n∩Δ`. Conversely `p∈ker R_n∩Δ ⇒ W^{⊗n}p=ϑ^{-n}1`, so `p` is stationary and `p^TW^{⊗n}p=ϑ^{-n}`; since `W^{⊗n}−ϑ^{-n}J^{⊗n}=R_n⪰0`, the minimum of `p^TW^{⊗n}p` over `Δ` is `ϑ^{-n}` (attained by uniform), so `ker R_n∩Δ=Argmin_n(u1)`. Thus **all stationary points at u1 are global minimizers** (and all global minimizers are stationary at u1).

On the face: `m=ϑ^{-n}`, `L_n=nlnϑ`, `nΔ=H(p)−nlnϑ`; `I_q/n=lnϑ−Λ_n ln(1/u1)≤lnϑ` (since `Λ_n≥0`, `ln(1/u1)>0`). So `Δ_n≥lnϑ/8=0.14990774 ⇒8nΔ≥nlnϑ≥I_q ⇒TRMI(1/8)`. Also by phase-1 `Δ_n≥ln(1/q_x)/n`, so `q_x≤ϑ^{-n/8}` is sufficient. Known face points from exact phase-0 data (`01_stationary_class.json`):

| face point | `Δ_n` | `I_q/n` | TRMI ratio | RENYI(3/2) ratio | LP margin | `q_x` | `ϑ^{-n/8}` |
|---|---:|---:|---:|---:|---:|---:|---:|
| n=1 Branch-A vertex | .328376 | 1.061401 | .309380 | 2.441163 | +1.550878 | .765887 | .860787 |
| n=2 phase-0 u1 minimiser | .224005 | 1.085002 | .206456 | 1.627585 | +1.381997 | .695342 | .740955 |
| n=3 `p_1⊗p_2` | .258795 | 1.077135 | .240263 | 1.894656 | +2.926309 | .532553 | .637805 |
| uniform (all n) | .746648 | .889492 | .839410 | 6.555740 | grows with n | `w^{-n}` | `ϑ^{-n/8}` |

All stationary/face points tested pass TRMI, RENYI(3/2), RENYI-LP with large margin. **No counterexample at s=u1.** All-n proof would follow from an entropy floor `Δ_n≥.149908` on `ker R_n∩Δ` (phase-0 numerical floor `.224` per coordinate is above it; unproved). The collision reformulation `q_x≤ϑ^{-n/8}` is a concrete sufficient target; also open.

---

## 2. KKT class

KKT point: `p∈Δ`, `m=p^TWp`, `(Wp)_x=m` for `x∈supp p`, `(Wp)_x≥m` otherwise. Consequences (used in all phases): `p_x≤m` on support (since `W_{xx}=1`), `|supp p|≥1/m`, `q` has marginals `p` and is reversible; at second-order KKT `K_T⪰0`; phase-1 universal `Δ≥−ln(1−Λ)/n≥Λ/n`, `Δ≥ln(1/q_x)/n`; phase-4 RENYI-LP. KKT alone gives no entropy lower bound beyond `−ln m` cap-defect; no KKT-universal proof of TRMI(1/8) was found.

### 2.1 Exhaustive n=1 (all 127 nonempty supports)

`02_kkt_class.py` solves `W_SS p=m1`, `Σp=1`, keeps the KKT-feasible solutions. Results (`02_kkt_class.json`):

| s | #KKT | #second-order | min TRMI ratio | min RENYI(3/2) ratio | min LP margin | violations TRMI/RENYI/LP |
|---:|---:|---:|---:|---:|---:|---|
| u1 | 9 | 9 | .309380 | 2.441163 | +1.550878 | 0/0/0 |
| .56 | 15 | 7 | .309736 | 2.445005 | +1.554631 | 0/0/0 |
| .58 | 15 | 7 | .31065 | 2.45611 | +1.565434 | 0/0/0 |
| .60 | 15 | 7 | .291527 | 2.31065 | +1.4229 | 0/0/0 |
| .70 | 15 | 7 | .17844 | 1.42242 | +0.4669 | 0/0/0 |
| 1.00 | 15 | 7 | 0 | 0 | −1.0986 | 14/14/14 |

At `s=.60=3/5`, exact rational Gaussian elimination on all supports yields **15 exact rational KKT points** (recorded in `n1_exact_rational_s3over5` with rational `p` and `m`), all satisfying TRMI(1/8), RENYI(3/2), RENYI-LP. At `s=1` crystals/KTT points violate TRMI as expected (Δ=0), outside the window. Thus **no n=1 KKT counterexample in `[u1,.6]`**; the smallest n=1 ratio is `.291527` at a saddle (negative tangent curvature), consistent with TRMI not being local-min-only at n=1.

### 2.2 n=2, n=3 first-order KKT scan at s=3/5

Using the phase-0 optimizer helpers (projected gradient + active-set polish, no second-order filter) with 260 n=2 starts and 70 n=3 starts (`02_kkt_class.py`):
- n=2: **248 distinct first-order KKT points**, all second-order local in this run (no saddles found); min TRMI ratio `.152143`, min RENYI(3/2) ratio `1.199269`, min LP margin `+.437236`; 0 violations.
- n=3: **70 distinct first-order KKT points**, all second-order local; min TRMI ratio `.148446`, min RENYI(3/2) ratio `1.172293`, min LP margin `+.569430`; 0 violations.
- The exact strict-local KKT points S62/S65 from phase 0 (not reached by these starts) remain the closest: S62 TRMI `.127298`, RENYI(3/2) `1.004390`, LP margin `+.011765`; S65 `.137190`, `1.081989`, `+.270233`.
So no exact rational or numerical KKT counterexample in the window was found; n=2/n=3 support search is **not exhaustive** (only n=1 is exhaustive). A KKT-universal constant would have to be `≤.127298`.

---

## 3. What is proved, what is open, least falsifiers

**Proved all-n.**
1. Stationary classification: for `s∈(u1,1]`, unique uniform stationary point; TRMI(1/8), RENYI(3/2), RENYI-LP hold for it all n (explicit bounds above).
2. At `s=u1`, stationary points = `ker R_n∩Δ = Argmin_n(u1)`; TRMI at u1 reduces to `Δ_n≥lnϑ/8` (or `q_x≤ϑ^{-n/8}` via phase-1 collision bound) on that face.
3. n=1 exhaustive KKT enumeration (including saddles) in the window: no TRMI/RENYI/LP violation; exact rational KKT data at s=3/5.

**Open.**
1. `s=u1` face entropy/collision floor for all n (`Δ_n≥.149908` or `q_x≤ϑ^{-n/8}`).
2. KKT-universal TRMI(1/8) (or RENYI(3/2)/LP) proof for all KKT points, or an exact rational first-order KKT counterexample at n≥2 (none found; n=2/3 scan not exhaustive).
3. All-n TRMI/RENYI-LP for global minimisers beyond stationary class (previous phases; unchanged).

**Least falsifiers.**
- A KKT point (exact rational data) in the window with `8nΔ<I_q`, or (weaker) with `8nΔ<B_LP`, or with `8nΔ<D_{3/2}`; at n=1 none exists (exhaustive), at n≥2 none found.
- On the `u1` face: a point in `ker R_n∩Δ` with `Δ_n<lnϑ/8` would refute the sufficient floor (not necessarily TRMI); a face point with `8nΔ<I_q` would refute TRMI.
- An exact crystal global minimiser at any `s∈(u1,3/5]` (outside-window n=2 crystals s=.7–.9 already violate TRMI/RENYI/LP).

---

## 4. Artifacts and reproduction

All paths under `runs/phase5/pod_e_entropy/members/c7-e-w3/`. Read-only inputs: phase-0 w1 `outputs/n2_minimizers.json` (u1 weights), phase-0 w1 `scripts/{entropy_lib,opt_lib}.py` (imported read-only by `02`), phase-0 w4 exact data.

| file | content |
|---|---|
| `scripts/01_stationary_class.py` → `outputs/01_stationary_class.json` | eigenvalues/invertibility; uniform stationary ratios all n; `s=u1` face proof and checks; TRMI/RENYI/LP values for uniform and face points; collision threshold |
| `scripts/02_kkt_class.py` → `outputs/02_kkt_class.json`, `outputs/02_run.log` | exhaustive n=1 KKT scan at s∈{u1,.56,.58,.6,.7,1} + exact rational n=1 s=3/5 KKT certificates; n=2/n=3 first-order KKT scans at s=3/5 (248/70 points) with TRMI/RENYI/LP ratios |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run from `scripts/` with the pinned interpreter:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_stationary_class.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_kkt_class.py
```
Uses Python 3.15, numpy/scipy; no pycache, no network, no writes outside this member dir.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `W_s` invertible for `s∈(u1,1]` (eigenvalues; only zero at `s=u1`); unique stationary point uniform `p=7^{-n}`, `m=(1+2s)^n/7^n` | exact | §1.1; `01_stationary_class.json` |
| Uniform stationary: `Δ_n=ln(1+2s)`, `I_q/n=I_1(s)`; TRMI all n (`8Δ≥5.973>ln7≥I_q/n`); RENYI(3/2) all n (`D_{3/2}≤lnϑ<8Δ`); RENYI-LP all n (`9ln(1+2s)≥ln7`) | exact all n | §1.2; `01_stationary_class.json` |
| `s=u1`: `R_n=W^{⊗n}−ϑ^{-n}J^{⊗n}⪰0`, `R_n1=0`; stationary ⇔ `p∈ker R_n∩Δ=Argmin_n(u1)` | exact | §1.3; numeric `R1` checks in `01_stationary_class.json` |
| `s=u1` face: `Δ_n≥lnϑ/8=.14990774` or `q_x≤ϑ^{-n/8}` suffices for TRMI; known face points satisfy (Δ .328,.224,.259; q_x .766,.695,.533 vs thresholds .861,.741,.638) | proof + numeric | §1.3; `01_stationary_class.json` |
| No stationary counterexample in window; `s=u1` face all-n entropy floor open | open/problem | §1.3 |
| n=1 exhaustive KKT (all supports): 9 KKT at u1, 15 at .56–1.0; 0 TRMI/RENYI/LP violations for s∈[u1,.7]; exact rational 15 KKT at s=3/5 | exact/numeric enumeration | §2.1; `02_kkt_class.json` |
| n=2/n=3 KKT scans at s=3/5: 248/70 distinct first-order KKT (all second-order local found), 0 TRMI/RENYI/LP violations; min ratios .152143/.148446, RENYI 1.199269/1.172293, LP margins +.437236/+.569430 | numeric (not exhaustive for n≥2) | §2.2; `02_kkt_class.json` |
| KKT-universal proof of TRMI(1/8); exact n≥2 first-order KKT falsifier | **OPEN** | §3 |
| Any Θ(C7) corridor movement | **none** | — |
