# c7-e-w3 — Phase 27: hitting-plane Fourier theory; n=6 wildcard values; only `R_full` fails

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-149`) |
| Phase-27 target | theory of hitting-plane crystals: why `K⊂A_6` hitting `{3,4}` and `K∩D_6={0}` gives uniform `K^⊥` exact u1 minimizer; verify values; identify which bounds fail |
| Status | `partial` — **theory and values verified; two n6 hitting planes show different bound failures.** `K=span(v1,v2)` has 49 vectors, all 48 nonzero vectors hit `{3,4}` (hit-count hist 1:24,2:16,3:4,4:4); `K∩D6={0}` follows immediately from hitting; `p=uniform(K^⊥)` (`|K^⊥|=2401`) satisfies Fourier support `K`, `W^{⊗6}p=θ^{-6}1` (max residual 6.5e−19), energy `θ^{-6}`, KKT equality, hence exact u1 global minimizer. At this point **only `R_full` is negative** (`−.0653470008`); `R_J=.105648767`, `R2=.190253473`, `R_phi=.328820051`, `R_rep=.070871950` are positive; actual `H−L=.5880692707>0`. Corrected lead arithmetic: `H−L=ln2401−6lnθ=.58806927`, **not ≈4.47989**. `R_full` remains a valid lower bound (`≤H−L`) but fails as a uniform positive target; this is **not** a counterexample to `H−L` or to `R_J/R2/R_phi/R_rep`. `K^⊥` is not an independent-set crystal (12 nonzero `D6` codewords, `E[a]=2.012>0`); "crystal" here means uniform hitting-plane face minimizer, not code. **Second hitting plane K\*** (`v1=[4,2,1,4,3,0],v2=[4,3,1,1,0,2]`, w2/independently w5-verified) has **`R_J=−.02039812<0`**, while `R2=.03074711>0`, `R_phi=.32819458>0`, `R_full=.04817111>0`, `H−L=.58806927`; so `R_J` positivity is also refuted at a face point. Scan of 647 n6 hitting planes: min R_full=−.065347 (lead K), 96 planes R_full<0, min R_J=−.02039812 (K*), min R2=.02195543>0, min R_phi=.29684740>0; no R2/Rphi nonpositive counterexample found. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. K, K^⊥ and hitting/D6 verification (`scripts/01_hitting_theory.py` → `outputs/01_hitting_theory.json`)

`K={ (a+5b,a+3b,2a+2b,4a+b,6a+5b,4a+6b):a,b∈F7 }`, basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`, `|K|=49`, `K^⊥={y:v1·y=v2·y=0}`, `|K^⊥|=7^{6−2}=2401`.

- **Hitting:** every nonzero `k∈K` has at least one coordinate in `{3,4}`: 48/48; hit-count distribution (number of coords in{3,4}) `1:24, 2:16, 3:4, 4:4`. K weight distribution (number of nonzero coords): see JSON.
- **D6:** Pod V convention `D6={−1,0,1}^6` = residues `{0,1,6}^6`. Any nonzero `k∈K` has a coordinate 3 or4, which is not in `{0,1,6}`; hence **`K∩D6={0}`** immediately. Also `K∩{0,±1,±2}^6={0}` (coordinates `{0,1,2,5,6}` exclude 3,4). This is a direct corollary of hitting, not an independent condition.
- **K^⊥ not independent:** `K^⊥` contains **12 nonzero vectors in D6** (e.g. `(0,0,1,6,1,6),...`), so there exist `x≠y∈K^⊥` with `x−y∈{0,±1}^6`; `p` is not an independent-set code. Each row has 13 support neighbors and `E[a]=2.012>0`. The term "crystal" must mean exact u1 **face minimizer**, not code/crystal in the independence sense.

---

## 2. Why hitting gives the exact u1 minimizer (Fourier diagonalization)

Single `W1` has eigenvalues `λ_k=1+2u1 cos(2πk/7)`, `k∈F7`; `λ_k=0` iff `k=3,4`; `λ_0=7/θ`. On `V6`, `W^{⊗6}` has eigenvalues `∏_iλ_{k_i}`. For `p=uniform on K^⊥`, the Fourier transform `p̂` is supported exactly on the annihilator `K`: `p̂(k)=1` for `k=0` and `0` elsewhere? (normalized `p̂(k)=|K^⊥|^{-1}Σ_{x∈K^⊥}ω^{-k·x}=1_{k∈K}`). Every nonzero Fourier mode `k∈K` has a coordinate3/4, so `∏λ_{k_i}=0`; the constant mode contributes
`W^{⊗6}p=(7/θ)^6·(1/7^6)·1=θ^{-6}1`.
Thus `p∈P6` (`W^{⊗6}p=θ^{-6}1` for all vertices, KKT equality), energy `p^TW^{⊗6}p=θ^{-6}`, and it attains the DNN lower bound `m_n(u1)≥θ^{-n}` — an **exact u1 global minimizer**. Numerically `max|W^{⊗6}p−θ^{-6}1|=6.5e−19`.

**Role of `K∩D6={0}`:** hitting ⇒ every nonzero `k∈K` is outside `D6`; equivalently `p̂(k)=0` for all nonzero `k∈D6` (no low-frequency modes). This is an extra regularity/orthogonality property, **not needed** for `Wp=θ^{-6}1` or face membership (hitting alone suffices). It does not imply independence of `K^⊥` as noted.

**Construction/limits:** for any subspace `K≤F7^n` of dimension r with every nonzero vector hitting `{3,4}`, uniform `K^⊥` is an exact u1 face minimizer of support `7^{n−r}` and energy `θ^{-n}`. Conversely, for a uniform-subspace ansatz to lie in the u1 face, every nonzero Fourier mode in K must be killed by `W`, which requires exactly this hitting condition. H n3 is the r=1 analogue (`K=span(1,2,3)`, support49); the wildcard is r=2,n6,support2401. For n9 an r=3 hitting plane would give support7^6 if it exists (w4 search). This is a restricted linear-subspace family, not a classification of all u1 minimizers (p2, S62, S65, p* etc. are not uniform subspaces); hitting subspaces get rarer/smaller as r grows, and no claim is made about exhaustion.

---

## 3. Exact values at the wildcard point

Independent verification (`01_hitting_theory.py`; also matches Pod V w4 audit):

- `E[a]=**2.01228718898936**`, `Λ=.335381198164894`, `target=E[a]ln(1/u1)=**1.18496067764912**`.
- `C_full=**0.326405868418334**`, `R_full=−ln C_full−target=**−0.065347000818146**`.
- `R_J=**0.105648766899412**`; `R2=**0.190253473026168**`; `R_phi=**0.328820050559286**`; `R_rep=−ln E[∏C_i]−target=**0.070871949977227**`.
- `H(p)=ln2401=7.78364059622125`; `L_6=6lnθ=7.19557132548035`; **`H−L=0.588069270740905`**; `H(Y|X)=H−L+target=1.77302994839`.
- Sequential collision means `E C_i=[.4941442360,.8265849031,.7282974670,.9247949247,1,1]`; `E[−lnC_i]=[.7049278288,.2428191628,.3268074378,.1006597213,0,0]`; `Eφ(C_i)=[.7252597193,.2535851736,.4281821418,.1067536935,0,0]`. Last two levels are deterministic (`C=1`) but earlier levels carry all target (H-like structure).
- Lead arithmetic correction: `ln2401−6lnθ=.5880692707`, **not** `≈4.47989`.

**Which bounds fail:** only **`R_full`** is negative (`−.0653470008`). `R_J`, `R2`, `R_phi`, `R_rep` are all positive; actual `H−L=.58806927>0`. `R_full` is still a valid lower bound (`−.06535≤.58807`); a negative lower bound is not a contradiction and does not refute `H−L`, `R_J`, `R2`, or `R_phi`. This point kills only the strategy of proving a uniform positive `R_full≥c n`; it is a counterexample to that relaxation, not to the entropy gap. `R_full` uses the full-row collision and Jensen; here the within-row distribution yields `C_full=.3264` and `−ln C_full=1.1196<target=1.1850`, while sequential-conditioning bounds capture positive curvature/mixing. `R_J≤R2≤Rphi` all remain positive; no claim of uniform proof for them, and no counterexample to them at this point.

No invalid support-`E L` used; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 3b. Second n6 hitting plane `K*`: `R_J` also fails

w2 found and w5 independently reproduced the hitting plane `K*=span(v1*,v2*)` with `v1*=[4,2,1,4,3,0]`, `v2*=[4,3,1,1,0,2]`: `K*` size49, all 48 nonzero hit `{3,4}`, `K*∩D6={0}`, `K*^⊥` size2401, uniform `K*^⊥` is an exact u1 face minimizer (`Wp=θ^{-6}1`, energy `θ^{-6}`). Values:

| bound | `K` (lead wildcard) | `K*` (w2 negative-R_J) |
|---|---:|---:|
| `E[a]` | 2.012287189 | 1.770391558 |
| `C_full` | .3264058684 | .3359850894 |
| `R_full` | **−.0653470008 (negative)** | +.0481711111 |
| `R_J` | +.1056487669 | **−.0203981200 (negative)** |
| `R2` | +.1902534730 | +.0307471080 |
| `R_phi` | +.3288200506 | +.3281945785 |
| `H−L` | +.5880692707 | +.5880692707 |

Thus **`R_full` negativity** occurs at K; **`R_J` negativity** occurs at K*; at K* `R2`, `R_phi`, `R_full` stay positive and actual `H−L=.58806927>0`. w5 scan of 647 n6 hitting planes reports min `R2=.02195543>0` and min `R_phi=.29684740>0`, no nonpositive R2/Rphi found. So the current surviving positive lower-bound candidates at n6 are `R2` and `R_phi` (and actual entropy gap), while `R_full` and `R_J` are refuted as uniform positive targets. `R_rep=.07087195` at K (positive); K* not computed here. No claim R2/Rphi positivity is proved; only no counterexample found.


---

## 4. Artifacts

Under `runs/phase27/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_hitting_theory.py` → `outputs/01_hitting_theory.json`, `outputs/01_run.log` | exact K/K^⊥ enumeration, hitting/D6/box checks, Fourier eigenvalue zeros, W^{⊗6}p residual, E[a], C_full, R_full, R_J, R2, R_phi, R_rep, H−L, levels |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase27 brief; Pod V w4 audit values cross-checked. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| K size49, all48 nonzero hit {3,4}; K∩D6={0} and K∩{0,±1,±2}^6={0} immediate from hitting; K^⊥ size2401 not independent (12 nonzero D6 codewords, E[a]=2.012>0) | exact enumeration | `01_hitting_theory.json`; §1 |
| Hitting ⇒ Fourier support K killed by W^{⊗6}; constant mode gives Wp=θ^{-6}1; energy θ^{-6}; KKT equality; exact u1 global minimizer | proof+Fourier/numeric | §2 |
| Values: E[a]=2.012287189, C_full=.3264058684, R_full=−.0653470008, R_J=.105648767, R2=.190253473, Rphi=.328820051, R_rep=.070871950, H−L=.5880692707 (not 4.47989) | numeric exact/high precision | §3 |
| At lead K: only R_full negative (−.065347); R_full≤H−L still true; R_J/R2/Rphi/Rrep positive | exact/numeric | §3 |
| At K* (v1*=[4,2,1,4,3,0],v2*=[4,3,1,1,0,2]): R_J=−.02039812<0, R2=.03074711>0,Rphi=.32819458>0,Rfull=.04817111>0,H−L=.58806927; R_J positivity refuted too | w2/w5 independent audit | §3b |
| Scan647 n6 hitting planes min R2=.02195543>0,min Rphi=.29684740>0; no R2/Rphi≤0; R2/Rphi remain candidates only | w5 audit | §3b |
| Uniform proof any bound / Θ(C7) movement | none; no overclaim | §3 |
