# c7-e-w3 — Phase 14: sequential scalar collision bound `R_φ` — analytic proof attempt and obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-112`) |
| Phase-14 target | analytic proof of `R_φ=Σ_i Eφ(C_i)−nΛ_n ln(1/s)≥c n>0`; φ(C) bounds, conditional collisions, tensor scaling, exact obstruction |
| Status | `partial` — **all independently checked pilot/candidate values are positive**; `R_φ` tensorizes additively (unlike the failed binary row bound), and the simpler Rényi-2 collision lower bound `R₂=Σ_i E[−ln C_i]−nΛ ln(1/s)` is also positive on all checked candidates. **No all-n proof.** Exact per-coordinate obstruction isolated: conditionals can be deterministic adjacent (`p=1,C=1`, `φ=0` while energy target `p ln(1/s)>0`); H at n=3 has this at levels i=1,2. Pointwise per-coordinate inequalities fail, so cross-coordinate/prefix structure is required. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Definitions verified

`q(x,y)=p_xp_yW_xy/m`, row `K_x(y)=q(x,y)/p_x`. Given `X=x` and prefix `Y_{<i}=y_{<i}`:
`q_i(y_i)=Pr_q(Y_i=y_i | X=x,Y_{<i}=prefix)`. Then `H(Y|X)=Σ_{x,prefix}p_xP_x(prefix)H(q_i)` exactly (chain rule), `H(p)−L_n=H(Y|X)−nΛ_nln(1/s)`. `C_i=Σ_j q_i(j)²∈[1/7,1]` (in fact support of `q_i` is at most 3: diagonal `x_i` and two adjacent symbols). `φ(C)=min{H(r): r∈Δ_7,Σr²=C}`; Lagrange gives at most two distinct positive values, enumerated over `m=1..7` positive atoms and `k` high atoms. `R_φ=Σ_i Eφ(C_i)−nΛ_nln(1/s)`. Also `H(q_i)≥H₂(q_i)=−ln C_i≥1−C_i`, hence `R_φ≥R₂:=Σ_iE[−ln C_i]−target≥R₁:=Σ_iE[1−C_i]−target`.

Scripts: `01_sequential_phi.py` → `outputs/01_sequential_phi.json`; `02_theory_bounds.py` → `outputs/02_theory_bounds.json`. Exact chain rule residuals: `EH=Σ_i E H(q_i)` equals `H(Y|X)` to ≤1e−15; pilot values match lead's table to ≤1e−8.

---

## 2. Positive candidate values (all verified)

Table: `Eφ`, `target=nΛln(1/s)`, `Rφ`, `c=Rφ/n`, `R₂=ΣE[−lnC_i]−target`, `c₂=R₂/n`.

| point | n | Eφ | target | Rφ | c | R₂ | c₂ |
|---|---:|---:|---:|---:|---:|---:|---:|
| p1 n1 |1|.46581743|.13786050|+.32795693|+.32795693|+.26396303|+.26396303|
| p2 n2 |2|.66020421|.22851886|+.43168535|+.21584268|+.31146875|+.15573437|
| p1² n2 |2|.93163486|.27572100|+.65591386|+.32795693|+.52792605|+.26396303|
| p1³ n3 |3|1.39745229|.41358149|+.98387080|+.32795693|+.79188908|+.26396303|
| p1⊗p2 n3 |3|1.12602164|.36637936|+.75964228|+.25321409|+.57543177|+.19181059|
| H n3 u1 |3|.60252771|.45003705|**+.15249066**|**+.05083022**|**+.08125121**|**+.02708374**|
| H n3 s=.6 |3|.65960992|.46231146|+.19729846|+.06576615|+.16662106|+.05554035|
| uniform n1 |1|1.04970262|.30976973|+.73993289|+.73993289|+.70359941|+.70359941|
| uniform n2 |2|2.09940523|.61953945|+1.47986578|+.73993289|+1.40719882|+.70359941|
| uniform n3 |3|3.14910785|.92930918|+2.21979867|+.73993289|+2.11079823|+.70359941|
| S62 n3 .6 |3|.66529914|.25781851|+.40748063|+.13582688|+.28790137|+.09596712|
| S65 n3 .6 |3|.70813756|.26848756|+.43965000|+.14655000|+.31564481|+.10521494|
| p* n3 .6 |3|.68173771|.19864022|+.48309750|+.16103250|+.34380106|+.11460035|
| S20 n2 .6 |2|.51237272|.15314999|+.35922273|+.17961136|+.26209752|+.13104876|

No negative among checked points. **Known best uniform constant caps** (because H/H×H/direct sums attain them): `c≤.05083022098` for the φ bound; `c₂≤.02708373703` for the Rényi-2 collision lower bound. The weaker `1−C` bound `R₁` has `c₁=−.01262807659<0` at H n3, so `H(q_i)≥−ln C_i` (Rényi-2) is essential; `1−C` alone fails.

Per-level behaviour (e.g. H n3 u1): i=0 `E H=.74407168`, `Eφ=.60252771`, `E C=.58785`, `E−lnC=.53128826`, `E diag=.74525068`, `E adj=.25474932`; i=1,2 have `E H=Eφ=E−lnC=0`, `E C=1`, `E diag=.74525068`, `E adj=.25474932`. Uniform n3: every level `E C=.36299`, `E H=1.05641799`, `Eφ=1.04970262`, `E−lnC=1.01336914`, `Eadj=.52605`. p1 n1: `E C=.70974`, `E−lnC=.40182352`, `Eφ=.46581743`, `Eadj=.23411`.

---

## 3. Tensor scaling — R_φ is additive; φ(C) itself is not

For tensor product `p⊗r` (coordinates ordered as p-block then r-block):
`q_{p⊗r}=q_p⊗q_r`; conditional rows for the p-block are those of p (independent of r), then those of r. Hence the sequence `(C_i)` is the concatenation of the p-sequence and r-sequence, and
```
EH(p⊗r)=EH(p)+EH(r),   Eφ-state sum(p⊗r)=sum(p)+sum(r),   E[a](p⊗r)=E[a](p)+E[a](r),
R_φ(p⊗r)=R_φ(p)+R_φ(r),   R₂(p⊗r)=R₂(p)+R₂(r).
```
So `R_φ(H×H, n=6)=2·.15249066=.30498132>0`, `c=Rφ/n=.05083022` unchanged; `R₂(H×H)=.16250242`, `c₂=.02708374` unchanged. `H^{⊗m}`: `R_φ=m·.15249066`, `R₂=m·.08125121`, per-coordinate constants identical to H. Similarly `p1^{⊗n}`: `Rφ=n·.32795693`, `c=.32795693`; uniform: `c=.73993289`; `p1⊗p2`: `Rφ=.32795693+.43168535=.75964228` exactly (verified). Thus unlike the binary row bound `M_bin` (which failed on H×H), the sequential φ/Rényi-2 collision bound **tensorizes additively and does not degrade with tensor powers**. φ(C) itself is nonlinear and not additive: `φ(C_p C_r)≠φ(C_p)+φ(C_r)` in general; the additivity of `R_φ` comes from the factorization of the joint and sequential conditionals (the p-block conditional distributions equal those of p), not from additivity of φ.

---

## 4. Analytic proof attempt and exact obstructions

### 4.1 Proved per-coordinate lower bounds

At a conditional q_i (support ≤3: diag mass `d=1−p`, adjacent masses `u,v` summing p):
`C_i=d²+u²+v²≤(1−p)²+p²=1−2p+2p²=:C_max(p)`. Since φ is nonincreasing in C,
```
φ(C_i) ≥ φ(C_max(p_i)),    and    φ(C_i) ≥ −ln C_i ≥ −ln C_max(p_i) =: g(p_i).
```
Also `φ(C)≥−ln C≥1−C` for all C∈[1/7,1] (verified grid; φ can be strictly larger than −lnC, e.g. at C=.588 φ=.60236 vs −lnC=.53103). These are valid fragments.

### 4.2 Why pointwise-per-coordinate cannot prove the target

For fixed adjacent conditional mass p, the energy target per coordinate is `p ln(1/s)`. The best per-coordinate collision bound `g(p)=−ln(1−2p+2p²)` satisfies `g(p)<p ln(1/s)` for p above a threshold:
- s=u1: `p*=.7629` (g(p*)=.44905 vs p*ln1/s=.44905); for p>p*, g(p)<p ln1/s, particularly `p=1`: g=0<ln(1/s)=.58886.
- s=.6: `p*=.7899`; at p=1 g=0<.51083.

And `p=1` (deterministic adjacent conditional) is actually attained: at H n3 u1, levels i=1,2 have every conditional distribution a point mass (`C_i=1,E H=0,Eφ=0,E[−lnC_i]=0`) but `Eadj=.25474932>0`; their energy contributions `Eadj·ln(1/s)` are positive and are **not paid by those coordinates' entropy**. The whole gap is paid by i=0: `Eφ_0=.60252771` vs target per coord `.15001235`. Thus no proof of the form "for each prefix `φ(C_i)≥p_i ln(1/s)+c_i` with c_i>0`" can hold; any proof must be global across coordinates/prefixes (or use support/code constraints trading deterministic steps for earlier branching). This is the exact missing obstruction.

### 4.3 Global bounds tried

- `Rφ≥R₂=ΣE[−lnC_i]−target` is positive at all candidates (min `c₂=.02708374` at H/H×H). Proving `R₂≥c n` would suffice (and is potentially simpler than φ).
- `R₂≥R₁=Σ(1−E C_i)−target`: fails at H (`c₁=−.01263`), so the linear collision bound is insufficient; the log collision bound is needed.
- Using `C_max(p_i)` gives `R₂≥Σ_i E g(p_i)−target`, but per-prefix `g(p)=0` at deterministic adjacent steps while target positive; one would need an inequality linking the frequency of deterministic-adjacent prefixes to earlier conditional branching (e.g. support/entropy of `K_x`, code-like constraints). No such all-n bound obtained.
- Jensen `E[−ln C_i]≥−ln E C_i` is weak but may allow `Σ−ln E C_i`; no closed bound on product of expected conditional collisions from `Λ,q_x,support,KKT` obtained.
- Two-valued minimizer structure of φ(C) explains the gap between φ and −lnC (φ≥−lnC), but does not solve the p=1 deterministic obstruction.
- KKT/coverage is satisfied by the non-global Hdef at s=.6; any proof using only KKT will also be constrained by it (Hdef has positive Rφ/R₂).

---

## 5. Status, best constants, least falsifiers

- **Verified:** chain rule and pilot values; all checked window points have `R_φ>0`; min `Rφ/n=.05083022` at H n3 and H^{⊗m} (same per-coordinate constant); min `R₂/n=.02708374`. `Rφ,R₂` additive under tensor products; `H×H` positive with same per-coordinate margin; φ itself not additive.
- **Proved fragments:** `φ(C)≥−lnC≥1−C`; `C_i≤1−2p_i+2p_i²`; `Rφ≥R₂≥R₁` (the last can be negative); pointwise threshold `p*=.7629` (u1) / `.7899` (.6) above which the per-coordinate bound is weaker than the energy target; H deterministic-adjacent levels i=1,2 give an explicit counterexample to any per-coordinate positive-c proof.
- **Open / exact missing obstruction:** prove a global inequality `Σ_i Eφ(C_i)≥nΛ_nln(1/s)+c n` or at least `R₂≥c n>0` (or any positive uniform weak-TRMI/entropy gap). Must control cross-coordinate/prefix distribution of conditional collisions; in particular deterministic adjacent steps (p_i=1,C_i=1) must be paid by earlier branching. No all-n proof and no negative Rφ/R₂ candidate found.
- **Least falsifiers:** a global or face vertex with `Rφ≤0` or `R₂≤0`; certified-global window minimizer with `Rφ<c n` any c>0; exact crystal global minimizer in window. Outside-window crystals not checked for Rφ here (phase 7/8 show H−L floor can be small/negative outside window).
- No unconditional Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 6. Artifacts and reproduction

Under `runs/phase14/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_sequential_phi.py` → `outputs/01_sequential_phi.json` | exact sequential conditional rows, per-level `E H,E C,Eφ,E[−lnC],E diag,E adj,C range`; Rφ, R₂, pilot/candidate values; H×H scaling note |
| `scripts/02_theory_bounds.py` → `outputs/02_theory_bounds.json` | Rφ/R₂/R₁ table, best constants, φ(C) grid vs −lnC/1−C, per-coordinate obstruction thresholds, H i=1,2 deterministic data |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `outputs/n2_minimizers.json`, `scripts/entropy_lib.py`; prior exact `c1_exact_check.py`. No pycache, no network, no writes outside this member dir. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 7. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Pilot/candidate values positive: min `c=Rφ/n=.05083022098` at H n3; min `c₂=R₂/n=.02708373703` at H n3; S62/S65/p*/S20 all positive | numeric exact-data verification | `01_sequential_phi.json`, `02_theory_bounds.json` |
| Chain rule `EH=ΣE H(q_i)`, `Rφ≥R₂≥R₁`; `R₁` negative at H (`−.01263`) | exact identity + numeric | `01`, `02` |
| Tensor factorization: `Rφ(p⊗r)=Rφ(p)+Rφ(r)`, `R₂` additive; H×H `Rφ=.30498132`, same per-coordinate `c=.05083022`; φ(C) not additive | proof + numeric | `01` tensor note; §3 |
| `φ(C)≥−lnC≥1−C`; `C_i≤1−2p_i+2p_i²`; per-coordinate threshold `p*=.7629` (u1), `.7899` (.6); H n3 i=1,2 deterministic adjacent `C=1,φ=0` while target positive | exact/numeric obstruction | `02_theory_bounds.json`; §4 |
| All-n proof of `Rφ≥c n` / `R₂≥c n` / weak TRMI | **OPEN** | §5; blocker |
| Any Θ(C7) corridor movement | none | — |
