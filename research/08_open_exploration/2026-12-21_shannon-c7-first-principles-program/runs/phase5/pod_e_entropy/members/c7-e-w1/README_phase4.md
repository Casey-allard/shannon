# c7-e-w1 — Phase 4: RENYI(3/2), PSD `W_{s^{3/2}}`, endpoint-moment reduction, and boundary/local scans

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 4 (`task-70`) |
| Targets | **RENYI(3/2):** `8 n Delta_n(s;p) >= D_{3/2}(q||p tensor p)`, and **TRMI(1/8)**: `8 n Delta_n >= I_q` |
| Status | **candidate, still unproved all-n**; new all-n endpoint-MGF sufficient reduction; PSD verification; sharp boundaries; no local or global counterexample found |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no finite-only Theta claim**, EOH out of scope |

Definitions and earlier results: see [README_phase2.md](README_phase2.md),
[README_phase1.md](README_phase1.md), [README_phase0.md](README_phase0.md).
Notation: `W_s=I+sA(C7)`, `m_n(s)=min_p p^T W_s^{tensor n}p`,
`q(x,y)=p_xp_y(W_s^{tensor n})_{xy}/m_n(s)`,
`K_xy=p_y(W_s^{tensor n})_{xy}/m_n(s)=q(x,y)/p_x` (reversible, `K1=1`),
`K_xx=p_x/m_n(s)`, `a=#{i:x_i~y_i}`,
`H(p)=-sum p_x ln p_x`, `Delta_n=(H(p)+ln m_n)/n`, `Lambda_n=E_q[a]/n`,
`I_q=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n ln s - ln m_n`,
`D_alpha=1/(alpha-1) ln(p^T W_{s^alpha}^{tensor n}p/m_n(s)^alpha)` (Rényi divergence
of `q` from `p tensor p`). Natural logs. `u1=0.5549581320873712`,
`vartheta=3.3176672073940954`, `L0=ln(vartheta u1)=.6103992818183785`.

RENYI(3/2) is equivalent to (using `t=s^{3/2}`, `E_t=p^T W_t^{tensor n}p`,
`M=E_q[s^{a/2}]`, `E_t=m_n(s) M`):
```
8 n Delta_n(s;p) >= 2 ln E_t - ln m_n(s)
<=> E_q[s^{a/2}] <= e^{4 H(p)} m_n(s)^{9/2} =: T(p,s,n).
```
Since `D_alpha >= D_1 = I_q`, RENYI(3/2) implies TRMI(1/8).

---

## 0. Outcome in one screen

1. **No all-`n` proof of RENYI(3/2) or TRMI(1/8) was obtained; no counterexample**
   inside `[u1,3/5]` was found (local KKT or global candidate). The single missing
   lemma remains RENYI(3/2) / TRMI(1/8). No finite number is a Theta bound.
2. **PSD check.** For `s in [u1,3/5]`, `t=s^{3/2} in [0.4134,0.4648] < u1`; hence
   `W_t` and `W_t^{tensor n}` are PSD (eigenvalues `1+2t cos(2*pi*k/7)>0`).
   At `s=.6`: `t=.464758`, min eigenvalue of `W_t`: `.1625` (n=1), `.0264`
   (n=2), `.0043` (n=3), all positive. However the support-restricted norm bound
   `E_t <= lambda_max(W_t^{tensor n}|_supp) ||p||_2^2` is too weak: at p* the
   support `lambda_max=3.556`, bound `.07135` vs `E_t=.02609` (factor 2.73); at
   S62 `.04221` vs `.02585` (factor 1.63). PSD + operator norm alone does not
   close RENYI(3/2).
3. **New all-`n` endpoint-MGF reduction (main positive step).** For any
   distribution of `a in {0,1,...,n}` with `q_0=Pr_q[a=0]=q_x=||p||^2/m` and
   mean `mu=E_q[a]=n Lambda`, convexity of `a |-> s^{a/2}` on `{1,...,n}` gives
   the endpoint bound
   ```
   M = E_q[s^{a/2}] <= M_b := q_x + A s^{1/2} + B s^{n/2}        (n>=2)
   A = [n(1-q_x)-mu]/(n-1),   B = [mu-(1-q_x)]/(n-1)   (A,B>=0, A+B=1-q_x)
   n=1:  M_b = q_x + (1-q_x) s^{1/2}.
   ```
   Hence **RENYI(3/2) follows if `M_b <= T := e^{4H(p)} m_n(s)^{9/2}`** (all `n`,
   `s in [u1,3/5]`, all global minimisers). This is a proved sufficient
   all-`n` inequality reducing RENYI to an explicit entropy lower bound
   `H(p) >= (1/4) ln M_b - (9/8) ln m_n(s)`.
   Tested:
   - holds at n=1 (`.948167 <= 2.078313`), n=2 all window candidates
     (`.935121 <= 1.304844` at s=.6), p* (`.919008 <= 1.189422`),
     exact S62 (`.900742 <= .906057`, margin `.005315`, ratio `.99413`),
     exact S65 (`.896349 <= 1.026025`);
   - fails outside window at n=2 `s=.70,.80,.90,1` and n=3 `s=.62,.625,.70`,
     as required (TRMI/RENYI fail there).
   It is **unproved all-n**; the remaining gap is exactly a sharp entropy lower
   bound (existing `H>= -ln m`, cap+collision, waterfill bounds are short; see
   §2).
4. **Variance/LP version of the same bound.** Since `a in {0,1,2,3}` at n=3,
   bounding `M=E[e^{-ca}]`, `c=(1/2)ln(1/s)`, by a linear program with fixed
   mean `mu` and variance `V` gives: at S62 with actual `V=.801378` the LP
   maximum is `.900066 <= T=.906057`; with the universal mean-only upper bound
   `V_max=n^2 Lambda(1-Lambda)=1.259397` it is `.909953 > T` (fails). The
   sufficient variance upper bound at S62 is `V* = 1.078910` (actual .8014, gap).
   This isolates a possible variance-upper-bound sublemma; unproved.
5. **Local-KKT and boundary scans for RENYI(3/2).**
   - No local KKT counterexample inside the window: n=1 all 15 KKT at
     `s=.56,.58,.60` pass (min RENYI ratio `2.445005, 2.456110, 2.310645`);
     random local KKT n=2 (100/97/99 points) min ratios
     `1.560264,1.417803,1.297702`; n=3 (50/50/50 points) min ratios
     `1.758128,1.379788,1.193128`; exact S62 `1.004390` is the closest anywhere;
     S65 `1.081989`. No violations.
   - Boundary data: n=1 exact grid holds for all s<1 (fails at s=1 crystal);
     n=2 candidates hold at s=.65 (`1.03791`) and fail at s=.70 (`.49088`);
     n=3 p*-branch continuation: `.6 1.15320, .6025 1.13183, .605 1.10918,
     .6075 1.08507, .61 1.05921, .6125 1.03116, .615 1.00005, .6175 .96309,
     .62 .86055`; RENYI(3/2) crosses near `s≈0.6151` (slightly below the TRMI
     boundary ~0.61547). Outside-window crystals fail at all alpha>1.
   - S62 Rényi `alpha` threshold (phase 2): `alpha*=1.693414985` where
     `D_alpha=8n Delta`; `alpha=3/2` passes, `7/4` fails.
6. **Global counterexample/status.** No certified-global counterexample inside
   `[u1,3/5]` at n=3 or n=4; no new global certificate obtained (p* n=3 global
   open; n=2 s<1 equality open with K1 bracket; n=4 open). The certified-global
   n=2 crystal s=.70-.95 failure (ratios `.0607-.0616`) and s=1 crystals remain
   the only exact global violations, both outside the window.

---

## 1. PSD verification and operator bounds for `W_{s^{3/2}}`

Artifact: `outputs/psd_bound_tests.json`, script `scripts/psd_bound_tests.py`.

For `s in [u1,3/5]`, `t=s^{3/2} in [.4134,.4648]` and
`W_t = I + t A(C7)` has eigenvalues `1+2t cos(2pi k/7)`, all positive because
`t<u1` (at `t=u1` the smallest eigenvalue is 0). Tensor powers `W_t^{tensor n}`
are PSD. Numerically at `s=.6,t=.464758`:
`lambda_min(W_t^{tensor 1})=.1625`; n=2 min `.0264`; n=3 min `.0043`.
`E_t = p^T W_t^{tensor n}p` is well-defined and positive.

Upper bounds tested:
- Entrywise `W_t<=W_s` gives `E_t<=m_n(s)` => `D_{3/2}<=-ln m_n(s)` (phase 2).
- Operator norm on full space: `E_t <= (1+2t)^n ||p||^2`; at p* `(1.9295)^3 * .02007=.144` vs `E_t=.02609` (too weak).
- Support-restricted PSD bound `E_t <= lambda_max((W_t)_{SS}) ||p_S||^2`:

| point | `E_t` | `lambda_max` on support | `||p||^2` | bound | bound/E_t |
|---|---:|---:|---:|---:|---:|
| n=1, s=.6 | .291021 | 1.752 | .23635 | .41408 | 1.42 |
| n=2, s=.6 | .087207 | 2.462 | .07025 | .17299 | 1.98 |
| p*, s=.6 | .026093 | 3.556 | .02007 | .07135 | 2.73 |
| S62 | .025847 | 2.095 | .02015 | .04221 | 1.63 |
| S65 | .025751 | 2.402 | .01969 | .04730 | 1.84 |

All too weak (and already fail at crystals). No operator-interpolation or
Loewner-order bound using `W_t` was found: `W_s` is not PSD for `s>u1`
(eigenvalue `1+2s cos(6pi/7)<0`), so Loewner comparison `W_t<=c W_s` is invalid;
the eigenvalue ratio `lambda_k(s)/lambda_k(t)` is negative at the negative mode.
The useful PSD fact is that `W_t` is a legitimate positive kernel, but no entropy
lower bound followed from it beyond `I_q<=D_{3/2}<=-ln m`.

---

## 2. Endpoint-MGF reduction and entropy gap

Artifacts: `outputs/endpoint_mgf_bound.json`, `outputs/mgf_moment_bound.json`,
`outputs/mgf_variance_threshold.json`; scripts `endpoint_mgf_bound.py`,
`mgf_moment_bound.py`, `mgf_variance_threshold.py`.

### 2.1 The bound

Let `c=(1/2)ln(1/s)>0`, so `s^{a/2}=e^{-ca}`. `a` takes values in `{0,...,n}`.
At any KKT/global minimiser, `q_0=Pr_q[a=0]=q_x=||p||^2/m_n(s)` and
`E_q[a]=n Lambda_n(s)=:mu`. On the event `a>=1`, the conditional mean is
`m_1=mu/(1-q_0) in [1,n]`. Since `a |-> s^{a/2}` is convex on `[1,n]`, it lies
below the chord joining `(1,s^{1/2})` and `(n,s^{n/2})`; hence
`E[s^{a/2}|a>=1] <= theta s^{1/2}+(1-theta)s^{n/2}` with
`theta=(n-m_1)/(n-1)`, giving the boxed `M_b` in §0. This is a proved all-`n`
inequality for any law of `a` with the stated mean and atom at 0; for `n=1`
`a in {0,1}` and the bound is exact.

RENYI(3/2) ⇔ `M<=T=e^{4H(p)}m_n^{9/2}`. Since `M<=M_b`, `M_b<=T` is sufficient.
Equivalently, one needs the entropy lower bound
```
H(p) >= (1/4) ln M_b - (9/8) ln m_n(s).
```

### 2.2 Data

`M_b<=T` holds at all computed window candidates and at exact S62/S65; fails at
all outside-window n=2 candidates s>=.70 and n=3 candidates s>=.62, matching the
region where TRMI/RENYI fail. Key rows (`T` in parentheses):
- n=1: `M_b=.948167` (`T=2.078313`); n=2: `.935121` (`1.304844`);
  p*: `.919008` (`1.189422`); S65: `.896349` (`1.026025`);
  S62: `.900742` (`.906057`, ratio `.99413`, margin `.005315`);
  n2 s=.65: `.956007` (`T=.997876`); n2 s=.70: `.982674` vs `T=.546445` (fail);
  n3 s=.62: `.939134` vs `T=.735791` (fail).
- At S62 the needed entropy bound is
  `H >= (1/4)ln(.900742) - (9/8)ln(.0287362) = 3.96716`; actual `H=3.968633`
  (margin `.00147`). Existing universal lower bounds are far below:
  `H>=-ln m=3.549597`; cap+collision `3.907289`; water-filling on `H(Y|X)` gives
  only `H(Y|X)>=.612154` (equiv. weaker `H` bound); Rényi conditional
  `.551878`. So this is exactly the remaining entropy-floor hardness.

### 2.3 Variance/LP version

For n=3 (so `a in {0,1,2,3}`) maximizing `E[e^{-ca}]` over distributions with
mean `mu` and variance `V` is a tiny linear program. At S62: with actual
`V=.801378`, LP max `.900066 <= T=.906057` (passes); with universal
`V_max=n^2 Lambda(1-Lambda)=1.259397`, LP max `.909953 > T` (fails). The
threshold is `V*=1.078910`: any all-n variance upper bound stronger than this at
S62 would close RENYI(3/2) there. No such sharper universal variance bound was
found (phase-1 bound `Var<=n^2 Lambda(1-Lambda)` is loose; actual V is .8014).

---

## 3. Boundary / alpha threshold scans

Artifacts: `outputs/boundary_renyi.json`, `outputs/all_kkt_n1_renyi.json`,
`outputs/local_kkt_renyi_scan.json`, `outputs/renyi_alpha_threshold.json`
(phase-2 copied), `scripts/boundary_renyi_scan.py`,
`all_kkt_n1_renyi.py`, `local_kkt_renyi_scan.py`.

- **n=1 exact rational grid** (`14/25,29/50,3/5,5/8,13/20,7/10,4/5,9/10,1`):
  RENYI(3/2) ratios `2.4450,2.4561,2.4605,1.3326,1.3638,1.4224,1.5251,1.6109,0`
  (holds for all s<1; fails at crystal s=1).
- **n=2 candidates**: ratios `1.6276(.555),1.5603(.56),1.4178(.58),
  1.2977(.60),1.1086(.625),1.0379(.65),.4909(.70),.4925(.80),.4889(.90),0(1)`.
  Crosses between `s=.65` and `.70`.
- **n=3 p*-branch continuation**: see §0; ratio at `.615` is `1.00005` (just
  above 1), at `.6175` `.96309`; boundary near `s≈.6151`.
- **S62 alpha threshold**: `alpha*=1.693414985` (phase-2 exact numeric root of
  `D_alpha=8nDelta`); `alpha=3/2` passes with ratio `1.004390`; `alpha=7/4`
  fails `.998808`. Window candidates pass all tested alpha up to2; crystals fail
  every alpha>1.
- **Local KKT RENYI(3/2)**: no violation; S62 is the closest anywhere (ratio
  1.004390). Data table in `local_kkt_renyi_scan.json`,
  `all_kkt_n1_renyi.json`.

---

## 4. Counterexample searches and global status

- **Local KKT (all-KKT strengthening):** no RENYI(3/2) or TRMI(1/8) violation
  found at n=1 (all 15 KKT at s=.56,.58,.60), n=2 (random local scans), n=3
  (random local scans; exact S62/S65 pass), n=4 (w4 candidates). Phase-2
  4000-proposal multi-swap search around S62 found no new feasible local KKT;
  phase-2 50 perturbations returned only S62. All-KKT RENYI(3/2) remains
  plausible; S62 margin is `8nDelta-D=.014650`.
- **Global:** no certified-global counterexample inside `[u1,3/5]` at n=3/4;
  no new global certificate completed (p* n=3 global open, n=2 s<1 equality
  open with K1 rational bracket `.092765173` vs `m_2(3/5)=.093257070`, n=4
  open). Certified-global outside-window n=2 crystals `s=.70-.95` fail
  RENYI(3/2) (ratios `.49088,.49245,.49248,.49121,.48887,.48563`) and TRMI
  (`.0607-.0616`), exact rational/log certified from Phase 1; s=1 crystals fail
  for all alpha>1.

---

## 5. Single missing all-`n` lemma and proof plan

**Missing lemma options (equivalent strength, unproved):**
1. **RENYI(3/2):** `8 n Delta_n(s;p) >= D_{3/2}(q||p tensor p)` for all `n>=1`,
   `s in [u1,3/5]`, all global minimisers p (implies TRMI(1/8); fails crystals).
2. **Endpoint-MGF sufficient form:** `M_b(p,s,n) <= e^{4H(p)} m_n(s)^{9/2}`,
   equivalently `H(p) >= (1/4)ln M_b - (9/8)ln m_n(s)`, where
   `M_b=q_x+A s^{1/2}+B s^{n/2}` is explicit in `q_x=||p||^2/m`, `mu=n Lambda`,
   `m`, `s`. This is the cleanest all-`n` reformulation found in Phase 4; it
   holds at every computed window point, S62 and S65, and fails outside window.
3. **TRMI(1/8):** `8 n Delta_n >= I_q` (implied by RENYI(3/2) since `D_{3/2}>=I_q`).

If any is proved, the phase-1 envelope `I_q/n>=L0=.6103992818` gives an interval
entropy floor and `Theta(C7)<vartheta` by R30-1; the lead's conditional refined
value is `Theta<=3.3093664483` (not proved).

**Proof plan.**
- Attack (2): prove the entropy lower bound `H(p) >= (1/4)ln M_b-(9/8)ln m_n`
  for global minimisers on `[u1,3/5]`. Since `M_b` depends only on
  `q_x,mu,m,s`, this is a pure entropy–q_x–overlap-slope inequality. Candidate
  ingredients: KKT/PSD of `W_t`, spectral trace identities, or a sharpened
  cap+collision+overlap-moment lower bound on H (the current cap+collision
  bound is short by `.06` at S62; water-filling is short by `.004` in H(Y|X)).
- Attack (3) or (1) via PSD `W_t`: operator interpolation/Loewner bounds need a
  PSD comparison matrix for `W_s` (indefinite for s>u1); support-restricted
  norm bounds are factor 1.6-2.7 too weak. A sharper spectral/moment inequality
  for `p^T W_{s^{3/2}}p` using KKT + entropy remains open.
- Independent: certify global optimality of p* (n=3) or n=2 s=.6, or find a
  certified-global counterexample; otherwise no inside-window global verdict.

---

## 6. Claims status ledger (Phase 4)

| # | Claim | Status | Evidence |
|---:|---|---|---|
| 1 | `W_{s^{3/2}}` PSD for s∈[u1,3/5], t∈[.4134,.4648]<u1; min eigenvalues .1625/.0264/.0043 | exact spectral fact numerically verified | `outputs/psd_bound_tests.json` |
| 2 | PSD support-norm upper bound `E_t<=λmax_supp ||p||²` too weak (factor 1.6-2.7) | numeric negative step | `outputs/psd_bound_tests.json` |
| 3 | Endpoint-MGF bound `M<=M_b=q_x+A s^{1/2}+B s^{n/2}` for any law `a∈{0..n}` with `q_0=q_x`, mean μ=nΛ | proved algebra (convexity chord on {1,n}) | §2.1 |
| 4 | `M_b<=T=e^{4H}m^{9/2}` sufficient for RENYI(3/2); holds n=1, n=2 window, p*, S62 (.900742<=.906057), S65; fails outside window n=2 s>=.70, n=3 s>=.62 | numeric at exact rational/KKT points | `outputs/endpoint_mgf_bound.json` |
| 5 | Variance-LP version: at S62 LP with actual V=.801378 passes (.900066<=.906057); universal Vmax=1.259397 fails (.909953); threshold V*=1.078910 | numeric LP | `outputs/mgf_moment_bound.json`, `mgf_variance_threshold.json` |
| 6 | RENYI(3/2) local-KKT evidence: n=1 all 15 KKT at .56/.58/.60 pass; n=2 random scans min ratios 1.5603/1.4178/1.2977; n=3 1.7581/1.3798/1.1931; S62 1.004390 closest, S65 1.081989; no local violation | numeric/exact local | `outputs/all_kkt_n1_renyi.json`, `local_kkt_renyi_scan.json`, `s62_s65_trmi_check.json` |
| 7 | RENYI(3/2) boundary: n=2 crosses between .65 and .70; n=3 p* branch crosses near .6151 (ratio 1.00005 at .615, .96309 at .6175); n=1 fails only at s=1 | numeric continuation/grid | `outputs/boundary_renyi.json` |
| 8 | S62 alpha threshold `alpha*=1.693414985`; alpha=3/2 passes, 7/4 fails; window candidates pass alpha=2; crystals fail all alpha>1 | numeric root/evaluation | `outputs/renyi_alpha_threshold.json` |
| 9 | Certified-global n=2 crystal s=.70-.95 fails RENYI(3/2) (.4856-.4925) and TRMI (.0607-.0616), exact; s=1 fails | exact rational/log + Stage-30 global | `outputs/crystal_global_trmi.json`, `outputs/renyi_alpha_tests.json` |
| 10 | No certified-global counterexample inside window n=3/4; no new global certificate obtained | negative/status | §4 |
| 11 | RENYI(3/2), endpoint-MGF, TRMI(1/8) all OPEN; single missing lemma remains | unproved | submission.json |

---

## 7. Reproduction

From `runs/phase4/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-4 scripts:
- `psd_bound_tests.py` -> `outputs/psd_bound_tests.json`
- `endpoint_mgf_bound.py` -> `outputs/endpoint_mgf_bound.json`
- `mgf_moment_bound.py` -> `outputs/mgf_moment_bound.json`
- `mgf_variance_threshold.py` -> `outputs/mgf_variance_threshold.json`
- `boundary_renyi_scan.py` -> `outputs/boundary_renyi.json`
- `all_kkt_n1_renyi.py` -> `outputs/all_kkt_n1_renyi.json`
- `local_kkt_renyi_scan.py` -> `outputs/local_kkt_renyi_scan.json`
Copied Phase-2/1/0 scripts and outputs remain runnable in this directory; the
Phase-4 directory already contains all baseline JSON artifacts. No pycache,
network, installs or git; only this member directory is written (Phase 0-3 read
read-only).

---

## 8. Handoff to lead

- **Positive Phase-4:** PSD verification of `W_{s^{3/2}}` and its numerical
  weakness; the new all-`n` endpoint-MGF reduction `M_b=q_x+A s^{1/2}+B s^{n/2}`
  and equivalent entropy lower bound, which holds at every computed window point,
  S62 (`ratio .99413`) and S65, and fails exactly outside the window; variance-LP
  threshold `V*=1.07891` at S62; RENYI(3/2) boundary near `.6151`; local-KKT
  evidence with no violation.
- **Negative:** PSD/operator norm not enough; no all-n proof; no local or global
  counterexample inside window; no new global certificate; p* global open.
- **BLOCKER:** RENYI(3/2) / endpoint-MGF / TRMI(1/8) unproved; the sharpest
  open form is `H(p) >= (1/4)ln M_b - (9/8)ln m_n(s)` (or equivalently
  `M_b<=e^{4H}m^{9/2}`). Outside-window certified-global crystal failure exact.
