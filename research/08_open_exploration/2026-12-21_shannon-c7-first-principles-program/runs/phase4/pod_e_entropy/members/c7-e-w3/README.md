# c7-e-w3 — Phase 4: RENYI(3/2) / TRMI(1/8), PSD of `W_{s^{3/2}}`, and a sharp universal moment-LP bound

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-70`) |
| Phase-4 target | all-n proof of RENYI(3/2)/TRMI or a new sufficient inequality via PSD `W_{s^{3/2}}`, operator interpolation/Hölder, relative entropy/Rényi, KKT+SOSC/global copositivity |
| Status | `partial` — no all-n proof of RENYI(3/2) or TRMI(1/8), no certified-global counterexample. **New proved all-n universal inequality**: sharp moment-LP upper bound on `E_{3/2}=pᵀW_{s^{3/2}}^{⊗n}p` and hence on the Rényi divergence `D_{3/2}` in terms of `(q_x, Λ, m_n(s), s)`. It reduces RENYI(3/2) to an explicit observable inequality (`RENYI-LP`) that holds at every computed window point including exact S62/S65, with the tightest margin `+0.011765` at S62. PSD, Hölder/interpolation, Schur-power, spectral-gap and log-Sobolev routes are analysed and the exact remaining missing step is isolated. |
| Corridor | unchanged; **no Θ(C7) bound is claimed.** EOH is out of scope and not revived. |

---

## 0. Outcome in one screen

1. **RENYI(3/2) verified on all available points.** `D_α(q‖p⊗p)=1/(α−1) ln(pᵀW_{s^α}^{⊗n}p/m_n(s)^α)`; candidate RENYI(3/2): `8nΔ_n ≥ D_{3/2}`, which implies TRMI(1/8) since `D_{3/2}≥D_1=I_q`. Ratios `8nΔ/D_{3/2}`: n=1 s=.6 `2.460489`; n=2 s=.6 `1.297702`; n=3 p* `1.153203`; exact strict-local KKT **S62 `1.004390`**, S65 `1.081989`; all computed window rows pass; exact n=2 crystals fail (`0`, as they must). S62 is the tightest point; its largest admissible Rényi order is `α*=1.6934149849` (α=3/2 passes, α=7/4 fails).
2. **PSD of `W_{s^{3/2}}` is confirmed but does not close the inequality.** For `s≤3/5`, `t=s^{3/2}≤0.464758<u1`, so `W_t⪰0` (in fact positive definite; min eigenvalue at s=.6 is `0.162535` for one coordinate, `0.026418` for n=2, `0.004294` for n=3). More generally PSD holds for `t≤u1`, i.e. `s≤u1^{2/3}=0.6753156`, **strictly beyond the target endpoint 3/5**, so PSD alone cannot encode the window cutoff. Consequences: PSD gives a lower bound `E_{3/2}≥((1+2t)/7)^n` (at S62 n=3 `.02093` vs actual `.025847`) and the trivial operator-norm upper `E_{3/2}≤(1+2t)^n‖p‖²` (useless); log-convexity of moments gives only `D_{3/2}≤D_2` (the already-known S8 bound, which fails S62). Fractional Schur power `W_s=(W_t)^{∘(2/3)}` is not PSD for `s>u1`, so Schur-product/Löwner transfer from PSD `W_t` to `W_s` is unavailable. No PSD-derived upper bound below the entrywise chord bound was found.
3. **New universal all-n inequality (proved; the main positive result).** Let `Z=W_s^{⊗n}(X,Y)` under `p⊗p`, `c=Pr[X=Y]=Σ_xp_x²=m q_x`, `η=1−q_x`, `E_{3/2}=E[Z^{3/2}]=pᵀW_{s^{3/2}}^{⊗n}p`. On `{a≥1}`, `Z=s^a` (`1≤a≤n`), and the first moment of `a` is fixed: `Σ_{a≥1}a s^a Q_a=nΛ m`. Since `a↦s^{a/2}` is convex, the chord between `a=1,n` gives
   ```
   E_{3/2} ≤ m_n(s) · F_n ,    F_n := q_x + (1−q_x)[(1−θ)√s + θ s^{n/2}]   (n≥2),
   θ := (nΛ/(1−q_x) − 1)/(n−1) ∈ [0,1]        (θ=(nΛ+q_x−1)/((n−1)(1−q_x))),
   ```
   and for `n=1`: `E_{3/2}=m[q_x+(1−q_x)√s]` exactly. Equivalently
   **`D_{3/2} = 2 ln(E_{3/2}/m^{3/2}) ≤ B_LP := L_n + 2 ln F_n`**, `L_n=−ln m_n(s)`.
   Hence a new sufficient condition for RENYI(3/2) is the purely observable inequality
   **`RENYI-LP:  8 n Δ_n ≥ L_n + 2 ln F_n(q_x,Λ,s,n)`**.
   - **Sharpness:** the bound is exact for every n=1 and n=2 distribution (where `a∈{0,1}` or `a∈{0,1,2}` is determined by the first moment), verified to `≤2e−16`; for n=3 it is within `0.16%` of the actual `E_{3/2}` (`0.02613474` vs `0.02609318` at p*, `0.02588393` vs `0.02584661` at S62) and matches an independent `scipy.optimize.linprog` solution to `≤5.6e−17`.
   - **Corollary (proved):** monotonicity `D_{3/2}≥D_1=I_q=L_n−nΛ ln(1/s)` and the bound give `F_n ≥ s^{nΛ/2}` (equivalently `q_x+(1−q_x)[(1−θ)√s+θs^{n/2}] ≥ s^{nΛ/2}`); holds on all rows (min gap 0 at crystals).
   - **RENYI-LP holds at every computed exact point** (n=1, n=2, p*, S62, S65) and at all extended local KKT/SOSC points of §6; the tightest margin is `8nΔ−B_LP = +0.011765` at S62 (S65 `+0.270233`, p* `+0.515857`, n=2 s=.6 `+0.666327`, n=1 s=.6 `+1.569563`). It fails at crystals (both sides? `8nΔ=0`, `B_LP=L_n>0`). So the Rényi route is now reduced to an explicit inequality among four observables `(nΔ, L_n, q_x, Λ)`, without any remaining PSD/interpolation gap.
4. **Why the reduction is not yet a proof.** All-n phase-1 universal inequalities do not imply RENYI-LP: at S62 they give only `nΔ≥ln(1/q_x)=0.3553` and `nΔ≥−ln(1−Λ)=0.1841`, whereas RENYI-LP requires `nΔ ≥ B_LP/8 = 0.417566` (actual `0.419036`). The required extra is a genuine global-minimalizer entropy lower bound.
5. **Other routes tested and why they fail (exact at S62 unless stated).**
   - Entrywise chord bound `E_{3/2}≤m(q_x+(1−q_x)√s)` → `D_{3/2}≤L_n+2ln(q_x+(1−q_x)√s)`: fails S62 by `−0.057802` (bound `3.410093` vs `8nΔ=3.352290`); the first-moment LP refinement using `Λ` is what repairs it (`B_LP=3.340525`).
   - Crude entrywise `E_{3/2}≤m` → `D_{3/2}≤L_n` (`L_n=3.5496` at S62) vs `8nΔ=3.3523`: insufficient; equivalently `H(p)≥(9/8)L_n` fails at S62 (`3.9686 vs 3.9933`, margin `−0.024663`).
   - S8 (`nΔ≥(1/8)ln(1+χ²)`, α=2 bound): fails S62 by `−0.002535` (`nΔ=.419036` vs `.421571` required). RENYI(3/2) is weaker than S8 and survives S62 precisely because `D_{3/2}<D_2`.
   - PSD operator bounds (lower bound `.02093`, upper `(1+2t)^n‖p‖²`), log-convex moment interpolation (`D_{3/2}≤D_2`), and the fractional Schur-power non-PSDness give nothing stronger than the above.
   - Spectral gap / log-Sobolev / SDPI and HGR/FKG/Griffiths remain blocked as in phase 2: K is reducible (eigenvalue 1 multiplicity 2 at n=1,p*, 3 at n=2,S62, 6 at S65), standard gap 0, within-class gaps shrink `.0758→.00167`; `W_s` is MTP2 in 0/5040 vertex orders. These facts do not affect the new LP bound (which needs neither).
6. **KKT/SOSC status of RENYI(3/2).** Extended local scans at s=3/5: 248 distinct n=2 local KKT/SOSC points (min RENYI ratio `1.199269`, min TRMI ratio `.152143`), 70 n=3 local KKT/SOSC (min RENYI ratio `1.172293`, min TRMI `.148446`): **0 RENYI(3/2) violations, 0 TRMI(1/8) violations, 0 RENYI-LP violations** (min LP margins `+0.437236` and `+0.569430`). Together with S62 (`1.004390`) and S65 (`1.081989`): RENYI(3/2) is not refuted at KKT/SOSC; the smallest observed ratio is S62 `1.004390`, only 0.44% above threshold. A proof from KKT+SOSC alone would be extremely tight; no counterexample was found.
7. **Exact missing lemma.** Prove `RENYI-LP` (or directly RENYI(3/2), or TRMI) for all `n`, `s∈[u1,3/5]`, all global minimisers; plus non-crystallinity on the window (crystals fail RENYI-LP/RENYI/TRMI). Least falsifier: a certified-global window minimiser with `8nΔ<D_{3/2}` (equivalently `8nΔ<B_LP` would refute the sufficient route; actual RENYI could still hold if `B_LP<8nΔ<D_{3/2}` is impossible? note `B_LP≥D_{3/2}` always, so `8nΔ<D` implies `8nΔ<B_LP`; conversely `8nΔ<B_LP` refutes RENYI-LP only).

---

## 1. Definitions (phase 0..3, natural logs)

`W_s=I+sA(C7)`; `W_s^{⊗n}(x,y)=s^{a(x,y)}` if every coordinate equal or C7-adjacent, else 0; `a(x,y)=#{i:x_i~y_i}`. `m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p`; for a global minimiser `p`: `q(x,y)=p_xp_yW_s^{⊗n}(x,y)/m`, `K_{xy}=p_yW_{xy}/m`, `K_{xx}=p_x/m`, `nΔ_n=H(p)+ln m=E_p[−ln K_{xx}]`, `Λ_n=E_q[a]/n`, `q_x=‖p‖²/m=Pr_q[X=Y]`, `η=1−q_x=Pr_q[a≥1]`, `L_n=−ln m_n(s)`, `I_q=D_1(q‖p⊗p)=L_n−nΛ_n ln(1/s)`.
For `α>1`: `D_α(q‖p⊗p)=1/(α−1)ln(E_α/m^α)`, `E_α:=pᵀW_{s^α}^{⊗n}p=E_{p⊗p}[(W_s)^{α}]`. RENYI(α): `8nΔ_n≥D_α`; RENYI(3/2) implies TRMI(1/8) because `D_α` is nondecreasing in α and `D_1=I_q`. Target window `s∈[u1,3/5]`, `u1=0.5549581320873712`, `ϑ=3.3176672073940954`.

---

## 2. RENYI(3/2) at exact points; α-threshold

From `01_renyi_probe.py` → `outputs/01_renyi_probe.json` (exact rational weights from phase-0 n=1/n=2 data and n=3 p*, S62/S65 supports solved for weights; S62/S65 weights float but exact KKT residual verified in phase 0/2):

| point | nΔ | D_{3/2} | RENYI(3/2) ratio `8nΔ/D` | D_2=ln(1+χ²) | S8 ratio `nΔ/D_2` | H≥(9/8)L | E_{3/2}≤m | α* |
|---|---:|---:|---:|---:|---:|:---:|:---:|---:|
| n=1,s=.6 | .330531 | 1.074683 | 2.460489 | 1.084641 | .304738 | yes | yes | – |
| n=2,s=.6 | .363070 | 2.238236 | 1.297702 | 2.254259 | .161060 | yes | yes | – |
| n=3,p* | .488371 | 3.387925 | 1.153203 | 3.409834 | .143224 | yes | yes | – |
| n=3,S62 (exact local KKT) | .419036 | 3.337640 | **1.004390** | 3.372567 | .124248 | **no** | yes | 1.693414985 |
| n=3,S65 (exact local KKT) | .449995 | 3.327172 | 1.081989 | 3.363097 | .133804 | yes | yes | – |
| n=2 crystal s=.7–.9 | 0 | ln10=2.302585 | 0 | ln10 | 0 | no | yes | – |

`E_{3/2}≤m` holds everywhere (entrywise `s^{3a/2}≤s^a` for s<1); it is equivalent to `D_{3/2}≤L_n`, which at S62 is too weak. `W_t` with `t=s^{3/2}` is PSD (positive definite) for all `s≤3/5` growing to zero at the boundary; at s=.6 min eigenvalues: one coordinate `.162535`, n=2 `.026418`, n=3 `.004294`. For n=1 all s<1 computed (including s=.62,...) the PSD times hold until s≈.675; at s=.7/.8/.9/.1 PSD fails and RENYI fails (crystals).

---

## 3. New universal moment-LP bound on `E_{3/2}` / `D_{3/2}` (proved, all n, all p)

**Lemma LP.** For every `n≥1`, `s∈(0,1]`, every probability `p` on `Z7^n` with `m=pᵀW_s^{⊗n}p>0`, `q_x=Σp_x²/m`, `Λ_n=E_q[a]/n`, define `η=1−q_x`, `θ=(nΛ_n/η−1)/(n−1)∈[0,1]` for `n≥2`. Then
```
E_{3/2} = pᵀW_{s^{3/2}}^{⊗n}p ≤ m F_n ,
F_n = q_x + η[(1−θ)√s + θ s^{n/2}] ,                            (n≥2)
F_1 = q_x + η√s ,                                              (n=1)
D_{3/2} ≤ B_LP := L_n + 2 ln F_n .
```
*Proof.* Let `Z=W_s^{⊗n}(X,Y)` under `p⊗p`. `Z=1` on `X=Y`, whose p⊗p-mass is `Σp_x²=m q_x`; otherwise either `Z=0` (incompatible) or `Z=s^a` with `1≤a≤n`. Put `Q_a=Pr[a(X,Y)=a, X≠Y]` for `a=1..n`. Then
`Σ_{a≥1}s^aQ_a=mη=:U` and `Σ_{a≥1}a s^aQ_a=E_{p⊗p}[aZ]=nΛ_n m=:V`
(the last because `q=p_xp_yZ/m` and `E_q[a]=nΛ_n`). Hence `W_a:=s^aQ_a/U` is a probability on `{1,...,n}` with mean `V/U=nΛ_n/η=:μ∈[1,n]` (`a≥1` on the event gives `nΛ_n≥η`, and `a≤n` gives `nΛ_n≤nη`). The function `a↦s^{a/2}` is convex (base `√s<1`), so for every `a∈[1,n]`,
`s^{a/2} ≤ (n−a)/(n−1)·s^{1/2} + (a−1)/(n−1)·s^{n/2}`.
Multiplying by `U W_a` and summing gives `Σ_{a≥1}s^{3a/2}Q_a ≤ U[(1−θ)√s+θ s^{n/2}]` with `θ=(μ−1)/(n−1)`. Adding the diagonal term `m q_x` yields `E_{3/2}≤mF_n`. `n=1` is immediate (`a∈{0,1}`). The `D_{3/2}` form follows by `D_{3/2}=2ln(E_{3/2}/m^{3/2})=2ln(E_{3/2}/m)+L_n`. ∎

**Sharpness check (`02_renyi_lp_bound.py` → `outputs/02_renyi_lp_bound.json`).** At every non-crystal point an independent LP (`linprog`, variables `Q_a`, equality constraints for `U,V`) gives the same maximum to `5.6e−17`. `mF_n` equals the actual `E_{3/2}` exactly for all n=1 and n=2 rows (relative difference ≤1.9e−16; because `a` has only 1 or 2 off-diagonal values), and at n=3 is 0.13–0.16% above actual (`p*`: actual `.02609318`, bound `.02613474`; `S62`: `.02584661` vs `.02588393`; `S65`: `.02575097` vs `.02578391`). Adding the observed second moment `E_q[a²]` would make the LP exact at n=3 (three unknowns), but the first-moment bound is already sufficient for the criterion below.

**Corollary** (from `D_{3/2}≥D_1=I_q` and `B_LP`): `F_n≥s^{nΛ_n/2}`; verified on all 25 rows (min gap 0 at crystals).

---

## 4. `RENYI-LP`: the reduced sufficient inequality and its status

Combining Lemma LP with RENYI(3/2):
```
RENYI-LP(n,s,p):   8 n Δ_n ≥ L_n + 2 ln F_n(q_x,Λ_n,s,n) .
```
- It implies RENYI(3/2) which implies TRMI(1/8).
- `margin := 8nΔ−B_LP` on exact points: n=1 s=.6 `+1.569563`; n=2 s=.6 `+0.666327`; p* `+0.515857`; S65 `+0.270233`; **S62 `+0.011765`** (tightest); all computed window rows positive; crystals negative (`0−L_n`). Extended local scan: all 248 n=2 points have LP margin ≥`+0.437236`; all 70 n=3 points ≥`+0.569430`; 0 violations.
- **Why not proved:** RENYI-LP is an inequality among `(nΔ,L_n,q_x,Λ_n)`. The all-n universal bounds of phases 1–2 are far from implying it at the tight point S62: phase-1 gives `nΔ≥ln(1/q_x)=0.35527` and `nΔ≥−ln(1−Λ)=0.18410`; Schur–Horn gives `nΔ≥H(π)−L_n=0.26843`; the required value is `B_LP/8=0.417566` (actual `nΔ=.419036`). So the missing content is genuinely a stronger global-minimizer entropy lower bound, not a rearrangement of known inequalities.
- RENYI-LP is **exact/necessary** for RENYI at n≤2 (because `B_LP=D_{3/2}` there) and nearly necessary at n=3 (bound gap ≤`.0032` in D, i.e. ≤`.0004` in `nΔ`). Thus at n≤3, proving RENYI-LP is essentially equivalent to proving RENYI(3/2) at that n.

---

## 5. PSD / interpolation / Schur-power / log-Sobolev / HGR analysis (negative or insufficient routes)

1. **PSD of `W_t`, `t=s^{3/2}`.** `W_t` has circulant eigenvalues `1+2t cos(2πk/7)`, `k=0,1,2,3`; the minimum is `1−1.8019377t>0` iff `t<u1=0.554958` i.e. `s<u1^{2/3}=0.675316`. At s=.6: min eigenvalue one-coordinate `.162535`, and `.162535^n` for tensor (`n=2 .026418`, `n=3 .004294`). Since `s≤3/5` gives `t≤.464758`, `W_t` is positive definite on and beyond the window. But PSD alone cannot select the window endpoint 3/5 (it remains PSD until .6753, where branch/crystal behaviour already changes); it is not the missing ingredient by itself.
2. **PSD gives lower bounds, not upper bounds on `E_{3/2}`.** `W_t=(1+2t)/7·J+P`, `P⪰0` (constant row sum), so `E_{3/2}≥((1+2t)/7)^n` (at S62 n=3 `.02093` vs actual `.025847`); operator norm gives `E_{3/2}≤(1+2t)^n‖p‖²=(1+2t)^n m q_x`, which is `>m` at all points (e.g. S62 `.1445` vs `m=.0287`), useless. PSD Gram/Cauchy only gives the same lower bound.
3. **Hölder/log-convex interpolation of moments.** For `α∈[1,2]`, `α↦ln E_α` is convex and `D_α` is nondecreasing; interpolating `α=1` and `α=2` gives only `D_{3/2}≤D_2=ln(1+χ²)` (the S8 bound, fails S62). PSD at `α=1` supplies no moment upper beyond `E_{3/2}≤m`; higher PSD moments (`W_{s^α}⪰0` for `α≥α0(s)=ln u1/ln s≈1.1539` at s=.6) give lower bounds `E_α≥((1+2s^α)/7)^n`, not upper bounds. No interpolation inequality for fractional Schur powers `W_s=(W_t)^{∘(2/3)}` is available: `W_s` is indefinite for `s>u1` (min eigenvalue `1−1.8019s<0`), so the Schur product theorem/Löwner order cannot be transferred from `W_t`.
4. **Entrywise bounds.** `E_{3/2}≤m` → `D_{3/2}≤L_n` fails to reach `8nΔ` at S62 (`L=3.5496>3.3523`). Chord bound `Z^{3/2}≤√s Z` on compatible `Z≤s` gives `E_{3/2}≤m(q_x+(1−q_x)√s)` and `D≤L+2ln(chordfactor)`: at S62 `3.410093>3.352290` (fails by .057802); the LP refinement using `Λ_n` is exactly what repairs this to `3.340525` (passes by .011765).
5. **Spectral gap/LSI/SDPI and HGR** (recalled from phase 2, unchanged): K reducible on all computed non-crystal minimisers (eigenvalue 1 mult 2 at n=1,p*, 3 at n=2,S62, 6 at S65), standard gap 0; within-class gaps shrink `.0758→.01144→.001669` (n=1→2→p*); no n-uniform Poincaré/LSI/SDPI. `W_s` is MTP2 in no vertex order (0/5040); standard FKG/Griffiths/HGR lattice route unavailable. KKT+SOSC gives only quadratic association `K_T⪰0`; it is already true at S62/S65 and does not produce the required entropy bound.
6. **Outside-support copositivity.** Global minimality is equivalent to KKT + copositivity of `W_s^{⊗n}−m_n(s)J^{⊗n}`; its within-support block is `K_T⪰0` (local SOSC), and 2-point cuts are automatic for m≤1/2. No quantitative entropy consequence was derived from the outside-support cuts; the LP bound uses only the distributional identity for `a(X,Y)`, not copositivity. This remains the only route to a genuinely global entropy lower bound beyond KKT/SOSC.

---

## 6. KKT/SOSC scans

`03_local_kkt_renyi_scan.py` (phase-0 optimizer helpers, read-only; writes only this member's outputs):
- n=2, s=3/5: 248 distinct local KKT/SOSC points; min RENYI(3/2) ratio `1.199269`, 0 violations; min TRMI ratio `.152143`, 0 violations; min LP margin `+0.437236`, 0 LP violations.
- n=3, s=3/5: 70 distinct local KKT/SOSC points; min RENYI(3/2) ratio `1.172293`, 0 violations; min TRMI ratio `.148446`, 0 violations; min LP margin `+0.569430`, 0 LP violations.
- Combined with exact S62 (`1.004390`), S65 (`1.081989`), and phase-0/1 scans (0 TRMI violations): no local KKT/SOSC counterexample to RENYI(3/2) or TRMI(1/8). The smallest observed RENYI ratio is S62's `1.004390` (margin .00439, only 0.44% of threshold); RENYI(3/2) could in principle still be a KKT/SOSC consequence, but any such proof has essentially no slack at S62.

---

## 7. Exact missing step and least falsifiers

**Missing all-n lemma (primary):** prove RENYI-LP (or directly RENYI(3/2), or TRMI(1/8)) for all `n≥1`, `s∈[u1,3/5]`, all global minimisers, with no crystal minimisers; i.e.
```
8 n Δ_n ≥ L_n + 2 ln F_n(q_x,Λ_n,s,n)      [implies RENYI(3/2) ⇒ TRMI(1/8)],
```
or the equivalent physical statement `D_{3/2}(q‖p⊗p) ≤ 8nΔ_n`.
**What is missing:** a lower bound on entropy `H(p)` (or `nΔ`) beyond the cap/collision bounds, in terms of `L_n, q_x, Λ_n`; at S62 the known universal bounds give ≤0.355 whereas `0.4176` is required. RENYI-LP is exact for n≤2 and tight to 0.4% at n=3, so the missing content is concentrated exactly at the n=3/S62-type points; crystals (n=2 s=.7–.9, s=1) violate it, so non-crystallinity on the window must also be proved (open as in phase 1).

**Least falsifiers.**
- A certified-global window minimiser with `8nΔ<D_{3/2}` (refutes RENYI(3/2) and TRMI); or a certified-global minimiser with `8nΔ<B_LP` (refutes RENYI-LP only, not necessarily RENYI).
- An exact crystal global minimiser at any `s∈(u1,3/5]` (kills all three).
- A proof of `H(p)≥(9/8)L_n` would settle the crude entrywise route but is false at S62; a proof of S8 would settle RENYI but is false at S62 too. Any proof must survive S62's narrow margin; a KKT/SOSC counterexample search found none.

---

## 8. Artifacts and reproduction

All paths under `runs/phase4/pod_e_entropy/members/c7-e-w3/`. Read-only inputs: phase-0 w4 `n1_exact.json`, `n2_exact.json`, `alpha_n2.json`; prior exact checker `research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py` (S62/S65/S87,N87 supports); phase-0 w1 `entropy_lib.py`, `opt_lib.py` (imported read-only by `03`); phase-2 w3 `01_spectral_probe.json` (for q_x,Λ,m).

| file | content |
|---|---|
| `scripts/01_renyi_probe.py` → `outputs/01_renyi_probe.json` | RENYI(α) verification on n=1 exact, n=2 exact, p*, S62/S65, crystals; D_{3/2}, D_2, E_{3/2}/m, PSD check of W_t, α* thresholds, H≥9/8L, entrywise E≤m |
| `scripts/02_renyi_lp_bound.py` → `outputs/02_renyi_lp_bound.json` | Lemma LP closed form vs independent linprog; chord bound; LP margin `8nΔ−B_LP`; corollary `F_n≥s^{nΛ/2}` |
| `scripts/03_local_kkt_renyi_scan.py` → `outputs/03_local_kkt_renyi_scan.json`, `outputs/03_run.log` | extended 248+70 local KKT/SOSC scan for RENYI(3/2), TRMI(1/8), LP criterion (0 violations) |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run from `scripts/` with the pinned interpreter:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_renyi_probe.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_renyi_lp_bound.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_local_kkt_renyi_scan.py
```
Python 3.15, numpy/scipy; no pycache, no network, no writes outside this member dir. `03` imports read-only phase-0 helpers; no prior-phase files modified.

---

## 9. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| RENYI(3/2) `8nΔ≥D_{3/2}` holds on all computed non-crystal exact points, including S62 (`1.004390`) and S65 (`1.081989`); fails crystals; S62 α*=1.693414985 | numeric on exact weights/support | `01_renyi_probe.json` |
| `W_t`, `t=s^{3/2}`, is positive definite for `s≤u1^{2/3}=0.675316` (hence on `[u1,3/5]`); min eig at s=.6 `.162535` (n=1), `.026418` (n=2), `.004294` (n=3); PSD lower bound `E≥((1+2t)/7)^n`, operator-norm upper trivial | exact/numeric | §5; `01_renyi_probe.json` |
| Lemma LP: `E_{3/2}≤mF_n`, `D_{3/2}≤B_LP=L_n+2lnF_n`, `F_n= q_x+(1−q_x)[(1−θ)√s+θs^{n/2}]`, `θ=(nΛ/η−1)/(n−1)` | proved all n/all p (convexity chord); exact n=1,2; ≤.16% n=3; matches linprog 5.6e−17 | §3; `02_renyi_lp_bound.json` |
| Corollary `F_n≥s^{nΛ/2}` | proved from LP bound + Rényi monotonicity; verified all rows | §3; `02_renyi_lp_bound.json` |
| RENYI-LP criterion `8nΔ≥B_LP` holds at all computed exact non-crystal points and all 248+70 local KKT/SOSC points; tightest S62 margin +.011765 | numeric/exact identities | §4, §6; `02`, `03` |
| RENYI-LP not implied by phase-1 universal bounds (S62: known lower nΔ `.3553`/.1841/.2684 vs required `.4176`) | numeric at exact S62 | §4 |
| Chord bound fails S62 by −.057802; S8 fails S62 by −.002535; H≥9/8L fails S62 by −.024663; entrywise D≤L insufficient | numeric/exact | §5; `01`, `02` |
| All-n proof of RENYI(3/2), RENYI-LP or TRMI(1/8); global counterexample/certificate | **OPEN** | §7 |
| Any Θ(C7) corridor movement | **none** | — |
