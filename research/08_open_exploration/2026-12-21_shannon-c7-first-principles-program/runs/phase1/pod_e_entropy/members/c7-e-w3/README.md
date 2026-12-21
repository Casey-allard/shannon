# c7-e-w3 — Phase 1: what global minimality yields for TRMI / EOH, all-n lemmas, and the exact missing step

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, task `task-53`) |
| Phase-1 target | theoretical proof structure for global-minimizer entropy inequalities TRMI/EOH |
| Status | `partial` — new universal all-n lemmas proved; a non-crystallinity short-cut is **refuted/closed** (direction error corrected); improved conditional implications; no all-n proof of TRMI(1/8) or EOH(9/20,1/2); exact missing step isolated |
| Corridor | unchanged; **no Θ(C7) bound is claimed.** All Θ values below are **conditional** on unproved all-n hypotheses. |

---

## 0. Outcome in one screen

1. **Proved all-n (in fact all-`p`) universal lemmas.** For every `n≥1`, every `s>0`, every probability `p` (with `m:=pᵀW_s^{⊗n}p`, `q=ppW/m`, `q_x=‖p‖²/m=Pr_q[X=Y]`, `η=1−q_x=Pr_q[a≥1]`, `Λ=E_q[a]/n`, `Δ=(H(p)+ln m)/n`):
   - **Cap-defect KL identity:** `nΔ = Σ_x p_x ln(m/p_x) = E_p[−ln K_{xx}]` (for stationary points `p_x=mK_{xx}`; algebraically `H(p)+ln m`).
   - **`η ≥ Λ`**, hence `q_x ≤ 1−Λ`, `‖p‖² ≤ m(1−Λ)`, and
     **`Δ_n ≥ (1/n) ln(1/q_x) ≥ −(1/n) ln(1−Λ_n) ≥ Λ_n/n`**.
   - **Variance bounds:** `(nΛ)²(1/η−1) ≤ Var_q(a) ≤ n²Λ(1−Λ)`.
   All pass on the 28 read-only phase-0 rows (`n=1,2,3`) and on exact strict-local KKT points `S62/S65`.
2. **New all-n envelope linking `I_q`, `Λ`, and `m`.** Since `m_n(s) ≤ m_1(s)^n` (product of a 1-coordinate minimiser) and `m_n(s) ≥ m_n(u1)=ϑ^{−n}`:
   ```
   L1(s) := −ln m_1(s) ≤ (1/n) ln(1/m_n(s)) ≤ ln ϑ,
   L1(s) − Λ_n(s) ln(1/s) ≤ I_q/n ≤ ln ϑ − Λ_n(s) ln(1/s),
   I_q/n ≥ c_I(s) := L1(s) − ln(1/s)   (≥ ln(ϑ u1)=0.610399; =0.670308 at s=3/5).
   ```
   This is an all-n two-sided affine envelope in `Λ`, and pointwise improves the phase-0 constant `I_q/n ≥ L0=0.610399` (e.g. `0.670308` at `s=3/5`).
3. **Non-crystallinity: a tempting short-cut is closed (corrected).** To exclude every uniform maximum-code global minimiser from `m_n(s)≤m_k(s)^{n/k}` one needs `m_k(s)^{1/k}<1/α_n^{1/n}` for large `n`, hence `m_k(s)^{1/k}<1/Θ`, i.e. an **upper** bound `Θ<1/m_k(s)^{1/k}`. Every feasible base satisfies `m_k(s)^{1/k}≥1/ϑ` (from `m_n(s)≥m_n(u1)=ϑ^{−n}`), so `1/m_k(s)^{1/k}≤ϑ`; the known corridor only gives `Θ≥Θ_lo`. At `s=3/5` already `1/m_1(3/5)=101/31=3.2580645<Θ_lo=3.2588408≤Θ`, so `m_1(s)^n>1/α_n` for large `n`: the comparison fails in the direction needed. **Non-crystallinity on `(u1,1)` remains OPEN**; it would require a new upper bound `Θ<1/m_k(s)^{1/k}` (the target itself) or a different second-variation/global argument. (An earlier draft of this note claimed a valid `s_c=0.59938` interval; that was the reversed inequality and is retracted.)
4. **What global minimality yields beyond KKT (exact structural statement).** The global minimization `p∈Argmin m_n(s)` is equivalent to **copositivity** of `C:=W_s^{⊗n}−m_n(s)J^{⊗n}` on `R_+^{7^n}`. The within-support part of this condition is exactly `K_T⪰0` (second-order/local SOSC at `p`, already implied by local minimality, and obtained from all positive reweightings `r=p f/E_p f`). Hence **positive reweighting / symmetry averaging / conditioning inside the support cannot distinguish global from second-order local minimizers**. The genuinely global content is only against distributions putting mass outside `supp p`.
   - Every 2-point copositivity cut is automatic for `m≤1/2` (`|W_{uv}−m|≤1−m`), so any useful global cut needs support ≥3.
   - Empirically TRMI(1/8) holds at **all** 15 first-order KKT points at `n=1,s=3/5` (min ratio `0.291527`) and at the exact strict-local KKT `S62/S65` (`0.127298/0.137190 > 1/8`), while EOH fails there (`0.340542/0.358362 < 0.45`). Thus **TRMI may be provable from KKT + second-order structure; EOH definitely needs the outside-support global copositivity**.
5. **Conditional implications (improved; NOT Θ bounds).**
   - **TRMI(1/8) on `[u1,3/5]`** + all-n envelope gives, via the new **direct Λ route** `F_s(x)+βx ln(1/s) ≥ β L1(s)`,
     `Λ_n(s) ≥ x_β(s)` with `x_{1/8}(u1)=0.032724`, `x_{1/8}(3/5)=0.031492`, and
     **`Θ(C7) ≤ ϑ exp(−∫_{u1}^{3/5} x_{1/8}(s) ds/s) = 3.3093664483`**
     (was `3.3140073572` in phase 0; the s-dependent entropy-floor route gives `3.3137856528`). For TRMI(1/7): `3.3078383416`.
   - **EOH(9/20,1/2) + non-crystallinity on `[14/25,3/5]`** + the exact s-dependent integral gives
     **`Θ(C7) ≤ ϑ exp(−∫_{14/25}^{3/5} x_0(s) ds/s) = 3.3165633946`**
     (phase-0 constant-floor `3.3165802608`); `x_0∈[0.004749439,0.004898177]`, TRMI implies a much stronger `Λ` floor `≈0.0315`. Both candidates still need their separate all-n hypotheses, including non-crystallinity (TRMI itself fails at a crystal: `Δ=0`, `I_q=lnα_n>0`).
6. **Exact missing step.** No all-n proof of TRMI(1/8) or EOH(9/20,1/2) was obtained. In the compact form `nΔ = E_p[−ln K_{xx}]`, both are statements that the **entropy redundancy above the thermodynamic/cap value** `H(p)−(−ln m_n)=E_p[−ln(p_x/m)]` controls `I_q` or `Λ` at every global minimizer. The universal inequalities only give `E_p[−ln(p_x/m)] ≥ −ln(1−Λ)/n ≈ Λ/n` (constant `1/n`), so an `n`-independent EOH/TRMI constant must come from a genuinely new global-minimality inequality (outside-support copositivity, or KKT+SOSC structure of `W_s^{⊗n}` for TRMI). Details in §7.

---

## 1. Definitions used (unchanged from Phase 0; natural logs)

`W_s=I+sA(C7)` on `Z7`; `W^{(n)}_s=W_s^{⊗n}`; `W^{(n)}_s(x,y)=s^{a(x,y)}` if every coordinate is equal or adjacent, else `0`, with `a(x,y)=#{i:x_i~_{C7}y_i}`.
`m_n(s)=min_{p∈Δ(V_n)} pᵀW^{(n)}_sp`; `Argmin_n(s)` = global minimisers.
For `p∈Argmin_n(s)`: `q(x,y)=p_xp_yW^{(n)}_s(x,y)/m_n(s)` (marginals `p`, reversible kernel `K_{xy}=p_yW_{xy}/m_n(s)`), `Λ_n(s;p)=E_q[a]/n`, `Δ_n(s;p)=(H(p)+ln m_n(s))/n`, `I_q(X;Y)=2H(p)−H(q)=E_q[ln(W/m)]=nΛ_n ln s−ln m_n`, `H(Y|X)=H(p)−I_q=n(Δ_n+Λ_n ln(1/s))`, `q_x=‖p‖²/m_n=Pr_q[X=Y]`, `η=1−q_x=Pr_q[a≥1]`, `F_s(x)=h_2(x)+x ln(2s)`.
Recall `u1=0.5549581320873712`, `ϑ=3.3176672073940954`, `Θ_lo=3.2588407547461085`, `m_n(u1)=ϑ^{−n}`, `m_1(u1)=1/ϑ`.
Candidates: **TRMI(β)** `Δ_n≥β I_q/n` (target `β=1/8`, `s∈[u1,3/5]`), **EOH(c,α)** `Δ_n≥cΛ_n^α` (target `c=9/20, α=1/2`, `s∈[14/25,3/5]`).

---

## 2. New exact identities and all-n universal lemmas

### 2.1 Lemma U0 (cap-defect KL identity)

For every `p∈Δ(V_n)` and `m:=pᵀW_s^{⊗n}p>0`,
```
nΔ(p) := H(p)+ln m = Σ_x p_x ln(m/p_x) = D(p ‖ m·1)   (with the non-normalised reference m·1),
```
and if `p` is a stationary point of `pᵀW p` on its support (`(Wp)_x=m` there), then `K_{xx}=p_x/m`, so
```
nΔ(p) = E_p[−ln K_{xx}] = E_p[−ln Pr(Y=X | X=x)] ≥ 0  (since p_x ≤ m).
```
*Proof:* `H+ln m=−Σp ln p+ln m=Σp ln(m/p)=−Σp ln K_{xx}`. ∎
This rewrites both candidates as bounds on the mean log return probability `E_p[−ln K_{xx}]`.

### 2.2 Lemma U1 (universal all-n lower bounds from marginal collisions)

For every `n≥1`, `s>0`, every probability `p` with `m=pᵀW_s^{⊗n}p`, `q=ppW/m`, `q_x=Σp_x²/m`, `η=1−q_x`, `Λ=E_q[a]/n`:
```
q_x = Pr_q[X=Y] = Pr_q[a=0],     η = Pr_q[a≥1],
η ≥ Λ,                            q_x ≤ 1−Λ,
Δ(p) ≥ (1/n) ln(1/q_x) ≥ −(1/n) ln(1−Λ) ≥ Λ/n,
‖p‖² = m q_x ≤ m(1−Λ),
(nΛ)² (1/η − 1) ≤ Var_q(a) ≤ n²Λ(1−Λ).
```
*Proof.* `q(x,x)=p_x²/m`, so `q_x=Pr_q[X=Y]`; compatibility `x_i=y_i` or `x_i~y_i` gives `a=0 ⇔ X=Y`, hence `η=Pr_q[a≥1]`. Since `0≤a≤n`, `nΛ=E[a]≤n Pr[a≥1]=nη`, giving `η≥Λ` and `q_x≤1−Λ`. Next `H(p)−H2(p)≥0` with `H2=−ln‖p‖²` and `H2−ln m=ln(1/q_x)` gives `nΔ=H(p)−(−ln m) ≥ H2−(−ln m)=ln(1/q_x)`. Monotonicity of `−ln(1−x)` and `−ln(1−x)≥x` on `[0,1)` gives the chain. The collision bound is `q_x≤1−Λ`; the variance lower bound is Cauchy–Schwarz on `{a≥1}`: `E[a²] ≥ (E[a])²/η`, `Var=E[a²]−(nΛ)²`; the upper bound is `E[a²]≤nE[a]=n²Λ`. ∎
These hold for **all** distributions, not only minimisers (verified on all 28 phase-0 rows; see §4).

### 2.3 Lemma U2 (all-n `I_q`–`Λ` envelope and `L` range)

For every `n≥1`, `s∈[u1,1]`, every global minimiser `p`:
```
L1(s) := −ln m_1(s)  ≤  L_n(s)/n := −(1/n) ln m_n(s)  ≤  ln ϑ ,
L1(s) − Λ_n(s) ln(1/s)  ≤  I_q/n  ≤  ln ϑ − Λ_n(s) ln(1/s) ,                       (U2a)
I_q/n ≥ c_I(s) := L1(s) − ln(1/s) ≥ L0 := ln(ϑ u1) = 0.6103992818 .                (U2b)
```
*Proof.* Test the `n`-fold product of a 1-coordinate minimiser: `m_n(s)≤m_1(s)^n`, so `L_n/n≥L1(s)`. Monotonicity `m_n(s)≥m_n(u1)=ϑ^{−n}` gives `L_n/n≤lnϑ`. Then use `I_q/n = Λ ln s + L_n/n = L_n/n − Λ ln(1/s)` and `0≤Λ≤1`. ∎
On the window `[u1,3/5]`, `c_I(s)` increases from `0.610399` (`s=u1`) to `0.670308` (`s=3/5`). The phase-0 bound `I_q/n≥L0` is the endpoint value; (U2a) is an all-n two-sided affine envelope in `Λ` and is numerically tight on the n=1,2,3 rows.

### 2.4 Non-crystallinity by competitor product vs code: exact direction (closed direction)

A uniform maximum-code law is a global minimiser iff `m_n(s)=1/α_n`. A product competitor gives only an **upper** bound `m_n(s)≤m_k(s)^{n/k}`. To conclude `m_n(s)<1/α_n` from this upper bound one needs
```
m_k(s)^{n/k} < 1/α_n   for large n,
⇔  m_k(s)^{1/k} < α_n^{-1/n} for large n.
Since α_n^{1/n} → Θ, α_n^{-1/n} → 1/Θ (and α_n^{1/n}≤Θ for all n), so a sufficient condition is
       m_k(s)^{1/k} < 1/Θ      ⇔      Θ < 1/m_k(s)^{1/k}     (an UPPER bound on Θ !).
```
What is known: `m_n(s)≥m_n(u1)=ϑ^{−n}` for `s≥u1`, hence every feasible base satisfies `m_k(s)^{1/k}≥1/ϑ`, i.e. `1/m_k(s)^{1/k}≤ϑ`. The corridor `Θ_lo≤Θ≤ϑ` gives no upper bound below `ϑ`, so **no product-vs-code comparison can prove non-crystallinity on `(u1,1)` from the known corridor**. At `s=3/5`:
- `k=1`: `m_1=31/101=0.3069307`, `1/m_1=101/31=3.2580645 < Θ_lo=3.2588408≤Θ`, so `m_1(s)^n>1/α_n` eventually — the comparison fails in the required direction.
- `k=2`: `m_2^{1/2}=0.305343…`, `1/m_2^{1/2}=3.274606…`; `k=3`: `1/m_3^{1/3}=3.276175…`. These thresholds are below `ϑ=3.317667`; the comparison would only work if one proved the new upper bound `Θ<3.2746` (resp. `3.2762`), which is of the same type as the target.
At `s=u1`, `m_1=1/ϑ` and `m_n(u1)=ϑ^{−n}`; a crystal tie occurs only on the equality branch `α_n^{1/n}=ϑ` for some `n`, so the comparison is at the boundary and gives no strict exclusion either.

**Status:** non-crystallinity of global minimisers on `(u1,1)` is **open**. Any proof must use more than `m_n≤m_k^{n/k}` and the current `Θ` corridor; it could come from a second-variation/copositivity argument at the crystal, or from an upper bound on `Θ` (circular for the target). This is recorded as a closed direction, not a lemma.

---

## 3. What global minimality actually yields beyond KKT

### 3.1 First-order KKT and the planted pair

At any KKT point `p` (in particular a global minimiser) with value `m=pᵀWp`:
`(Wp)_x=m` on `supp p`, `(Wp)_x≥m` off support; hence `K 1=1` on `supp p`, `q` has both marginals `p` and is reversible (`p_xK_{xy}=p_yK_{yx}`); `p_x≤m` because `W_{xx}=1`; `q_x=‖p‖²/m`, `K_{xx}=p_x/m`, `nΔ=E_p[−ln K_{xx}]` (Lemma U0).
On `T={f:E_pf=0}` `K` is self-adjoint; write its eigenvalues `λ_j`.

### 3.2 Second-order/within-support content = `K_T⪰0`; positive reweighting gives nothing more

For `r=pf/E_pf` (`f≥0` on `supp p`), `rᵀWr=m E_q[f(X)f(Y)]/(E_pf)²`, and
`E_q[f(X)f(Y)]−(E_pf)² = ⟨f−E_pf,K(f−E_pf)⟩_p`.
Hence global minimality over distributions supported on `supp p` is **equivalent** to `K_T⪰0`. This is exactly the second-order tangent condition at `p` (in `f`-coordinates `v=pf`), and it already holds at every local minimum on the support face, including `S62/S65` that violate EOH. Therefore:
- positive reweightings `p→pf/E_pf`, within-support perturbations, and second-order tests **cannot** yield an inequality that fails only at local minima (like EOH);
- any genuinely global input must come from distributions putting mass **outside** `supp p`.

### 3.3 Global minimality = copositivity of `W^{(n)}−mJ`; outside-support cuts

Since `rᵀJr=(Σr)²=1` for `r∈Δ`, `p` is a global minimiser iff `p∈Argmin` KKT **and** `C:=W^{(n)}−mJ` is copositive on `R_+^{7^n}` (equivalently `rᵀW^{(n)}r≥m` for all `r≥0`). The within-support block is equivalent to `K_T⪰0` (§3.2). For the outside part:
- **2-point cuts are automatic.** For any `u,v`, the 2×2 principal submatrix of `C` is `[[1−m, W_{uv}−m],[W_{uv}−m, 1−m]]`; since `0≤W_{uv}≤1` and `m≤1/α_n≤1/3<1/2`, `|W_{uv}−m|≤1−m`, so it is copositive. Thus no 2-point copositivity cut can ever be the missing ingredient.
- Any useful outside-support cut needs support size `≥3` and encodes `p`'s impossibility of being improved by a distant competitor family. None of the entropy identities below automatically produces such a cut.

### 3.4 Symmetry/permutation averaging and conditioning/marginal laws (negative diagnostics)

- **Averaging:** for any automorphism `g` (coordinate permutations, translations), `g·p` is again a global minimiser, and for any convex combination `r=Σλ_g g·p`, `rᵀWr≥m` holds because `r∈Δ` and `m` is the global minimum. Writing `rᵀWr=m+½Σλ_gλ_h(gp−hp)ᵀW(gp−hp)` gives only inequalities on differences of symmetry copies; no entropy term appears because `H(r)` is not constrained by global minimality.
- **Conditioning/chain rule:** `H(p)=H(Y|X)+I_q`, `H(Y|X)=n(Δ+Λln(1/s))`, `nΔ=H(Y|X)−nΛln(1/s)`. The conditional kernel is `Y|X=x ∼ K_{x·}` on `supp p`; there is no lower bound on `H(Y|X)` from KKT beyond `0` (or `nΛln(1/s)` from `Δ≥0`). Marginal laws give only the collision inequalities of Lemma U1; arbitrary marginal conditioning does not preserve global minimality in `n−1` coordinates.
- **Explicit competitor families:** `m_n(s)≤m_1(s)^n`, `m_n(s)≤m_k(s)^{n/k}`, `m_n(s)≤1/α_n`, `m_n(s)≤((1+2s)/7)^n`. The first gives Lemma U2; the comparison with `1/α_n` is analyzed in §2.4.

---

## 4. Finite-data verification of the new all-n lemmas

Source: read-only phase-0 `members/c7-e-w1/outputs/inequality_tests.json` (28 rows: `n=1,2,3`, window and outside-window points; fields `m,Delta,Lambda,Iq,qx,Vara,H`). `scripts/01_global_minimizer_lemmas.py` → `outputs/01_global_minimizer_lemmas.json`.

| check (all n rows) | failures | worst margin |
|---|---:|---:|
| identity `I_q/n = Λ ln s + (1/n)ln(1/m)` | max abs err `2.2e−16` | — |
| `Δ ≥ ln(1/q_x)/n` | 0 | `−2.2e−16` (rounding, equality at s=1) |
| `Δ ≥ −ln(1−Λ)/n ≥ Λ/n` | 0 | `−2.2e−16` |
| `η ≥ Λ` | 0 | `−1.1e−16` |
| `q_x ≤ 1−Λ` (equiv. `‖p‖²≤m(1−Λ)`) | 0 | `−1.1e−16` |
| `L1(s)−Λln(1/s) ≤ I_q/n ≤ lnϑ−Λln(1/s)` | 0 | `−2.2e−16` |
| `L1(s) ≤ L/n ≤ lnϑ` | 0 | `−1.3e−16` |
| `(nΛ)²(1/η−1) ≤ Var_q(a) ≤ n²Λ(1−Λ)` | 0 | `−8.3e−17`, `−2.8e−17` |

Exact strict-local KKT points from phase-0 w4 (`outputs/kkt_counterexample_eoh.json`): `S62` has `Δ=0.139679, Λ=0.168236`, so the universal bound is `−ln(1−Λ)/3=0.061402`, margin `+0.078276`; `S65`: bound `0.064204`, margin `+0.085794`. EOH ratios there are `0.340542, 0.358362 <.45`; TRMI ratios (phase-1 w2 verification) are `0.127298, 0.137190 >1/8`.
`n=1` exhaustive first-order KKT enumeration at `s=3/5` (`scripts/03_n1_kkt_scan.py`): 15 KKT supports (7 second-order local), all satisfy TRMI (`min Δ/(I_q/n)=0.291527`, attained at a saddle with `λ_min(W_tan)=−0.0812`) and EOH (`min=0.689267`). So at `n=1` neither inequality needs global minimality; at `n=3` only EOH has local KKT counterexamples.

Candidate `Δn/√Λn` and TRMI ratios among window global candidates (upper bounds on admissible constants, only as good as the global status of the points):
`n=1` exact global: min TRMI ratio `0.309380` (at `u1`), min EOH ratio `0.678670` (`u1`);
`n=2` exact KKT + G2 bracket: `0.163601`, `0.468871` (both at `s=3/5`);
`n=3` saved `p*` (global status open): `0.145288`, `0.452159` (at `s=3/5`).
The worst ratios decrease with `n`; whether the TRMI limit is above `1/8` or the EOH limit above `0.45` is not known.

---

## 5. Conditional implications and improved conditional Θ values (NOT bounds)

`scripts/02_conditional_implications.py` → `outputs/02_conditional_implications.json`. All numbers in this section are **conditional on the stated unproved hypothesis**; they are not Θ bounds.

### 5.1 TRMI: two routes to a Λ floor

Assume **TRMI(β)** holds for all `n`, all `s∈[u1,3/5]`. Then for a global minimiser:
```
Δ ≤ F_s(Λ)                      (proved reverse entropy-slope envelope)
Δ ≥ β I_q/n ≥ β(L_n/n − Λ ln(1/s)) ≥ β(L1(s) − Λ ln(1/s))     (by (U2a))
⇒ G_s(Λ) := F_s(Λ) + β Λ ln(1/s) ≥ β L1(s) .                  (5.1)
```
`G_s` is increasing on `[0,2s/(1+2s)]`, and the smallest positive root `x_β(s)` of (5.1) satisfies `G_s(x)≥βL1(s)` for all `x∈[x_β(s),1]` (checked on a dense grid in the script). Hence
**`Λ_n(s;p) ≥ x_β(s) > 0` for every global minimiser and every `n`**, and R30-1 gives
```
Θ(C7) ≤ ϑ exp( −∫_{u1}^{3/5} x_β(s) ds/s ) .                  (5.2)
```
Numerical values (β=1/8):
| s | L1(s) | c_I(s) | β c_I(s) | x_ent(s) (from `F_s(x)=βc_I`) | x_dir(s) (from (5.1)) |
|---:|---:|---:|---:|---:|---:|
| u1 | 1.199262 | 0.610399 | 0.076300 | 0.014271 | 0.032724 |
| 0.56 | 1.197146 | 0.617327 | 0.077166 | 0.014471 | 0.033062 |
| 0.58 | 1.188969 | 0.644241 | 0.080530 | 0.014995 | 0.033331 |
| 0.59 | 1.185008 | 0.657376 | 0.082172 | 0.015284 | 0.032429 |
| 0.60 | 1.181133 | 0.670308 | 0.083788 | 0.015730 | 0.031492 |

Integrals and conditional Θ:
| hypothesis | route | ∫ floor | conditional Θ |
|---|---|---:|---:|
| TRMI(1/8) | direct Λ (5.2) | 0.002505121854 | **3.3093664483** |
| TRMI(1/8) | entropy floor `Δ≥βc_I` then `F_s^{-1}` | 0.001170649969 | 3.3137856528 |
| TRMI(1/8) | phase-0 constant `c=βL0` | 0.001103748534 | 3.3140073572 |
| TRMI(1/7) | direct Λ (5.2) | 0.002966980537 | 3.3078383416 |
| TRMI(1/7) | entropy floor | 0.001381012169 | 3.3130886309 |

At `s=3/5`, using feasible energies at `k=1,2,3` (`m_1=31/101`, `m_2=143104/1534511`, `m_3=2218112/77998197`; any feasible distribution gives an upper bound on `m_k`) gives the **asymptotic** rate lower bound `L_★(3/5)≥max_k L_k/k = 1.1866764` (from `k=3`), raising the pointwise TRMI(1/8) Λ floor at `s=3/5` from `0.031492` to `0.031680` in the large-`n` limit. The integrated bound uses only `k=1`, which is valid pointwise for all `n` and all `s∈[u1,3/5]`.

### 5.2 EOH: exact s-dependent integral

Assume EOH(9/20,1/2) **and** non-crystallinity (`Λ>0`) hold for all `n`, all `s∈[14/25,3/5]`. The smaller positive root of `F_s(x)=0.45√x` is
`x_0(s)`: `0.004898177` at `s=0.56`, `0.004859260` at `0.57`, `0.004821537` at `0.58`, `0.004784948` at `0.59`, `0.004749439` at `s=0.60`.
Integrating the exact `s`-dependent floor gives
```
∫_{14/25}^{3/5} x_0(s) ds/s = 0.0003327628641,
Θ(C7) ≤ ϑ exp(−0.0003327628641) = 3.3165633946   (conditional)
```
(phase-0 constant floor used `x_0(3/5)·ln((3/5)/(14/25))`, giving `3.3165802608`; the exact integral is stronger).
The non-crystallinity clause is a **separate open obligation** (§2.4); no interval where it is automatically proved is available.

**Comparison of floors.** At `s=3/5`: EOH gives `Λ≥0.0047494` and `Δ≥0.45(0.0047494)^{1/2}=0.031006`; TRMI(1/8) gives `Λ≥0.031492` and `Δ≥0.083788`. TRMI is by far the stronger conditional inequality. Neither is proved.

---

## 6. Do the candidate constants/intervals have to shrink?

1. **Universal (all-p) bounds necessarily carry an `n`-factor.** Lemma U1 gives `Δ≥−ln(1−Λ)/n ≈ Λ/n`; the factor `1/n` is forced by the proof and is consistent with the data (`Δ/(−ln(1−Λ)) = 1.26, 1.12, 1.17` for `n=1,2,3` at `s=3/5`, so the bound is far from tight but its `1/n` coefficient cannot be removed by this route). Any `n`-independent EOH/TRMI constant must use more than universal entropy/collision identities.
2. **EOH is not a KKT consequence.** Exact strict-local KKT minima `S62/S65` violate EOH (`0.340542, 0.358362<0.45`). Arbitrary `p` also violate it: delta-neighbour mixtures have `Δ/√Λ→0`. So a proof must use global minimality (specifically outside-support copositivity, §3.3).
3. **TRMI is not refuted by KKT.** All `n=1` first-order KKT points and the exact `n=3` local KKT `S62/S65` satisfy TRMI(1/8) (`0.127298, 0.137190`, tightly); the phase-0 scan found `0/60` TRMI violations at `n=3,s=3/5`. Hence TRMI may need only KKT+SOSC (or a purely algebraic identity), whereas EOH needs full global minimality. A proof of TRMI from `W_s`-structure would be the more promising target, but the constant `1/8` is close to the `S62` ratio `0.1273`, so there is little room: any purely local proof would have to be sharp.
4. **Worst ratios decrease with `n` on the available candidates:** TRMI `0.3094 → 0.1636 → 0.1453`, EOH `0.6787 → 0.4689 → 0.4522` (`n=1→2→3` at the window's worst points). Thus if the `n=3` `p*` is global, the admissible TRMI constant is at most `0.14529` (still >`1/8=0.125`) and EOH at most `0.45216` (still >`0.45`). If the trend continued below `1/8` or `0.45`, the respective candidate would be false; nothing here proves that. Also note the sufficient condition `H(p)≥(1+β)(−ln m_n)` implies TRMI(β) (because `I_q≤−ln m_n`), but it fails at `S62` (`H/L=1.118<1.125`) even though TRMI holds there; it is strictly stronger than TRMI.
5. **No all-n constant from the new identities.** The only universal inequality with an explicit constant is `Δ_n≥−ln(1−Λ_n)/n` (constant `1/n`); all other bounds are envelopes that do not rule out `Λ→0`. Therefore proving TRMI(1/8)/EOH(9/20,1/2) requires a new inequality; this is the isolated missing step.

---

## 7. Exact missing step for TRMI(1/8) and EOH(9/20,1/2)

Using `nΔ=E_p[−ln K_{xx}]` (Lemma U0) and `I_q=H(p)−H(Y|X)`:

- **TRMI(1/8)** is equivalent to
  ```
  E_p[−ln K_{xx}] ≥ (1/8) [ H(p) − H(Y|X) ]           for all global minimisers,
  ```
  i.e. a lower bound on the mean log return probability (entropy redundancy above `−ln m_n`) in terms of the two-replica mutual information. What is proved all-n: `H(p)≥−ln m_n` (cap) and `E_p[−ln K_{xx}]≥−ln(1−Λ)≥Λ`. What is missing: a bridge from `K`/`Λ` structure to `H(p)` of order `I_q`, e.g. a sharpened lower bound `Δ≥β I_q/n`. Because TRMI holds at all tested local KKT points, this bridge need not invoke full copositivity; a natural target is an algebraic inequality for reversible `K` with `K_{xx}=p_x/m` and `W_s=s^a`, or a KKT+SOSC proof. The sufficient simpler form `H(p)≥(1+β)(−ln m_n)` is **strictly stronger** (fails at `S62` though TRMI holds), so it cannot be the exact lemma.
- **EOH(9/20,1/2)** is equivalent to
  ```
  E_p[−ln K_{xx}] ≥ (9/20) n √Λ_n .
  ```
  It fails at exact strict-local KKT minima `S62/S65` and at arbitrary mixtures, so its proof must use **global** minimality, i.e. the outside-support copositivity of `W^{(n)}_s−m_n(s)J` (§3.3), which is not accessible by reweighting/conditioning/chain-rule identities. The reverse envelope `Δ≤F_s(Λ)` then converts it into `Λ_n(s)≥x_0(s)≈0.00475`.
- **Both** also require ruling out exact crystal minimisers on the window (where `Δ=0`, `I_q=lnα_n>0`, `Λ=0`): proving `m_n(s)<1/α_n` or a non-crystallinity/`Λ>0` statement on an interval. The product-vs-code route is closed (§2.4), so non-crystallinity is a second, separate open obligation.

**Least falsifiers.**
- TRMI: any verified global minimiser with `Δ_n(s;p)<(1/8)I_q/n` on `[u1,3/5]` (in particular an exact crystal global minimiser at some `s∈(u1,3/5]`), or a proof that a candidate constant `>1/8` is required.
- EOH: any verified global minimiser with `Λ>0`, `Δ<(9/20)√Λ`; or an exact uniform-code global minimiser at some `s∈(u1,1)` (kills the non-crystallinity part).
- Structural: a proof that the missing outside-support copositivity cut can be satisfied by a non-global KKT point would rule out a purely local proof of EOH; conversely a proof that TRMI is a KKT/SOSC identity would reduce TRMI to linear algebra on `K`.

---

## 8. Artifacts and reproduction

All paths relative to `members/c7-e-w3/`; read-only inputs from phase 0.

| file | content |
|---|---|
| `scripts/01_global_minimizer_lemmas.py` → `outputs/01_global_minimizer_lemmas.json` | all-n universal lemmas verification on 28 phase-0 rows; non-crystallinity direction analysis (closed direction); S62/S65 checks; candidate constant upper bounds |
| `scripts/02_conditional_implications.py` → `outputs/02_conditional_implications.json` | TRMI direct/entropy routes, integrals, conditional Θ values; EOH exact integral; pointwise floors |
| `scripts/03_n1_kkt_scan.py` → `outputs/03_n1_kkt_scan.json` | exhaustive `n=1,s=3/5` first-order KKT support scan (15 points) with TRMI/EOH ratios and `λ_min(W_tan)` |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run from `scripts/` with the pinned interpreter:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_global_minimizer_lemmas.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_conditional_implications.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_n1_kkt_scan.py
```
Uses Python 3.15, numpy/scipy; no pycache, no network, no writes outside this member dir. Phase-0 inputs read-only: `c7-e-w1/outputs/inequality_tests.json`, `c7-e-w4/outputs/kkt_counterexample_eoh.json`, `c7-e-w4/outputs/eoh_calibration.json`.

---

## 9. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Lemma U0: `nΔ=Σp ln(m/p_x)=E_p[−ln K_xx]` | exact identity | §2.1 |
| Lemma U1: `η≥Λ`, `Δ≥ln(1/q_x)/n≥−ln(1−Λ)/n≥Λ/n`, `q_x≤1−Λ`, `‖p‖²≤m(1−Λ)`, variance bounds | proved all n, all p; verified on 28 rows + S62/S65 | §2.2, §4; `01` |
| Lemma U2: `L1≤L/n≤lnϑ`, `L1−Λln(1/s)≤I_q/n≤lnϑ−Λln(1/s)`, `I_q/n≥c_I(s)≥L0` | proved all n; verified on 28 rows | §2.3; `01` |
| Non-crystallinity on `(u1,1)` via product `m_n≤m_k^{n/k}` vs code `1/α_n` | **refuted/closed direction** — needs upper bound `Θ<1/m_k^{1/k}≤ϑ`, not available; at `s=3/5`, `1/m_1=3.2580645<Θ_lo≤Θ` | §2.4; `01` |
| Non-crystallinity on `(u1,1)` (any proof) | **OPEN** | §2.4, §7 |
| Global minimality ⇔ KKT + copositivity of `W−mJ`; within-support part = `K_T⪰0` = local SOSC; positive reweightings add nothing | proved/structural | §3.2–3.3 |
| Every 2-point copositivity cut trivial for `m≤1/2` | proved | §3.3 |
| `n=1` all 15 first-order KKT points satisfy TRMI and EOH | exact/numeric enumeration | §4; `03` |
| TRMI(1/8), EOH(9/20,1/2) hold at all phase-0 window candidates (with global status of n=2/3 as in phase 0) | numerical/exact calibration | §4; `01` |
| Conditional on TRMI(1/8): Λ floor `x_{1/8}(s)≈0.0315–0.0327`, conditional Θ `≤3.3093664483` | conditional only | §5.1; `02` |
| Conditional on TRMI(1/7): Θ `≤3.3078383416` | conditional only | §5.1; `02` |
| Conditional on EOH(9/20,1/2)+non-crystallinity: Λ floor `x_0(s)≈0.00475–0.00490`, conditional Θ `≤3.3165633946` | conditional only | §5.2; `02` |
| TRMI/EOH all-n proofs | **OPEN** — missing step §7 | — |
| Any Θ(C7) corridor movement | **none** | — |
