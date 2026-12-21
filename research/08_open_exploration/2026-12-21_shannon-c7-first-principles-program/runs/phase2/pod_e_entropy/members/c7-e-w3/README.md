# c7-e-w3 — Phase 2: spectral / log-Sobolev / HGR / correlation attempt at all-n TRMI(1/8)

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-60`) |
| Phase-2 target | all-n derivation of TRMI(1/8) from spectral / log-Sobolev / HGR / correlation inequalities, building on phase-1 identities |
| Status | `partial` — new exact all-n spectral identities and a new all-n Schur–Horn entropy bound proved; a natural spectral sufficient inequality `(S8)` isolated and tested; spectral-gap/LSI and MTP2/HGR routes shown blocked; no all-n proof of TRMI(1/8); no global counterexample. EOH is out of scope and not revived. |
| Corridor | unchanged; **no Θ(C7) bound is claimed.** |

---

## 0. Outcome in one screen

1. **New exact all-n spectral identities for the p-reversible kernel** (`K_{xy}=p_yW_s^{⊗n}(x,y)/m`, `M=D^{1/2}KD^{-1/2}`, eigenvalues `λ_j∈[0,1]` at any SOSC point; `d_x=K_{xx}=p_x/m`):
   - `Tr K = Σ_x p_x/m = 1/m_n(s)`, i.e. `Σ_j λ_j = 1/m_n(s)`.
   - `Tr M² = Σ_{x,y} p_x p_y W_{xy}²/m_n(s)² = 1 + χ²(q‖p⊗p)`, with `χ²(q‖p⊗p)=Σ_{j≥2}λ_j²`.
   - `q_x = m_n(s) Σ_x K_{xx}²`; `Tr M² ≥ q_x/m_n(s)`, with equality iff `W` is diagonal on the support in the p-weighted sense.
   All verified to `≤1e-14` on n=1 exact (12 s), n=2 exact (6 s), n=3 p*, S62, S65 and n=2 crystals.
2. **New all-n entropy bound (Schur–Horn).** With `π_j := m_n(s)λ_j` (a probability, `π_j≤m_n(s)`),
   `H(p) ≥ H(π)`, equivalently **`nΔ_n = m_n(s) Σ_x φ(K_{xx}) ≥ m_n(s) Σ_j φ(λ_j) = H(π)−L_n ≥ 0`**, `φ(t)=−t ln t`, `L_n=−ln m_n(s)`. Corollaries: `nΔ_n ≥ L_n − ln(1+χ²)` (Rényi lower bound on `H(π)`), and a spectral proof of the atom-cap entropy `H(p)≥L_n`. The bound is valid at every SOSC/local KKT and strictly weak numerically (`H(π)−L_n`: `0.150, 0.202, 0.264` vs true `nΔ`: `0.331, 0.363, 0.488` for n=1,2,3).
3. **Spectral sufficient inequality (S8).** Since `I_q = D(q‖p⊗p) ≤ ln(1+χ²)`, the all-n inequality
   **`nΔ_n ≥ (1/8) ln(1+χ²)`** implies TRMI(1/8). It tensorizes: under products `nΔ`, `ln(1+χ²)` are both additive (`1+χ²` multiplicative). It holds on all computed window global candidates (ratio `nΔ/ln(1+χ²)`: `0.3047` (n=1,s=.6), `0.1611` (n=2,s=.6), **`0.143224`** (n=3 p*), all `>1/8`), but **fails at the exact strict-local KKT point S62** (`0.124248<1/8`) and at crystals (`0`). Hence S8 is **strictly stronger than TRMI at S62**, cannot be a KKT/SOSC consequence, and any proof of S8 must use global minimality.
4. **Why the obvious spectral route cannot prove S8.** From diagonal/eigenvalue data alone: (a) Schur–Horn gives only `nΔ ≥ H(π)−L_n` (`0.2637` at p*, required `(1/8)ln(1+χ²)=0.4262`); (b) minimizing `mΣφ(d_x)` over all `d_x∈[0,1]` with fixed sum `1/m` and sum of squares `q_x/m` gives only `0.3501` at p* (still `<0.4262`); (c) more generally the diagonal second-moment bound improves phase-1's `nΔ≥ln(1/q_x)` only marginally. One needs genuinely new structure of K (e.g. `K_{xy}=s^{a(x,y)}K_{yy}`, Perron vector `√p`) or global minimality.
5. **Spectral-gap / log-Sobolev route is degenerate.** On every computed non-crystal global candidate K is **reducible**: eigenvalue 1 has multiplicity 2 (n=1, n=3 p*), 3 (n=2 S20), 3 (S62), 6 (S65). Hence the standard spectral gap is 0 and no n-uniform Poincaré/LSI/SDPI constant exists. Even within nontrivial classes the largest sub-unit eigenvalue is `0.9242` (n=1), `0.9886` (n=2), `0.998331` (n=3 p*): gaps `0.0758 → 0.01144 → 0.001669`, shrinking with n.
6. **HGR/FKG/Griffiths product-lattice route is blocked at the kernel level.** No total order on the 7 vertices makes `W_s` (`s>0`) log-supermodular/MTP2 (all `7!=5040` orderings tested; 0 MTP2). Standard FKG/HGR association for log-supermodular kernels therefore does not apply directly. (We do not claim all correlation inequalities impossible; only the standard lattice-MTP2 machinery.)
7. **KKT/SOSC-level status of TRMI(1/8).** Extended local scan at `s=3/5`: 248 distinct n=2 local KKT/SOSC points (min TRMI ratio `0.152143`, 0 violations), 70 n=3 local KKT/SOSC (min `0.148446`, 0 violations). Together with phase-0/1 scans and `S62` (`0.127298`), `S65` (`0.137190`): **no local KKT/SOSC counterexample to TRMI(1/8) was found**; the smallest observed ratio is `S62=0.127298`, so any universal KKT/SOSC-implied constant is `≤0.127298` (vs target `0.125`). TRMI may be a KKT/SOSC-level inequality, but a proof would need to use the slack `I_q<ln(1+χ²)` (since S8 fails at S62).
8. **Missing lemma.** No all-n proof of TRMI(1/8) obtained. The exact missing statement is the global-minimizer inequality `nΔ_n = E_p[−ln K_{xx}] ≥ (1/8) I_q` on `s∈[u1,3/5]` (plus non-crystallinity, which remains open). A concrete spectral strengthening is S8; both fail at crystals and S8 fails at S62. Least falsifier: a certified-global minimizer with `nΔ<(1/8)I_q` in the window (or a crystal global minimizer at some `s∈(u1,3/5]`).

---

## 1. Setup (phase-0/1 definitions, natural logs)

`W_s=I+sA(C7)`, `W^{(n)}_s=W_s^{⊗n}`, entry `s^{a(x,y)}` if all coordinates equal/adjacent else 0. `m_n(s)=min_{p∈Δ}pᵀW^{(n)}_s p`; for a global minimiser `p` (or any SOSC/local KKT point): `q(x,y)=p_xp_yW^{(n)}_s(x,y)/m`, `K_{xy}=q(x,y)/p_x=p_yW_{xy}/m`, `q_x=Σ_x p_x K_{xx}=‖p‖²/m`, `Λ_n=E_q[a]/n`, `I_q=2H(p)−H(q)=E_q[ln(W/m)]=nΛ_n ln s−ln m`, `Δ_n=(H(p)+ln m)/n`, `L_n:=−ln m_n(s)`.
Phase-1 facts used: `p_x≤m`, `K 1=1` on `supp p`, `K` reversible wrt p, `K_T⪰0` at (global) minima, `nΔ_n=H(p)+ln m=Σ_x p_x ln(m/p_x)=E_p[−ln K_{xx}]`, `I_q≤ln(1+χ²)` (standard KL–χ² inequality), `I_q/n∈[c_I(s),lnϑ]`.
TRMI(1/8): `nΔ_n ≥ (1/8) I_q` for all n, `s∈[u1,3/5]`, all global minimisers (and no crystal minimisers).
EOH is out of scope; it is not discussed further.

---

## 2. New spectral identities and the Schur–Horn entropy bound (all n)

Let `d_x:=K_{xx}=p_x/m` for `x∈supp p`, `k=|supp p|`, `D=diag(p)` on the support, and `M:=D^{1/2}KD^{-1/2}` (symmetric, nonnegative, `M_{xy}=√(p_xp_y)W_{xy}/m=√(d_xd_y)W_{xy}`, `M_{xx}=d_x`, `M√p=√p`). At any SOSC point `K_T⪰0`, so `M⪰0` with eigenvalues `λ_1=1≥λ_2≥…≥λ_k≥0` (multiplicity of 1 allowed; see §4).

### Lemma S1 (trace identities; exact, all n and all KKT points)
```
(a)  Tr K = Σ_x K_xx = (1/m) Σ_x p_x = 1/m_n(s)          ⇒  Σ_j λ_j = 1/m_n(s).
(b)  Tr M² = Σ_{x,y} p_x p_y W_{xy}²/m² = 1 + χ²(q‖p⊗p),   χ²(q‖p⊗p) := Σ_j λ_j² − 1.
(c)  q_x = Σ_x p_x K_xx = m Σ_x d_x²;   Tr M² ≥ q_x/m;  equality iff the off-diagonal terms
     Σ_{x≠y} p_xp_y W_{xy}² vanish.
(d)  π_j := m λ_j is a probability with π_j≤m (since λ_j≤1).
```
*Proof.* (a) `K_xx=p_x/m`. (b) `Σ_{x,y}M_{xy}²=Σ_{x,y} p_xp_y W_{xy}²/m²`; `M_{xx}²=d_x²` gives the diagonal contribution `Σp_x²/m² = q_x/m`; the standard identity `χ²(q‖p⊗p)=Tr((D^{-1/2}qD^{-1/2}?)...) =Σλ_j²−1` follows from `q=p_xK_xy` and reversibility; more directly `Σ_{xy}q_xy²/(p_xp_y)−1=Σ_{xy}p_xK_xy²/p_y−1=Tr M²−1`. (c) `Σp_xK_xx=Σp_x²/m=q_x` and `Σp_xK_xx²=(1/m)Σp_x²?` Let's state `mΣd_x²=Σp_x²/m=q_x`; `Tr M²≥Σd_x²=q_x/m` by Schur–Horn or directly since off-diagonal terms are nonnegative. (d) `Σπ=mΣλ=1`, `λ_j≤1`. ∎
Numerically verified to `≤1e-14` on all 22 non-crystal + 4 crystal points of `outputs/01_spectral_probe.json` (`Tr K=1/m`; `Σd_x²=q_x/m`; `TrM²−q_x/m≥0`).

### Lemma S2 (Schur–Horn entropy bound; exact, all n, all SOSC points)
Let `φ(t)=−t ln t` (`φ''=−1/t<0` concave on `(0,∞)`). Since the diagonal `d` of the symmetric matrix `M` is majorized by its eigenvalue vector `λ` (Schur–Horn), Karamata gives `Σ_x φ(d_x) ≥ Σ_j φ(λ_j)`. Multiplying by `m`:
```
nΔ_n = H(p)+ln m = m Σ_x φ(d_x) ≥ m Σ_j φ(λ_j)
     = H(π) + ln m = H(π) − L_n              (π_j=mλ_j),                          (S2)
```
and `H(π)≥−ln max_j π_j = −ln m = L_n` (as `λ_1=1`, `π_1=m`), hence `nΔ_n≥0` (a second proof of the atom-cap entropy). Also by Rényi `H(π)≥−lnΣπ_j² = 2L_n−ln(1+χ²)`, so
```
nΔ_n ≥ L_n − ln(1+χ²).                                                            (S2')
```
*Numerical quality:* `H(π)−L_n` = `0.1499, 0.2022, 0.2637` vs `nΔ_n` = `0.3305, 0.3631, 0.4884` (n=1 s=.6, n=2 s=.6, n=3 p*), i.e. the Schur–Horn inequality is strict and loses a factor ≈2–2.4. `(S2')` is weaker than the phase-1 bound `nΔ_n≥ln(1/q_x)` (`0.150` vs `0.349` at p*). At S62: `H(π)−L_n=0.2684` vs `nΔ=0.4190`. It is not enough for TRMI.

---

## 3. Spectral sufficient inequality S8 and why eigenvalue/diagonal bounds cannot prove it

Standard KL–χ² bound: `I_q = D(q‖p⊗p) ≤ ln(1+χ²(q‖p⊗p))` (proof: `D(P‖Q)≤lnΣ P²/Q = ln(1+χ²)`). Therefore
```
(S8):   nΔ_n ≥ (1/8) ln(1+χ²)      ⇒      nΔ_n ≥ (1/8) I_q  (TRMI(1/8)).
```
S8 is an all-n statement about K alone, and it **tensorizes**: for products `p=p_1⊗p_2`, `K=K_1⊗K_2`, `nΔ` is additive and `1+χ²=(1+χ_1²)(1+χ_2²)`, so `ln(1+χ²)` is additive; hence S8 for both factors implies it for the product. Also both sides vanish on the exact n=2 crystal? No: at a crystal `nΔ=0` and `ln(1+χ²)=ln α_n>0`, so S8 fails there, exactly as TRMI does; it is a window/global-minimizer statement.

| point | k | m | nΔ | I_q | TRMI ratio nΔ/I_q | χ² | ln(1+χ²) | nΔ/ln(1+χ²) | H(π)−L |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n=1, s=.6 (exact global) | 5 | .306931 | .330531 | 1.063665 | .310747 | 1.9584 | 1.084641 | .304738 | .149878 |
| n=2, s=.6 (S20, KKT/G2 bracket) | 20 | .093257 | .363070 | 2.219245 | .163601 | 8.5282 | 2.254259 | .161060 | .202154 |
| n=3, s=.6 (p*, local KKT; global open) | 87 | .028438 | .488371 | 3.361389 | .145288 | 29.2602 | 3.409834 | .143224 | .263713 |
| n=3, s=.6 (S62, **exact strict local KKT**) | 62 | .028736 | .419036 | 3.291779 | .127298 | 28.1533 | 3.372567 | **.124248** | .268430 |
| n=3, s=.6 (S65, exact strict local KKT) | 65 | .028765 | .449995 | 3.280092 | .137190 | 27.8785 | 3.363097 | .133804 | .281227 |
| n=2 crystal s=.7/.8/.9 | 10 | .100000 | 0 | 2.302585 | 0 | 9 | 2.302585 | 0 | 0 |

Observations:
- `I_q ≤ ln(1+χ²)` is numerically tight (`I_q/ln(1+χ²)` = .981, .984, .986, .976, .976, 1.000 for the six rows).
- S8 holds on every computed window global candidate (`min ratio 0.143224` at p*; n=1 window min `0.30205`, n=2 window min `0.16106`), and on n=1 all `s<1` (ratio min ≈0.1649 at s=.62, rising away from the window; at s=1 the branch changes to a 3-code where both numerator/denominator? `nΔ=0` and `ln(1+χ²)>0`, so S8 fails at the crystal).
- **S8 fails at S62: `0.124248<1/8`**, while TRMI(1/8) holds there (`0.127298`). Thus S8 is strictly stronger than TRMI at a strict-local KKT point; proving S8 requires global minimality (or a different non-KKT input). Conversely any proof of TRMI restricted to KKT+SOSC cannot go through S8; it must use the fact that `I_q` is strictly below `ln(1+χ²)` at S62 (the KL–χ² inequality is not tight).

**Why simple diagonal/eigenvalue bounds cannot prove S8.** At p*: required `(1/8)ln(1+χ²)=0.426229`. Available:
- Schur–Horn: `nΔ≥H(π)−L=0.263713`.
- Rényi on π: `nΔ≥L−ln(1+χ²)=3.560029−3.409834=0.150195`.
- Optimizing over all diagonal vectors `d∈[0,1]^k` with `Σd=1/m=35.164` and `Σd²=q_x/m=24.812` (only the two diagonal moments, no eigenvalue info) gives `nΔ≥0.35007` (numerical LP/SLSQP), still `<0.426229`. At n=2 the same diagonal-moment optimum gives `0.29391` vs required `0.28178` at `(1/8)ln(1+χ²)` — there it passes, but at n=3 it fails. The phase-1 tangent bound `nΔ≥ln(1/q_x)` equals `0.34881` at p*, essentially the same as the second-moment optimum. Hence a proof of S8 must use more than the spectrum and diagonal second moment; the kernel structure `M_{xy}=√(d_xd_y)W_{xy}` (or global minimality) is essential.

---

## 4. Spectral-gap / log-Sobolev / SDPI route: degenerate on all candidates

From `outputs/01_spectral_probe.json` (and `02_hgr_lsi_checks.json`):

| point | # eigenvalues =1 | largest eigenvalue <1 | gap `1−λ` | TRMI ratio |
|---|---:|---:|---:|---:|
| n=1, s=.6 | 2 | 0.924225 | 0.075775 | .310747 |
| n=2 S20, s=.6 | 3 | 0.988560 | 0.011440 | .163601 |
| n=3 p*, s=.6 | 2 | 0.998331 | 0.001669 | .145288 |
| n=3 S62 | 3 | 0.999851 | 0.000149 | .127298 |
| n=3 S65 | 6 | 0.999149 | 0.000851 | .137190 |
| n=2 crystal | 10 | none | — | 0 |

- On **all** non-crystal global candidates K is reducible (eigenvalue 1 multiplicity ≥2; K has positive diagonal, so multiple classes, not periodicity). The standard Dirichlet-form spectral gap on `L²(p)` or `T` is 0, so no Poincaré inequality with an n-uniform positive constant exists; since the log-Sobolev constant is bounded by the gap, LSI is equally unavailable; strong data processing constants for K equal 1 (no uniform contraction). Even within nontrivial classes the gap shrinks `0.0758→0.0114→0.00167` with n, so no n-uniform bound can be derived from these constants. Any LSI/Poincaré proof would need a constant depending badly on n or an entirely different non-spectral argument.
- Note this also explains why spectral-gap claims must be stated per communicating class; the multiplicity of eigenvalue 1 is a structural feature of the global minimisers (e.g. n=1 Branch A: support `{0,1,2,3}` component plus absorbing vertex `5` with `p_5=m`), not a numerical artifact.

---

## 5. HGR / FKG / Griffiths / correlation-inequality route

- `W_s` for `s>0` is entrywise nonnegative and symmetric, but **not log-supermodular (MTP2)** in any total order on `Z7`: testing all `7!=5040` orderings for the 2×2 condition `W_{ij}W_{i'j'}≥W_{ij'}W_{i'j}` (`i<i'`, `j<j'`) gives **0** MTP2 orderings (`02_hgr_lsi_checks.json`). Thus the standard FKG/HGR/Griffiths product-lattice association machinery (which requires log-supermodular pair interactions or product measures) does not directly apply to `q∝p_xp_yW(x,y)` or to `W_s^{⊗n}`. The odd-cycle frustration is the obstruction.
- What KKT+SOSC does give is the quadratic correlation inequality `E_q[g(X)g(Y)]≥(E_pg)²` for all `g` (equivalently `K_T⪰0`, phase 1). This is a positive-association statement but only second order/within-support it never produced a bound beyond `nΔ≥0`; and it is already true at S62/S65 where EOH fails. A non-quadratic HGR-type inequality for the specific `K` (e.g. on `-ln K_xx` vs `I_q`) would be new; none was proved.
- Entropy decay/SDPI: `I_q≤χ²=Σλ_j²` (Rényi/χ²) and `I_q≤ln(1+χ²)`; the latter is the best fully spectral upper bound we have and is tight to within 1–2%, but it is not tight enough at S62 to prove TRMI via S8.

---

## 6. KKT / SOSC-level tests of TRMI(1/8)

`03_local_kkt_scan.py` (uses read-only phase-0 optimizer helpers; writes only this member's outputs):
- n=2, s=3/5: 264 starts → **248 distinct local KKT/SOSC points**, min TRMI ratio **0.152143** (m=0.094128), **0 violations**.
- n=3, s=3/5: 70 starts → **70 distinct local KKT/SOSC points**, min ratio **0.148446** (m=0.028717), **0 violations**.
- Phase-0/1 scans: n=1 all 15 first-order KKT (TRMI holds, min .291527); n=2 99 local KKT min .163601; n=3 60 local KKT min .152614; exact `S62/S65` .127298/.137190 — both hold TRMI(1/8), smallest observed overall **S62 = 0.127298**.
- Consequently, at the KKT/SOSC level: no counterexample to TRMI(1/8) was found (so TRMI is **not** refuted at KKT+SOSC), but any constant provable from KKT+SOSC alone must be `≤0.127298` (margin over `1/8` is only 0.002298). The spectral strengthening S8 is refuted at S62; therefore a KKT/SOSC-level proof of TRMI would have to use the strictly weaker exact mutual information (with the KL–χ² deficit), not pass through S8.
- No certified-global n=3/n=4 counterexample or certification was produced in this phase (not attempted beyond the spectral analysis; n=3 p* global status remains open as in phase 1).

---

## 7. Exact missing lemma and least falsifiers

**Missing all-n lemma (TRMI(1/8), unchanged in content but now with a spectral reduction):** for every `n≥1`, `s∈[u1,3/5]`, and every global minimiser `p` of `m_n(s)` (and no crystal minimisers on the window),
```
nΔ_n = H(p)+ln m_n(s) = E_p[−ln K_{xx}] ≥ (1/8) I_q(X;Y) = (1/8)(H(p)−H(Y|X)).
```
**Sufficient spectral strengthening (S8):** `nΔ_n≥(1/8)ln(1+χ²)`, which implies TRMI(1/8) because `I_q≤ln(1+χ²)`, and tensorizes. It is not a KKT/SOSC consequence (fails S62) and not proved from eigenvalue/diagonal bounds (Schur–Horn `.2637`, diagonal second-moment `.3501` vs required `.4262` at p*). **What is missing for the spectral route:** a new matrix/entropy inequality relating `mΣ_xφ(K_xx)` (or the full `K`) to `χ²` for kernels of the form `K_{xy}=s^{a(x,y)}K_{yy}` with Perron vector `√p`, valid for global minimisers on the window; or a direct proof of TRMI from the exact `I_q<ln(1+χ²)` slack plus KKT structure.

**Least falsifiers.**
- A certified-global minimiser with `nΔ_n<(1/8)I_q` in `[u1,3/5]` (or an exact crystal global minimiser at some `s∈(u1,3/5]`, which violates TRMI because `nΔ=0` and `I_q=lnα_n>0`).
- A global minimiser violating S8 (even while satisfying TRMI) would refute the spectral route but not TRMI; S62 is a **strict-local KKT** violator of S8, showing the route cannot be pushed through KKT/SOSC alone.
- A proof that no all-n spectral-gap/LSI argument exists is already given by reducibility (eigenvalue 1 multiplicity ≥2) and shrinking class gaps; a positive LSI proof would require an n-dependent constant and cannot yield a uniform window result by itself.

---

## 8. Artifacts and reproduction

All paths under `runs/phase2/pod_e_entropy/members/c7-e-w3/`. Read-only inputs: phase-0/1 JSONs and exact support/weight data (`c7-e-w4/outputs/n1_exact.json`, `n2_exact.json`, `alpha_n2.json`; prior exact checker `research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py` supports S62/S65/S87,N87; `c7-e-w1/scripts/{entropy_lib,opt_lib}.py` imported read-only by `03`).

| file | content |
|---|---|
| `scripts/01_spectral_probe.py` → `outputs/01_spectral_probe.json` | K/M spectra on n=1 exact (12 s), n=2 exact (6 s), n=3 p*, S62/S65, n=2 crystals; trace/χ²/q_x identities; Schur–Horn bound; S8 ratios; gaps; eigenvalue-1 multiplicities |
| `scripts/02_hgr_lsi_checks.py` → `outputs/02_hgr_lsi_checks.json` | MTP2 exhaustive order check (5040, none); spectral gap/reducibility summary; S8 fail list (S62, crystals) |
| `scripts/03_local_kkt_scan.py` → `outputs/03_local_kkt_scan.json`, `outputs/03_run.log` | extended n=2/n=3 local KKT/SOSC scan for TRMI(1/8) (248 + 70 points, 0 violations) |
| `scripts/04_diagonal_moment_bound.py` → `outputs/04_diagonal_moment_bound.json` | numeric diagonal second-moment lower bound `m·min Σφ(d)` vs required `(1/8)ln(1+χ²)` |
| `README.md`, `submission.json` | this report and machine-readable submission |

Run from `scripts/` with the pinned interpreter:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_spectral_probe.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_hgr_lsi_checks.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_local_kkt_scan.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_diagonal_moment_bound.py
```
Python 3.15, numpy/scipy; no pycache, no network, no writes outside this member dir. Note `03` imports read-only phase-0 w1 helpers; no phase-0/1 files modified.

---

## 9. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Trace identities `Tr K=1/m`, `Tr M²=1+χ²(q‖p⊗p)`, `q_x=mΣK_xx²`, `Tr M²≥q_x/m` | exact, all n/all KKT | Lemma S1, `01_spectral_probe.json` (errors ≤1e-14) |
| Schur–Horn entropy bound `H(p)≥H(π)`, `nΔ≥H(π)−L_n≥0`, `nΔ≥L_n−ln(1+χ²)` | proved all n/all SOSC | Lemma S2 |
| `I_q≤ln(1+χ²)` | standard/exact | §3 |
| S8 `nΔ≥(1/8)ln(1+χ²)` implies TRMI(1/8); tensorizes | proved implication | §3 |
| S8 holds on all computed window global candidates (min ratio .143224 at p*) | numeric/exact weights | `01`, `02` |
| S8 fails at exact strict-local KKT S62 (.124248<.125) and at crystals | numeric on exact weights/support | `01`, `02` |
| S8 not derivable from spectrum + diagonal second moment (Schur–Horn .2637, scalar .350068 vs required .426229 at p*; scalar fails also at S62 .357692<.421571) | numeric (SLSQP) | §3; `04_diagonal_moment_bound.json` |
| K reducible on all computed global candidates; spectral gap=0; within-class gaps shrink .0758→.00167 | numeric on exact weights | `01`, `02` |
| `W_s` MTP2 in no vertex order (0/5040) | exact enumeration | `02_hgr_lsi_checks.json` |
| TRMI(1/8) holds at 248 n=2 + 70 n=3 extended local KKT/SOSC points; 0 violations; S62 min .127298 | numeric (local, not global) | `03_local_kkt_scan.json`, `01` |
| All-n proof of TRMI(1/8) or global counterexample | **OPEN** | §7 |
| Any Θ(C7) corridor move | **none** | — |
