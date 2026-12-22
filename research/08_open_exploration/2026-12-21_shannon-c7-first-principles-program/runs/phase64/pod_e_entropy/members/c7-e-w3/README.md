# c7-e-w3 — Phase 64: I_q / HminusL / R2 / Rphi theory and the proposed bridge I_q ≤ C·Rphi

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`; shared task `task-251`, timeline `tree-6be26c8968d658d3`) |
| Target | Exact definitions/identities for `I_q, HminusL, R2, Rphi`; can `Rphi>0` / `I_q ≤ C Rphi` give weak TRMI? Known-crystal ratio check; obstructions/quantifiers; no overclaim |
| Status | **theory + prior-output arithmetic only**. Exact identities derived; 23 verified crystal rows checked for `I_q/Rphi` (min 17.706, max 21.4968); **no all-n bound proved**, no unconditional Θ claim; EOH out of scope |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

---

## 1. Definitions and exact identities

Fix `n`, `s∈(0,1]`, `W_s(x,y)=s^{a(x,y)}` on `Z_7^n` (`a(x,y)=#` coordinates differing by ±1; 0 if any coordinate is neither equal nor adjacent), and `m_n(s)=min_{p∈Δ} p^T W_s^{⊗n} p`. Let `p` be a global minimizer (hence KKT/stationary: `(Wp)_x=m` on `supp p`, `q_X=q_Y=p`) and `q(x,y)=p_x p_y W_s(x,y)/m`. Put `L_n=-ln m_n`, `Δ_n=(H(p)-L_n)/n=(H(p)+ln m)/n`, `target(s)=E_q[a] ln(1/s)`.

Then (all natural logs):

1. **Gibbs / two-replica identities.**
   ```
   H(q) = 2 H(p) + target(s) + ln m_n
   I_q := 2 H(p) - H(q) = H(X;Y) = L_n - target(s) = L_n - E_q[a] ln(1/s).
   ```
   The last equality uses stationarity (so `q_X=q_Y=p`). `entropy.py`'s `Iq=2*Hp-Hq` is the mutual information only because global minimizers are stationary; for a non-stationary `p`, `2H(p)-H(q)` is not `I(X;Y)`. The actual prior formula is `I_q=L_n-E_q[a]\ln(1/s)` (Phase 1/7/23 `Iq/n=L_n/n-Lambda ln(1/s)`), **not** `nL_n` and not `n ln7-h_row`; on known crystals `I_q/n≈1.00–1.05`.

2. **Universal bounds (`s∈[u1,3/5]`).** With `L1(s)=-ln m1(s)` and `m_n(u1)=θ^{-n}`:
   ```
   0.6103992818... n = ln(θ u1)n <= [L1(s)-ln(1/s)]n <= I_q <= L_n <= n ln θ = 1.1992618876... n.
   ```
   Hence `I_q=Θ(n)` uniformly (upper bound: `E_q[a]>=0`; lower: `Λ=E_q[a]/n<=1`).

3. **Sequential trie quantities.** Condition on `(X=x,Y_{<i})`; let `q_i(·)` be the conditional law of `Y_i`, `C_i=Σ_y q_i(y)^2`, and `φ(C)=min{H(r):r∈Δ_7,Σr_j^2=C}`. Then `-ln C <= φ(C) <= H(q_i)` pointwise, and
   ```
   R2    = Σ_i E[-ln C_i] - target(s)
   Rphi  = Σ_i E[φ(C_i)] - target(s)
   R_J   = Σ_i -ln E[C_i] - target(s) <= R2          (Jensen)
   Rfull = -ln Σ_a q_A(a)^2 - target(s)
   HminusL := Σ_i E H(q_i) - target(s) = H(Y|X) - target(s)
            = H(p) - L_n = n Δ_n.                    (exact at every KKT/stationary p, all s)
   ```
   Therefore
   ```
   R_J <= R2 <= Rphi <= HminusL = n Δ_n <= n ln θ.
   ```
   The pointwise `R2<=Rphi` follows from `-ln C<=φ`; `Rphi<=HminusL` from `φ(C_i)<=H(q_i)`.

   **Brief-label correction.** `Σ_i E H(q_i)` is `H(Y|X)` (`=H(A)` on uniform-subspace crystals), **not** `H(p)=n ln7`. For a rank `n/3` crystal at `s=u1`, `H(p)=(2n/3)ln7` and `ΣEH=HminusL+target`; e.g. n9 C1: `H(p)=6ln7=11.6755`, `ΣEH=2.59056`, `target=1.70846`, `HminusL=0.88210` (not `n ln7-target`). The correct identity is `HminusL=H(Y|X)-target=H(p)-L_n=nΔ`. It also equals `ln Z` for these crystals (`Z=Σ_{a∈D}u^{wt(a)}`).

4. **Crystal specialization (`s=u1`, `p` uniform on `V=K⊥`, rank `r=n/3`, `D=V∩{0,±1}^n`).**
   ```
   H(p)=(2n/3)ln7,  H(Y|X)=H(A)=Σ_{a∈D}u^{wt(a)}/Z entropy,  HminusL=ln Z=nδ0,
   δ0=(2/3)ln7-lnθ=0.0980115451234841,  θ=7/(1+2u1),  u1=1/(2cos(π/7))=0.5549581320873712,
   I_q = n lnθ - target = (2n/3)ln7 - H(Y|X),   target=Ea ln(1/u1).
   ```
   All known n3–n24 rows satisfy `HminusL=nδ0` (checked to <1e-10 where prior HminusL exists) and `R2<=Rphi<=nδ0`.

   **Non-crystal cross-check.** On 14 prior sequential rows (Phase-14 w3 `01_sequential_phi.json`: p1,p2,products,uniform, p*, S62,S65,S20 and the s=.6 H deformation), `R2<=Rphi<=HminusL` holds in all 14; for the two uniform-hyperplane rows `H_n3` and `H_s.6`, `HminusL=ln49+ln m` holds to <1e-12. This confirms `HminusL=nΔ` and the ordering beyond uniform crystals.

---

## 2. Can `Rphi>0` or `I_q ≤ C Rphi` imply weak TRMI?

`TRMI(β)`: `Δ_n(s;p) >= β I_q/n` for all `n`, `s∈[u1,3/5]`, global minimizers. Weak TRMI = `∃` uniform `β>0`.

- **`I_q ≤ C Rphi` with `C` dimension-free ⇒ weak TRMI.** Combine `Rphi≤nΔ` with `I_q≥c_I n` (`c_I=ln(θu1)=0.6103992818...`):
  ```
  Rphi >= I_q/C >= (c_I/C)n
  => Δ = HminusL/n >= Rphi/n >= I_q/(C n)
  => TRMI(1/C) holds, hence weak TRMI.
  ```
  Equivalently `Δ≥c_I/C>0`; any uniform positive `Δ` floor gives `TRMI(c/lnθ)`. Any positive uniform `β` on `[u1,3/5]` then implies `Θ(C7)<θ` conditionally through the Phase-7 integration (`Θ<=θ exp(-∫_{u1}^{3/5} x_β(s) ds/s)`). **This is a conditional implication; no finite `C` is proved here.**

- **Positivity of `Rphi` alone is NOT enough.** `Rphi<=nΔ` is only an upper bound on `Rphi`; `Rphi>0` (even `inf Rphi>0`) yields at best `Δ≥Rphi/n→0`. Uniform `β` needs a **linear** floor `Rphi≥c n` (or `I_q≤C Rphi` dimension-free, which forces `Rphi≥(c_I/C)n`). A hypothetical sequence with `Rphi=1` or `√n` is logically compatible with positivity but violates any dimension-free `C` and gives no uniform `β`.

- **Growing constants do not help.** If only `I_q≤C_n Rphi` with `C_n→∞` is available, then `Δ≥c_I/C_n→0`; no uniform `β` follows. Weak TRMI via this route needs `sup_n C_n<∞` (or directly `Rphi≥c n`). A bound at fixed `n` or fixed H-periodic coset family `q∈Δ343` controls only that finite slice.

- **Not equivalent to TRMI.** TRMI(β) gives `nΔ≥β I_q`, but only `Rphi≤nΔ`, so it does not upper-bound `I_q/Rphi`. `I_q≤C Rphi` is stronger; a sufficient comparison would be `Rphi≥γ·HminusL` with `γ>0` uniform, which is unproved.

---

## 3. Known-crystal arithmetic (`s=u1`, verified prior rows)

Rows loaded read-only from `phase54/.../c7-e-w1/outputs/phi_g_eval.json` and `phase63/.../c7-e-w1/outputs/tensor_products.json`. Full 23-row table with `Ea,H(p),H(Y|X),HminusL` in `outputs/01_iq_rphi_theory.json`; condensed:

| crystal | n | R2 | Rphi | target | HminusL | I_q | I_q/Rphi |
|---|---:|---:|---:|---:|---:|---:|---:|
| n3 line L123 | 3 | .081251 | .152491 | .450037 | .294035 | 3.147749 | 20.642 |
| n6 Rphi-min | 6 | .171955 | .296847 | 1.042517 | .588069 | 6.153054 | 20.728 |
| n6 R2-min orbit | 6 | .021955 | .327422 | 1.042517 | .588069 | 6.153054 | 18.792 |
| n6 K* | 6 | .030747 | .328195 | 1.042517 | .588069 | 6.153054 | 18.748 |
| n6 leadK | 6 | .190253 | .328820 | 1.184961 | .588069 | 6.010611 | 18.279 |
| n9 C1 (Rphi-min) | 9 | .261451 | .429683 | 1.708460 | .882104 | 9.084897 | 21.143 |
| n9 local Rphi | 9 | .136762 | .464076 | 1.690316 | .882104 | 9.103041 | 19.615 |
| n9 bestR2 | 9 | .006291 | .516432 | 1.649548 | .882104 | 9.143809 | 17.706 |
| n12 D153 newest | 12 | .334066 | .559088 | 2.372549 | 1.176139 | 12.018593 | **21.4968** |
| n12 D141 record | 12 | .341589 | .569253 | 2.244910 | 1.176139 | 12.146233 | 21.337 |
| n12 D171 (R2<0) | 12 | -.091654 | .631184 | 2.430890 | 1.176139 | 11.960252 | 18.949 |
| n12 D149 (R2<0) | 12 | -.012315 | .658238 | 2.315123 | 1.176139 | 12.076019 | 18.346 |
| n15 D153×line newest | 15 | .415318 | .711579 | 2.822586 | 1.470173 | 15.166342 | 21.314 |
| n15 D141×line record | 15 | .422840 | .721744 | 2.694947 | 1.470173 | 15.293981 | 21.190 |
| n18 D153×K6min newest | 18 | .506021 | .855936 | 3.415067 | 1.764208 | 18.171647 | 21.230 |
| n18 K9² record | 18 | .522903 | .859366 | 3.416920 | 1.764208 | 18.169794 | 21.143 |
| n21 D153×K9C1 newest | 21 | .595518 | .988771 | 4.081009 | 2.058242 | 21.103491 | 21.343 |
| n21 D141×K9 record | 21 | .603041 | .998936 | 3.953370 | 2.058242 | 21.231130 | 21.254 |
| n21 K9²×line | 21 | .604154 | 1.011856 | 3.866957 | 2.058242 | 21.317543 | 21.068 |
| n24 D153² newest | 24 | .668133 | 1.118177 | 4.745098 | 2.352277 | 24.037187 | **21.4968** |
| n24 n15×n9C1 | 24 | .676769 | 1.141262 | 4.531046 | 2.352277 | 24.251239 | 21.250 |
| n24 D153×K6min² | 24 | .677976 | 1.152783 | 4.457584 | 2.352277 | 24.324701 | 21.101 |
| n24 K6min⁴ | 24 | .687819 | 1.187390 | 4.170070 | 2.352277 | 24.612216 | 20.728 |

**Findings:** all 23 rows have `Rphi>0`, `R2<=Rphi<=HminusL=nδ0`, `I_q=nlnθ-target`; `I_q/Rphi∈[17.706,21.4968]`. The max is attained by n12 D153 and (by tensor additivity) n24 D153²; no outlier or unbounded trend is known. The minimal dimension-free `C` consistent with these rows is `C_data=21.496772`; it would imply `TRMI(1/C)=TRMI(0.046519)`, which is below the known minimum window TRMI ratio `.0934110919` and therefore not contradicted. Additive products preserve the max factor ratio (the product ratio is an `Rphi`-weighted average of factor ratios). Data support `C≈21.5` only on this crystal family; they do not prove it for all `n,s,p` or all coordinate orders.

---

## 4. Obstructions / quantifier audit

1. **Order dependence.** `I_q, target, HminusL, H(p)` are coordinate-order invariant; `R2,Rphi,RJ` are sequential and change under coordinate interleaving (only contiguous products are additive; Phase-63 w3). Thus `I_q≤C Rphi` must hold for every admissible coordinate order (or the order must be fixed/minimized). An adversarial order lowering `Rphi` raises `I_q/Rphi` even though `I_q` is unchanged; no order search is in this member.
2. **`s>u1` / non-crystal minimizers.** The 23 rows are rank `n/3` uniform-subspace crystals at `s=u1`. At `s>u1` minimizers are generally non-uniform/nonlinear; `Rphi(s,p)` values and the ratio are not in this table (w1/w2/w4 catalog window minimizers). `Rphi` could behave differently there; no extrapolation proved.
3. **`R2` can be negative** (n12 D171/D149 in table: R2<0, Rphi>0). Therefore `R2>0` is false as an all-crystal statement; `Rphi>0` survives these rows but positivity is a pointwise observation, not a certificate.
4. **Pointwise minorant route cannot exceed Rphi.** Any `g≤φ` gives `G_g≤Rphi` (Phase 54); proving `G_g>0` is weaker than proving `Rphi>0`, and richer bases/interpolation cannot give `G>Rphi`. No uniform positivity of `Rphi` is proved by Phase 54/63.
5. **Fixed `q` vs asymptotic `n`.** n9 H-periodic `q∈Δ343` computations (`q=δ0` gives .429683; uniform q gives ~6.659396; perturbations/interiors above `δ0`) do not control growing `n`, number of cosets, code choice, or order. A constant `C` must be uniform over all of these; a fixed-`n` ratio is only a lower bound on `C_data`.
6. **Entropy-floor gap.** A separate unproved sufficient route is `H(p)≥(2/3)n ln7` on the window (then `Δ≥δ0` and `TRMI(β0≈0.081727)`). `I_q≤C Rphi` would be stronger in the sense that it forces `Δ≥c_I/C`; conversely the empirical `Δ≥δ0` alone does not lower-bound `Rphi` (only `Rphi≤nΔ`). A comparison `Rphi≥γ nΔ` is missing.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `I_q=2H(p)-H(q)=H(X;Y)=L_n-target` at stationary `p`; `0.6104n<=I_q<=1.1993n` on `[u1,3/5]` | theorem (Gibbs+Phase-1 envelope) | §1; JSON identities |
| `R_J<=R2<=Rphi<=HminusL=nΔ`, `HminusL=H(Y|X)-target` (not `H(p)-target`) | theorem | §1 |
| Crystal specialization `I_q=nlnθ-target=(2n/3)ln7-H(Y|X)`, `HminusL=nδ0`, `δ0=.0980115451`; verified 23 rows | identity + arithmetic | §1,§3; JSON summary all true |
| Known `I_q/Rphi∈[17.706,21.4968]`; `C_data=21.4968`, implied `β=1/C=.04652`; no outlier | arithmetic on prior verified rows | §3; JSON |
| `I_q<=C Rphi` dimension-free ⇒ `TRMI(1/C)` ⇒ weak TRMI ⇒ conditional `Theta<theta` | conditional theorem | §2; JSON bridge |
| Positivity `Rphi>0` alone ⇒ weak TRMI? | **No** (only `Rphi<=nΔ`; needs linear `Rphi>=cn` or bounded `C`) | §2; obstruction |
| Uniform `C` / linear `Rphi` floor all `n,s,p,order` | **OPEN**, not proved; no counterexample in 23 rows | §4 |
| Any unconditional `Theta(C7)` claim | none | — |

---

## 6. Artifacts

Under `runs/phase64/pod_e_entropy/members/c7-e-w3/`:
- `scripts/01_iq_rphi_theory.py` → `outputs/01_iq_rphi_theory.json` (includes 23-row crystal table and 14-row non-crystal cross-check), `outputs/01_iq_rphi_theory.txt`
- `README.md`, `submission.json`

Read-only inputs: Phase-54/63 verified crystal tables, Phase-1/6/7/14/23/48/49/54/63 prior definitions/results. Pinned interpreter `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`; writes only in this member directory. No new measured crystal, no order optimization, no interval certificate, no all-n proof, no unconditional Θ claim.
