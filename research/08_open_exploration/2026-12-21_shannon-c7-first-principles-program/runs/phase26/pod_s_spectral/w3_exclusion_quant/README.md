# Pod S / W3 Phase 26 — quantitative exclusion of equality crystals from P_n; D vs face residual

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-147, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase26/pod_s_spectral/w3_exclusion_quant/` only |
| status | phase-26 complete; **rigorous support-row exclusion + lower bounds; no crystal in P_n; sampled max-crystal residuals; equality D=0,R_J>0 single-slice examples far from P_n; n2/n3 D–residual tradeoffs computed; no D→0 at zero residual** |

## 0. Definitions

\(W=W_{u_1}^{\otimes n}\), \(T_n=\vartheta^{-n}\); arbitrary probability p (not necessarily P_n), \(m=p^TWp\), q as usual, \(R_J=\sum_i-\ln(E_qC_i)-\)target. P_n membership residual \(r(p)=\|Wp-T_n\mathbf1\|_\infty\) (and \(\ell_1=\sum|Wp-T_n|\)). Equality crystal = probability supported on an independent set S of C7^{⊠n}; for them \(W_{xy}=0\) for distinct x,y∈S, \(K_x\) diagonal, C_i=1, target=0, hence **R_J=R2=R_phi=R_full=0** and D=surplus=0. Verified numerically R_J≈2e-16 on max-set crystals.

## 1. No equality crystal in P_n: rigorous support-row argument + residuals

If p is supported on independent S and p∈P_n, then for every x∈S: \((Wp)_x=p_x\) (no other support neighbor), so P_n would force \(p_x=T_n\). Summing, \(1=\sum_{x∈S}p_x=|S|T_n\), i.e. \(\vartheta^n=|S|\). But \(|S|\le\alpha(C7^{\boxtimes n})\) and established exact records give \(\alpha(C7^2)=10<\vartheta^2=11.0069157\), \(\alpha(C7^3)=33<\vartheta^3=36.5172833\). Hence **no independent-set-supported equality crystal lies in P_n**.

Quantitative lower bounds for any normalized crystal (support size m≤α_n, any weights):
* at support row x, \(Wp_x=p_x\); for p to match T_n need p_x=T_n. By average deviation,
\[
r(p)\ge\max_{x∈S}|p_x-T_n|\ge\left|\frac1m-T_n\right|\ge\frac1{\alpha_n}-T_n
=\begin{cases}\mathbf{0.00914802772}&n=2\\ \mathbf{0.00291873688}&n=3.\end{cases}
\]
* support \(\ell_1\) residual \(\ge\sum_{S}|p_x-T_n|\ge1-\alpha_n T_n\) = **0.0914802772** (n2), **0.0963183171** (n3); equivalently any unnormalized solution p_x=T_n,S has total mass deficit ≥ those values (normalization forces this gap).

Sampled uniform maximum independent-set crystals (exact witnesses from Phase0):
| n | m=α_n | support residual 1/m−T_n | total ∞ residual | total ℓ1 residual | R_J | D |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 10 | .0091480277 | **.0600541194** | .7023148274 | 2.2e−16 | 0 |
| 3 | 33 | .0029187369 | **.0128723626** | 1.3317096064 | 2.0e−15 | 0 |

Total residual exceeds support lower bound because outside rows receive \(u_1^a/m\) contributions; lower bounds above are rigorous, sampled totals are upper bounds on the min over crystals (not an exhaustive crystal search).

## 2. Equality distributions (D=0) with nonzero R_J; distance to P_n

Any distribution supported in a **single first-coordinate slice** \(p=\delta_a\otimes q\) has w_a=1, only one slice, so slice-surplus D=R_J(p)−R_J(q)=0 and R_J(p)=R_J(q). Taking q∈P_{n−1} gives R_J>0, D=0, but p∉P_n and has large residual:
| n | p | R_J | D | ∞ residual | ℓ1 residual |
|---|---|---:|---:|---:|---:|
| 2 | δ_a⊗p1 (a=0,1,2) | .205000 | **0** | **.21056** | — |
| 3 | δ_a⊗p2 | .234697 | **0** | **.06347** | — |
| 3 | δ_0⊗p1² | .410000 | **0** | **.06347** | — |

No such equality distribution is near P_n (∞ residual ≥.06347 at n3, much larger than sampled max-crystal .01287); no zero-residual equality example. (For q∈P_{n−1}, W_n(δ_a⊗q)=W_1δ_a⊗T_{n−1}1; its mismatch at the occupied slice/outside gives at least \(|\vartheta^{-1}-1|\vartheta^{-(n-1)}=.21056\) n2 / .06347 n3.) No example found with D→0 and residual→0.

## 3. Tradeoff D (surplus) vs face residual

Mixtures \(p_t=(1-t)\,\text{P-n point}+t\,\text{crystal}\), linear residual \(r(p_t)=t r(\text{crystal})\) since face point residual0.
* **n3 H → max crystal** (H: D=.08125121,R_J=.08125121,r=0; crystal m33: D=R_J=0,r∞=.01287236):
  t=0 D=.081251,r=0; t=.001 D=.082955,r=1.29e−5; t=.01 D=.097904,r=1.29e−4; t=.05 D=.156390,r=6.44e−4; t=.2 D=.278618 (max), r=.002574; t=.4 D=.276528,r=.005149; t=.6 D=.201115,r=.007723; t=.8 D=.098376,r=.010298; t=1 D=0,r=.012872. D **increases initially** (slope +1.70), no dip toward0 near P_n; D only returns to0 at residual→.01287.
* **n2 p2 → max crystal** (p2: D=.11421466,R_J=.23469653,r=0; crystal m10: D=0,r∞=.06005412):
  t=.01 D=.113738,r=.000601; t=.05 D=.111520,r=.003003; t=.1 D=.108099,r=.006005; t=.25 D=.094556,r=.015014; t=.5 D=.067206,r=.030027; t=.75 D=.036351,r=.045041; t=1 D=0,r=.060054. D decreases slowly (initial slope −.0539 per t; dD/dr≈−.90); to drive D small needs residual O(.01–.05), not near P_n. No D→0 with residual→0.

## 4. Verdict / gaps

* **Excluded rigorously:** no independent-set-supported equality crystal (R_J=0) can belong to P_n; support lower bounds \(r_\infty\ge.0091480\) (n2), .00291874 (n3); \(r_{\ell1}\ge.0914803\), .0963183. Sampled max-crystal total residuals .06005/.01287.
* **Equality with nonzero R_J:** single-slice δ⊗q gives D=0,R_J=.205/.235/.410 but residual .2106(n2)/.0635(n3); not near P_n; no near-P_n equality found.
* **Tradeoff:** along H→crystal n3 D rises before falling to0 only at residual .01287; along p2→crystal n2 D falls slowly with derivative dD/dr≈−0.90, reaching0 only at residual .06005. **No D→0 near P_n** in these families; no lower-bound proof for arbitrary distributions/D optimization beyond samples.
* No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).

## 5. Files

* `scripts/01_exclusion.py` → `outputs/01_exclusion.json` — crystal residuals/R_J/D, equality slice examples, n2/n3 tradeoff tables/slopes.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.
