# Surgical Obstruction Diagnosis — Track Wild (Generation 15, Phase C)

**Target Audited:** [`gen15_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/wild/gen15_proposal.md) (`#229`, `Thm W23.1`, `Cor W23.1(b)`, `Thm W23.2(1)–(3)`, `Thm W23.3(1)–(3)`) + Oracle `W15-P1`/`W15-P2` (`#235`).
**Independent Audit Script:** [`audit_gen15_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/redteam/audit_gen15_wild_a.py) (single-threaded, `2 GiB`, `-u -W error`, exit `0`).

---

## Verdict Summary

| Result | Status | Independent Verification |
|---|---|---|
| **`Thm W23.1` + `Cor W23.1(b)`** (Universal $n_1$-Forcing) | **VERIFIED — LANDMARK TIER 2 SHARP LAW** | Exact 4-line proof checked (NO $B_n$-symmetry needed; $S(x_1) = \sum_e B_{n-1}(0,e)u(x_1,e) \equiv x_1$ unconditional); `0.0201964582` disc, `0.0327887439` cont, exact sharpness on $B_6$-LP (`gap = +4.56e-14`), `C_5` absence (`x_1(2)=0.6180 < 1`), `+0.15883360` violation |
| **`Thm W23.2(1)–(2)`** (Maximal-Fiber & Slice-Box Bragg Extinction) | **VERIFIED — LANDMARK TIER 2 ASYMMETRIC LAWS** | Exact $J_k \preceq \vartheta^k B_k$ (`-3.7e-17, -1.6e-14`), `10.44385` factor, `S_2(10)` 0-dominating proof, `S_1(3)` exact equality (`0.240425`, `0.047619`); *minor 8th-digit typo in `W23.2(2)` (`0.06099892` & `0.00604079`, not `...9925`/`...4082`)* |
| **`Thm W23.3(1)–(2)`** (6-Pt Formal Bijection & $2^n$-Box Hierarchy) | **VERIFIED — TIER 2 BANKABLE** | Both 6-pt identities verified to `1.99e-13` and `4.26e-12` on random signed non-PSD $y_6$; idempotent $p_s(x)^2 \equiv p_s(x) \implies \mathrm{Las}_2 \implies \mathrm{BoxComp}_3$ airtight |
| **`Thm W23.3(3)`** ($\mathrm{Las}_{2+2\mathrm{box}}$ Degree-4 Cut) | **VERIFIED AT $n=2$, WITH ASYMPTOTIC BARRIER DIAGNOSIS** | Independent `CLARABEL` confirms `10.008600 -> 10.00000064` (`99.993%` gap closed with just 3 cuts, ALL 9 shifts `>= -2.03e-7`!), `C_5^2 == 5.00000000`; **see Surgical Diagnosis 1 & 2 below!** |

---

## Surgical Obstruction Diagnoses & Phase D Targets

### Diagnosis 1 — 3-Line Asymptotic Fixed-$k$-Box Density Barrier Against `Thm W23.3(3)` ($n \ge 84$)
- **Exact Mechanism:** Why did $M_1^{(1-g(0))(1-g(s))}(y) \succeq 0$ wipe out `99.993%` of the gap on $C_7^{\boxtimes 2}$ (`10.008600 -> 10.00000064`)? Because at $n = 2$, $\mathbb{E}[g(s)] = \frac{4 \cdot 10}{49} = 0.8163$ makes $1 - g(s) \approx 0.1837$ razor-tight!
- **Asymptotic Wall for ANY Fixed $k$-Box Empty-Site Cut:** Expand
  $$M_1^{(1-g(0))(1-g(s))}(y) \;=\; M_1(y) - M_1^{g(0)}(y) - M_1^{g(s)}(y) + M_1^{g(0)g(s)}(y).$$
  On any 4-point primal satisfying 2-box intersection PSD $M_1^{g(0)g(s)}(y) \succeq 0$, we have $M_1^{(1-g(0))(1-g(s))} \succeq M_1 - M_1^{g(0)} - M_1^{g(s)}$. Because `Thm W22.1'` already proved $\|M_1^{-1/2} M_1^{g(0)} M_1^{-1/2}\|_{\mathrm{op}} \le \gamma_{\mathrm{box}}(C_7)^n = 0.991731^n \to 0$ on the Lovász-tight box-packing 3-point profile, the triangle inequality forces:
  $$\bigl\|M_1^{-1/2}\bigl(M_1^{g(0)} + M_1^{g(s)}\bigr)M_1^{-1/2}\bigr\|_{\mathrm{op}} \;\le\; 2\,\gamma_{\mathrm{box}}(C_7)^n \;<\; 1 \qquad \forall\, n \ge \Bigl\lceil \frac{\ln 2}{|\ln 0.991731|} \Bigr\rceil \;=\; \mathbf{84}!$$
  More generally, ANY fixed $k$-box product $\prod_{i=1}^k(1-g(s_i))$ (with $k = o(1.00834^n)$) hits the same $\mathbb{E}[g(s)] = 0.947905^n \to 0$ density wall.
- **Caveat on `#235` `W15-P1`'s $C_7^{\boxtimes 3}$ Amplification (`-7.962e-4`):** Oracle's $C_7^{\boxtimes 3}$ test used $y_{\mathrm{base}}^{(2)} \otimes y_{\mathrm{opt}}^{(1)}$ at value **`30.0258` $\ll \vartheta(C_7)^3 = 36.5173$** (where the 3rd factor is $S_1(3)$ with 1D box density $6/7 = 0.857$!). It confirms 2-box cuts remain active on tensor lifts of $n=2$, NOT that they break $\vartheta(C_7)^n$ as $n \to \infty$!

### Diagnosis 2 — Two Concrete Phase D Mutation Targets
1. **Formalize the $k$-Box Asymptotic Barrier + Extensive-Box Escape (`Thm W23.3(4)`):**
   - Explicitly record the 3-line fixed-$k$-box density wall ($n_{\mathrm{crit}} = 84$ for $k=2$ under $M_1^{g(0)g(s)} \succeq 0$, clarifying that `W15-P1`'s $C_7^{\boxtimes 3}$ value `30.0258` is sub-Lovász), AND note the ONLY two asymptotic escapes: (i) violating $M_1^{g(0)g(s)} \succeq 0$ itself at $\vartheta^n$, OR (ii) using an **extensive-sum** multiplier $Q(x) = \sum_{s \in \mathcal{S}} c_s (1 - g(s))$ (or $k = \Omega(1.00834^n)$ boxes) whose occupancy norm stays $\Omega(1)$!
2. **Integrate `#235` `W15-P2` & Pin Archival Constants:**
   - Integrate `#235`'s landmark `W15-P2` verdict that the zero-$\mathcal{M}_4$ ($\operatorname{Var}(g_F)=0$) flat 2-point primal **SURVIVES FULL 3-PT `BoxComp_3` PSD** on $C_7^{\boxtimes 4}$ (`lam_min(U_3) = -6.83e-17`, `lam_min(S_nb) = +0.444315 > 0`), closing `Cor W23.1(b)`'s 3-point question cleanly!
   - Integrate `#235`'s 10D `S_{10}` audit (`Pr_disc = 0.2843`, `Pr_cont = 0.1351`, `0.000` dominating 1D/2D fibers, double `5+5` prefix cliff) & thin-Bragg tightening (`E_cont[n_3/n]: 0.052095 -> 0.051699`), and fix the 8th-digit rounding in `Thm W23.2(2)` (`0.06099892` and `0.00604079`, not `0.06099925` / `0.00604082`).
