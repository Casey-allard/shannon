# Clean-Room Upper-Bound Obstructions & Tangent-Polytope Audit

**Date:** 2026-12-19  
**Goal:** Calibrated against the 4-graph compass ($C_5 \mapsto \sqrt{5}$, $C_7 < \vartheta(C_7) \approx 3.317667$, $\overline{C_7} \in (2.109916, \sqrt{5}]$, $G_{27} \le 7 < 9$), test genuinely new $\boxtimes$-submultiplicative upper-bound families beyond Lovász $\vartheta$ and Haemers/partition rank, plus the $s = u_1^+$ tangent-polytope conflict-rate obstruction.

## Summary of 5 Proved Obstructions

| # | Family | Calibration ($C_5, C_7, G_{27}$) | Mechanism / Proof |
|---|---|---|---|
| 1 | **Single-matrix cone-pair SDPs** $\Phi_{\mathcal{A},\mathcal{B}}(G) = \inf\{t : X\in\mathcal{A}\text{ fits }G,\, tX-J\in\mathcal{B}\}$ (incl. $\Phi_{\mathcal{DNN}}$) | `2.2361, 3.3177, 9.0` | Collapses to $\vartheta = \vartheta' = \Phi_{\mathcal{DNN}}$ on $C_5, C_7, \overline{C_7}, G_{27}$. |
| 2 | **Non-PSD operator-norm rescaling** $\Psi_{\text{op}}(X) = \sup_{w\in\Delta}\|D_w^{1/2} X D_w^{1/2}\|_{\text{op}}^{-1}$ | `2.0, 3.0, 6.0` | Breaks $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$: $\Psi_{\text{op}}(I - A(C_5)) = 2$, so $\Psi_{\text{op}}^2 = 4 < 5 = \alpha(C_5^{\boxtimes 2}) \le \Psi_{\text{op}}((I-A)^{\otimes 2})$. |
| 3 | **Kronecker-closed 4-point SDPs** (`Las_2`-style) | `2.2361, 3.3177, 9.0` | Allowing coordinate-swap entries $M_{(x_1,x_2),(x_2,x_1)} \neq 0$ creates 4-vertex independent-set cross-terms under $M_G \otimes I_H$; zeroing swaps collapses the SDP to $\vartheta(G^{\boxtimes 2}) = \vartheta(G)^2$. |
| 4 | **DNN relaxation of $m_n(s) = \min_{p\in\Delta} p^T W_1(s)^{\otimes n} p$** for all $s > u_1$ | flat at $\vartheta^{-n}$ | On $C_5, C_7, G_{27}$, $X_{\text{Lovasz}} \in \mathcal{DNN}$ is supported on non-edges + diagonal, so $\langle W_n(s), X_{\text{Lovasz}}^{\otimes n}\rangle = \vartheta^{-n}$ for *every* $s \in \mathbb{R}$. The entire drop of $m_n(s)$ past $u_1$ is a $\mathcal{CP}$ vs. $\mathcal{DNN}$ gap. |
| 5 | **Copositive-Multiplier Squeeze** (Parrilo $\mathcal{K}_r$, $r \ge 1$) | collapses to $\overline{\chi}_f$ (`2.5, 3.5, 9.0`) | Taking the Horn matrix $B = 2(I + A(C_5)) - J_5 \in \mathcal{K}_1^5 \setminus \mathcal{K}_0^5$ (exact degree-6 SOS identity verified to `6.82e-13`) and $A = \sqrt{5}\,X_{\text{Lovasz}}(C_5) \in \mathcal{DNN}_5$, the size-5 independent set $S \subset C_5^{\boxtimes 2}$ gives $v^T(B \otimes A)v = 10\sqrt{5} - 25 = -2.63932023 < 0$. Hence $\mathcal{K}_1^5 \otimes \mathcal{DNN}_5 \not\subseteq \mathcal{COP}_{25}$; shrinking $\mathcal{A}$ to $\mathcal{K}_1^* = \mathcal{CP}_5$ collapses $\Phi$ to $\overline{\chi}_f$. |

## Tangent-Polytope $P_0(G^{\boxtimes n})$ & $\mathbb{F}_7^5$ Findings

- At the PSD boundary $u_1 = (2\cos(\pi/m))^{-1}$, the tangent polytope $P_0(G^{\boxtimes n}) = \{p \in \Delta : W_1(u_1)^{\otimes n} p = \vartheta^{-n}\mathbf{1}\}$ has right-derivative conflict rate:
  - $C_5$: $n=1 \to 0.2111$, **$n=2 \to 0.0000$** (exact via 1D subgroup $\langle(1,2)\rangle \subset \mathbb{Z}_5^2$).
  - $C_7$: $n=1 \to 0.2341$, **$n=2 \to 0.1940$**, $n=3 \to 0.2074$.
  - $G_{27}$: $n=1 \to 4/9 = 0.4444$.
- Exhaustive check over **all** 2D subspaces $H \subset \mathbb{F}_7^5$: **0** cover all 48 nonzero modes with $\{\pm 3\}$.
- Verified exact 343-point linear subgroup independent set in $C_7^{\boxtimes 5}$ ($G = [I_3 \mid A]$, $A = [[2,1],[1,3],[3,6]] \bmod 7$; $343^{1/5} = 3.2141$); projecting it onto $P_0(C_7^{\boxtimes 5})$ retains only `43.6%` mass on the set and yields $\bar{a}_5(u_1^+) = 0.4109$.

## Reproduce

```bash
python3 verify_clean_room_obstructions.py
```
