# Track 2 (`S3`) Execution Summary — Move 109

**Verified Script:** [`checks/check_track2_strassen_g27.py`](../checks/check_track2_strassen_g27.py) (`python3 -B -W error`: `PASS`)  
**Verified Data:** [`data/track2_strassen_g27.json`](../data/track2_strassen_g27.json)  
**Full Technical Report:** [`phase1_moves/TRACK2_STRASSEN_OPUSA_TENSOR4.md`](../phase1_moves/TRACK2_STRASSEN_OPUSA_TENSOR4.md)

## Key Outcomes

1. **Part (2a) — Opus Theorem A ($C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}$ vs $5^k \cdot 7^\ell$):**
   - **Exact $\alpha(C_5 \boxtimes G_{27}) = 13$ (`OPTIMAL`):** Triply certified via C++ Tomita BnB (`0.30s`), OR-Tools CP-SAT (`0.33s`), and a 1-line Cauchy-interlacing bound using $M'_{C_5} = I_5 - \phi A_{C_5}$ (inertia $(2,1)$) $\otimes (I_{27} - A_{G_{27}})$ (inertia $(6,1)$): $2\cdot 6 + 1\cdot 1 = 13$.
   - **Proved Closures Below Opus Theorem A Cap ($5^k \cdot 7^\ell$):**
     - $C_5^{\boxtimes 2} \boxtimes G_{27}$ (`675v`): $\alpha \in [30, 32] < 35$ (`30` verified `0`-conflict witness; `<= 32` proved by 5-strip projection from exact $\alpha(C_5 \boxtimes G_{27}) = 13$; CP-SAT orbits `7..11` `INFEASIBLE` for `>= 31`).
     - $C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}$ (`18,225v`): $\alpha \in [180, 215] < 245$ (`180` verified `0`-conflict witness; `<= 215` proved from $\alpha(C_5 \boxtimes G_{27}^2) \le 86$ via 5-strip projection).
     - All $\ell \ge 1$ closed for $m=1$ ($C_5 \boxtimes G_{27}^{\boxtimes \ell} < \sqrt{5} \cdot 7^\ell$) and $k=1$ ($C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes \ell} < 5 \cdot 7^\ell$).
   - **Additional Verified `0`-Conflict Witnesses:** $C_5^{\boxtimes 3} \boxtimes G_{27} \ge 65$ (cap `78.26`, UB `80`) and $C_5^{\boxtimes 4} \boxtimes G_{27} \ge 150$ (cap `175`, UB `200`).
   - **Exact Spectral Equivalence & Dual No-Gos (`proved`):** Proving the all-$k$ upper bound $\le 7$ is equivalent to $\exists\,\Phi \in \Delta(\mathcal{G})$ with $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$, and all classical duals (`minrk`/`H_f`, $\vartheta$/$\vartheta'$/LP, and product Hermitian inertia $M_1 \otimes M_2$) provably fail as $k \to \infty$ at fixed $\ell \ge 1$.
   - **Exact Unimodular Minrank of $G_{27}$:** Verified $7 \times 7$ minor `[0,1,2,3,4,5,12]` of $I - A_{G_{27}}$ has $\det = -1$, proving $\operatorname{rank}_{\mathbb{F}}(I - A_{G_{27}}) = 7$ over **every** field $\mathbb{F}$.

2. **Part (2b) — Non-Quantum 4-Tensors (`CR_{0,2}`, `Ref(Q)`, `Class U`, Krein $k=4$, Char-$\neq 2$):**
   - **Refuted Candidates Across Strict 16-Check A3 Gauntlet:** Single-copy $\operatorname{pr}_{\mathbb{F}} / \mathrm{CR}_{0,2}$ ($\ge 3$ on $C_5$, $\ge 4$ on $C_7$), flattening-dominating $\widetilde{\mathrm{CR}}_{0,2}$ ($\ge H_f$), merged-leg pullbacks, all SL-semistable 4-tensors over $\mathbb{C}$ **and every $\mathbb{F}_p$** (`Algebraic K1'` via Farkas' Lemma), all rank-$(3,3,3,3)$ $C_5$ tensors, all symmetric circulants $T_{C_5}(a,b)$, universal clique tensors $T_{\mathrm{clq}}^{(4)}$ over $\mathbb{Z}$ (including $\mathbb{F}_2$), balanced $k=4$ $(+,+,-,-)$ Krein norms ($\mathbb{R}^{m+2,2}$ collapse to $1.005$ and $\|I - A_{G_{27}}\|_{S_1} = 45 \gg 7$), and char-$\neq 2$ affine pole-excluding 4-tensors.
   - **Explicit `Class U` Nullcone Non-Emptiness:** Verified concise $\mathrm{SL}_R^4$-nullcone $C_5$ clique-fitting 4-tensors `T4, T5, Opus_N1` ($R \in \{4,5\}$), which stay $\ge 3.951 > \sqrt{5}$ due to `Lemma E`'s edge-block direct-sum floor. Only non-block-diagonal mismatched-rank `Class U` tensors remain open.
