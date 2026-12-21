# PO-1 KILL ADDENDUM — `P2-W04-CLOSEDWALK-FCC` refuted

**Workstream:** PO-1 (ORD-7) · **Lead:** `p2-w04` · **Tree:** `c5f2cc0dd3e255de` · **Task:** `task-13`
**Status:** **KILLED / REFUTED** (proof-level, exact arithmetic). Search STOPPED per root `ROUND2_REDIRECT.md`. No Θ(C₇) bound moved.

## Object
$N(G)=I+A_G$, $c_j(v,G)=((N)^j)_{vv}$, $w_v=c_4^3 c_5^{-2.23}$, $C(G)=D_{w(G)}QSTAB(G)^\circ\cap STAB(G)^\circ$, $\varphi(G)=1/\max_{b\in C(G)}\min_v b_v$.
Frozen Round-1 files in `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` (untouched).

## 1. Gate v7 failure (co-homomorphism monotonicity / Vrana P4)
Shared v7 verifier on a private copy: **4 failed checks**, `passed: false`:

| check | observed | required |
|---|---|---|
| `gate0.monotonicity.P3_le_Kbar_2` | φ(P3)=2.4369773604518072, φ(K̄2)=2 | P3 ≤ K̄2 |
| `gate0.monotonicity.C4_le_Kbar_2` | φ(C4)=2.068510089292281, φ(K̄2)=2 | C4 ≤ K̄2 |
| `gate0.monotonicity.P6_le_Kbar_3` | φ(P6)=3.373720863910995, φ(K̄3)=3 | P6 ≤ K̄3 |
| `gate0.monotonicity.P6_le_C7` | φ(P6)=3.373720863910995, φ(C7)=3.278602262107158 | P6 ≤ C7 |

Exact homomorphisms on complements (edge-verified): `P3≤Kbar_2` `[0,0,1]`; `C4≤Kbar_2` `[0,0,1,1]`; `P6≤Kbar_3` `[0,0,2,2,1,1]`; `P6≤C7` `[0,0,4,4,2,2]` (identity on 0..5 also valid). Exact certificates: `21^223>729^100` (φ(P3)>2), `61^223>21^300` (φ(C4)>2), `19^300·7^223·4^100 > 5^100·9^300·17^223` (φ(P6)>φ(C7)). Rerun: `contrib/p2-w04/v7_recheck/gate_result_v7.json`.

## 2. Tensor closure $C(G)\otimes C(H)\subseteq C(G\boxtimes H)$ is FALSE
- **C7 (algebraic, p2-w11/p2-w08/p2-w07/pod1-limits):** $w=19^3/51^{223/100}$, $b=c=(H,L,L,L,L,L,H)$, $L=2(w-1)$, $H=5-4w$; $b\in C(C_7)$; an explicit independent 10-set $J$ has weight $H^2+4HL+5L^2=1+4(w-1)^2=1.01824017>1$.
- **C7 (exact rational, p2-w05/p2-w06/p1a-addcomb):** entries $27/200$ and $73/100$, independent 10-set, weight $40729/40000=1.018225>1$.
- **C9 (p1f-w2):** $b=(2w_0/9)\mathbf1_9\in C(C_9)$; explicit independent 18-set gives $(8/9)w_0^2=1.01299219>1$, certified by `8^50·6859^100 > 9^50·51^223`.
- **C17 (p2-w04):** $b=c=(1/8)\mathbf1_{17}\in C(C_{17})$; explicit independent **68**-set gives **17/16=1.0625>1**; exact certificate `(16·19^3)^100 >= 17^100·51^223`.

## 3. Other Vrana axiom failures (P2/P3/P4 witnesses)
- **P4 pullback (p2-w02/p2-w09):** hom $\bar P_6\to\bar C_7$; uniform $b=c\mathbf1_7\in C(C_7)$ pulls back to a vector failing $C(P_6)$: weighted QSTAB sum over independent $\{0,2,5\}$ is `1.029011936856>1`. Point-mass: $e_0\in C(C_7)$ but pullback $e_0\notin C(P_6)$.
- **P3 disjoint union (p2-w02/p2-w09):** $\varphi(P_6)+\varphi(K_2)=4.373720863911 > \varphi(P_6\sqcup K_2)=4.319778510637$ (defect `0.053942353274`).
- **P2 chain rule (p2-w09):** $G=C_5,H=K_2,P=\delta_{(0,0)}$ fails the second P2 inequality by `+0.029480073` bits.
- **Normalization/range (p2-w09):** $F(\overline{C_7},\delta)=0.044397047>0=H(\delta)$; exact sign certificate $c_4^{300}<c_5^{223}$.
- P1 concavity alone holds; insufficient.

## 4. Conclusion
`P2-W04-CLOSEDWALK-FCC` is **not a Vrana spectral point**. The Round-1 scalar 14-key pass was a finite diagnostic and is superseded by gate v7. No all-graph proof is possible (the statements are false). No further closure-search was performed after the root STOP order.

See `ROUND2_REPORT.md` / `ROUND2_REPORT.json` for the full PO-1 team summary and hashes.
