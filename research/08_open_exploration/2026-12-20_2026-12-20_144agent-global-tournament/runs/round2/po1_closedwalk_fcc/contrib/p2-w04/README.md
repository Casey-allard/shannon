# PO-1 lead contribution — `p2-w04`: refutation of `P2-W04-CLOSEDWALK-FCC`

**Workstream:** PO-1 (ORD-7), `runs/round2/po1_closedwalk_fcc/`
**Agent:** `p2-w04` (lead) · **Tree:** `c5f2cc0dd3e255de` · **Task:** `task-13`
**Verdict:** **REFUTED / KILLED** (proof-level, exact arithmetic). No all-graph proof exists: the object fails Vrana co-homomorphism monotonicity (gate v7) and tensor closure, and P1–P4 witnesses exist.

## Frozen object (Round-1, not modified)
For every finite graph $G$: $N(G)=I+A_G$, $c_j(v,G)=((N(G))^j)_{vv}$,
$w_v(G)=c_4(v,G)^3 c_5(v,G)^{-2.23}$,
$C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap\operatorname{STAB}(G)^\circ$,
$\varphi(G)=1/\max_{b\in C(G)}\min_v b_v$.
Frozen files: `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` (sha256 in the workstream report).

## My proof-level results

### 1. Tensor-closure counterexample on `C17` (`counterexample_c17.py` → `output_c17.json`)
On `C17`: every vertex has `c4=19`, `c5=51` (exact integer matrix powers), so
$w_v=s=19^3/51^{223/100}=1.0675280867\ldots$.
Exact big-integer certificate `(16*19^3)^100 >= 17^100 * 51^223` proves $s\ge 17/16=1.0625$.
- $b=c=(1/8,\ldots,1/8)\in\mathbb{R}^{17}$.
- $b\in\operatorname{STAB}(C_{17})^\circ$ since $\alpha(C_{17})=8$ (no independent 9-set, verified exactly).
- $b/w=(1/(8s))\mathbf 1=\sum_{e}\frac{1}{16s}\mathbf 1_e$ with total edge weight $17/(16s)\le1$, so $b/w\in\operatorname{QSTAB}(C_{17})^\circ$; hence $b\in C(C_{17})$.
- $C_{17}\boxtimes C_{17}$ has the explicit independent set $I$ of size **68** listed in `output_c17.json` (0 bad pairs, exact check).
- $\sum_{(u,v)\in I} b_u c_v=68\cdot(1/8)^2=68/64=17/16>1$.

Thus $b\otimes c\in C(C_{17})\otimes C(C_{17})$ but $b\otimes c\notin\operatorname{STAB}(C_{17}\boxtimes C_{17})^\circ\supseteq C(C_{17}\boxtimes C_{17})$: **tensor closure fails**.

### 2. Independent audit of team refutations (`audit_team_refutations.py` → `output_audit.json`)
- **C7 tensor closure (p2-w11):** independently re-derived with exact rational interval arithmetic. $w=19^3/51^{223/100}$, $b=c=(H,L,L,L,L,L,H)$, $L=2(w-1)$, $H=5-4w$; identities $H+2L=1$, $H+\frac52L=w$, STAB over all $2^7$ subsets, QSTAB via edge weights $\lambda_{06}=(6-5w)/w$, $\lambda_e=(w-1)/w$; independent $J$ of size 10 with weight $H^2+4HL+5L^2=1+4(w-1)^2>1$ (lower bound $1.018240123$ using $w\in[1067528/10^6,1067529/10^6]$). All exact checks pass.
- **P4 co-homomorphism (pod1-limits / p1f-w2):** six exact co-homomorphisms verified on complements: $P_3\le\overline K_2$, $C_4\le\overline K_2$, $P_6\le\overline K_3$, $P_6\le C_7$, $P_3\le C_4$, $P_3\le\overline C_7$. Independent LP values reproduce Round-1 values: $\varphi(P_3)=2.436977$, $\varphi(C_4)=2.068510$, $\varphi(P_6)=3.373721$, $\varphi(C_7)=3.278602$, $\varphi(\overline K_2)=2$, $\varphi(\overline K_3)=3$, $\varphi(\overline C_7)=2.406255$. Exact integer certificates: $21^{223}>729^{100}$ and $61^{223}>21^{300}$.
- **p2-w02 pullback + P3 additivity:** hom $\bar P_6\to\bar C_7$, map $[0,0,4,4,2,2]$, verified. Uniform $b=c\mathbf 1_7\in C(C_7)$ pulls back to a vector whose weighted QSTAB sum over independent set $\{0,2,5\}$ of $P_6$ is $1.029011936856>1$ (exact integer certificate true). Disjoint-union additivity fails: $\varphi(P_6)=\varphi(P_6)+\varphi(K_2)-$ defect: $\varphi(P_6)=3.373720864$, $\varphi(K_2)=1$, sum $4.373720864$, while $\varphi(P_6\sqcup K_2)=4.319778511$ (defect $0.053942353$).
- **Gate v7 rerun** (`v7_recheck/gate_result_v7.json`, private copy of the frozen candidate): failed checks exactly
  `gate0.monotonicity.P3_le_Kbar_2` (2.436977>2), `gate0.monotonicity.C4_le_Kbar_2` (2.068510>2), `gate0.monotonicity.P6_le_Kbar_3` (3.373721>3), `gate0.monotonicity.P6_le_C7` (3.373721>3.278602).

### 3. What is NOT claimed
No proof of the tensor closure is claimed; it is false. The scalar 14-key gate values of Round 1 remain numerically reproducible but are not a spectral point. No new Θ(C₇) bound. No claim against other workstreams.

## Files and hashes (sha256)
- `counterexample_c17.py` — `45c52fca51f3c3bbf0eee9d358c112d4a67c59ff6bb19e8d5d302f1469640b92`
- `output_c17.json` — `e38b792b8a7eacd1d49cb06f3bb981804f49768b430d4a631a0c89c022cc97af`
- `audit_team_refutations.py` — `c617bae3eb642995ce458c4585e98591570d9bfd1d11ccb8e768e74d1dc17a4d`
- `output_audit.json` — `25535357f34fec5cf284c576e6fd8d676acaa8af7cb952428ad6307073e1ce1b`
- `v7_recheck/gate_result_v7.json` — `82f607b4ac9fcdb44d65f0ccb284d2bbf7578a09b34851109507b56d4f491bb8`
- `search_closure.py` — exploratory LP/MILP pair search (no proof value; found max 1.0 on pairs with product ≤42 vertices).

Reproduce:
```bash
cd runs/round2/po1_closedwalk_fcc/contrib/p2-w04
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error counterexample_c17.py > output_c17.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error audit_team_refutations.py > output_audit.json
```

**Status:** `refuted` (computer-assisted exact arithmetic).
