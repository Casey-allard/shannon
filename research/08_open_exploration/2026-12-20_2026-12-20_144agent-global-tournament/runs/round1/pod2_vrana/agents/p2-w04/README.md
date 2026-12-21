# p2-w04 — vertex-weighted / orbit-wise theta-body and anti-blocking cones

| Field | Value |
| :--- | :--- |
| Agent | `p2-w04` (subteam `vertex_weighted`) |
| Pod | `pod2_vrana` |
| Campaign | `2026-12-20_2026-12-20_144agent-global-tournament` |
| Assignment | orbit-wise / vertex-weighted theta-body and anti-blocking cones with graph-dependent multiplicative weights that break E-vs-Ebar symmetry |
| Gate observed | **`2026-12-20-v6`** (the live `checks/verify_candidate.py` advanced from v4→v5→v6; each candidate's `gate_result.json` is the current v6 result). v5 added the 14 keys incl. `C9`, `Pet` and known lower bounds; v6 added co-homomorphism monotonicity `Cbar7<=C5<=C7` and relative Gate-3 margins. |
| Outcome | **one provisional finite-gate survivor** `P2-W04-CLOSEDWALK-FCC`; **six kills** retained with smallest falsifying witnesses; four structural no-go statements for symmetric reductions. |
| Not proved | No all-d / spectral-point theorem. Passing the finite gate is provisional only; the global tensor-closure of the survivor's *intersected* corner is not proved. Corridor unchanged. |

## 1. Survivor (provisional, gate v6 PASS)

**`P2-W04-CLOSEDWALK-FCC`** — closed-walk weighted fractional-clique-cover corner.

For a graph $G$ let $N(G)=I+A_G$ and
$$c_j(v,G)=\big(N(G)^j\big)_{vv}\quad\text{(closed walks of length $j$ rooted at $v$)}.$$
Set the vertex weights
$$w_v(G)=c_4(v,G)^{3}\,c_5(v,G)^{-2.23}.$$
Let $\operatorname{QSTAB}(G)=\{x\ge 0:\sum_{v\in C}x_v\le 1\ \forall\text{ cliques }C\}$ and let
$\operatorname{QSTAB}(G)^\circ$ be its anti-blocking dual (downward closure of
$\operatorname{conv}\{\mathbf 1_C:C\text{ clique}\}$). Define the convex anti-blocking corner
$$C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap \operatorname{STAB}(G)^\circ,\qquad
\phi(G)=\frac{1}{\max_{b\in C(G)}\min_v b_v}.$$

**Structural properties.**
- *Tensor-multiplicative weights:* $N(G\boxtimes H)=N(G)\otimes N(H)$, hence
  $c_j((u,v),G\boxtimes H)=c_j(u,G)c_j(v,H)$ and $w_{(u,v)}(G\boxtimes H)=w_u(G)w_v(H)$.
- *Corner closure:* $\operatorname{QSTAB}^\circ$ is tensor-closed (products of cliques are cliques), so $D_w\operatorname{QSTAB}^\circ$ is tensor-closed.
- *Validity:* intersecting with $\operatorname{STAB}(G)^\circ$ makes $C(G)\subseteq\operatorname{STAB}(G)^\circ$ valid on every graph.
- *Scalar value:* on a regular vertex-transitive graph (all 14 gate graphs except `P3`, `P6`) the maximizing point is uniform, so
  $$\phi(G)=\bar\chi_f(G)/w_{\text{const}}(G)\quad\text{whenever this is }\ge\alpha(G).$$
  `P3` and `P6` are non-regular and are evaluated by the exact LP over cliques, maximal independent sets and the uniform-radius variable.
- *Why it breaks E↔Ebar symmetry:* $\bar\chi_f(C_7)=\tfrac72$ and $\bar\chi_f(\overline{C_7})=\tfrac73$ are both shifted, but by different local-walk factors: $w(C_7)=1.0676$ vs $w(\overline{C_7})=0.9669$ (since $c_4(C_7)=19,c_5(C_7)=51$ differ from $c_4(\overline{C_7})=93,c_5(\overline{C_7})=451$). The weights are constant per vertex-transitive graph but graph-dependent and multiplicative on strong products.

**Gate-v6 values** (full precision in `output.json` and `candidates/P2-W04-CLOSEDWALK-FCC/output.json`):

| Kbar2 | Kbar3 | Kbar4 | P3 | C4 | P6 | C9 | Pet | C5 | C7 | Cbar7 | C5⊠C5 | C7⊠C7 | C7⊠Cbar7 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.000000 | 3.000000 | 4.000000 | 2.436977 | 2.068510 | 3.373721 | 4.215346 | 5.306768 | 2.551611 | 3.278602 | 2.406255 | 6.510717 | 10.749233 | 7.889153 |

Margins: $C_7$ below $\vartheta(C_7)$: **0.0390649**; $C_7$ above the Lean floor 3.2588400662: **0.0197622**; $\overline{C_7}$ above $\vartheta(\overline{C_7})$: **0.2963386**; $C_5-\sqrt5$: **0.3155426**; complement product $-7$: **0.889153**; $C_4-2$: **0.068510**; $P_3-2$: **0.436977**; $P_6-3$: **0.373721**; $C_9-4$: **0.215346**; Pet$-4$: **1.306768**. Products satisfy $\phi(G\boxtimes H)=\phi(G)\phi(H)$ to $\le 2\times10^{-15}$. Monotonicity $\overline{C_7}\le C_5\le C_7$ holds (2.4063 ≤ 2.5516 ≤ 3.2786).

**Caveat (honest status).** This is a *finite-gate survivor only*. Validity of $C(G)$ on all graphs is by construction. $D_w\operatorname{QSTAB}^\circ$ is tensor-closed, but the intersection with $\operatorname{STAB}^\circ$ is not proved tensor-closed in general ($\operatorname{STAB}^\circ$ is not tensor-closed because $\alpha$ is supermultiplicative); the scalar values are exactly multiplicative on the vertex-transitive gate products. The evaluator implements the scalar value on the 14 gate graphs (closed form on regular ones, LP on `P3`,`P6`). Adversarial verification required; do not quote as a proof or as a movement of $\Theta(C_7)$.

## 2. Kills (all retained with negative `gate_result.json`)

| Candidate | Mechanism | Failed v6 checks | Smallest falsifying witness |
|---|---|---|---|
| `P2-W04-DEG-FCC` | degree scaling $w_v=(\deg v+1)^{1/20}$ of the fcc corner; passed the old 9-key v4 gate | `gate0.known_lower_bound.C4` | $\phi(C_4)=2/3^{0.05}=1.893102<2=\alpha(C_4)$ (deficit 0.106898). C4 and C7 are both 2-regular, so degree-only weights cannot separate them. |
| `P2-W04-PINNED-FCC-050` | root-pinned weighted fcc: $w_0=\tfrac12$, $w_v=1$; **passes the target window** ($C_7=3.25<\vartheta$, $\overline{C_7}=13/6>\vartheta(\overline{C_7})$, product 7.0417≥7, $C_5=2.25≥\sqrt5$) | `gate0.P3`, `gate0.C7`, `gate1.validity.Kbar_2/3/4`, all 3 submult | $\phi(\overline K_2)=1.5<2$ (deficit 0.5); also $\phi(P_3)=1.5<2$ and $C_7=3.25<3.25884$ floor. |
| `P2-W04-MAXIS-FCC-112` | weight $\lambda=1.12$ on a lexicographically first maximum independent set, fcc divided by $\lambda$; **passes gate0, Gate 2, Gate 3 and target window** | all 3 `gate1.submultiplicative.*` | $C_5^{\boxtimes2}$ excess $=5.714286-2.339286^2=+0.242028$; $C_7^{\boxtimes2}$ excess $+0.409439$; $C_7\boxtimes\overline{C_7}$ excess $+0.336735$. Non-product (max-IS) weighting is not tensor-multiplicative. |
| `P2-W04-ROOTWALK-FCC-MEAN` | rooted weights $w^{(s)}_v=(I+A)_{vs}$, fcc averaged over roots and divided by mean(w); valid and submultiplicative | `gate0.P3`, `gate3.C7_below_vartheta` | $\phi(C_7)=14/3=4.666667\ge\vartheta(C_7)$ (excess 1.3490); $\phi(P_3)=5/3=1.6667<2$. |
| `P2-W04-ORBIT-THETA` | orbit-uniform weighted theta on vertex-transitive graphs reduces identically to $\vartheta$ | `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` | boundary point: $\phi(C_7)=\vartheta(C_7)$, $\phi(\overline{C_7})=\vartheta(\overline{C_7})$, exact strict margins 0 (product 7), treated as kill under the rounding rule. |
| `P2-W04-DELETED-THETA` | vertex-deleted theta $\phi(G)=\frac{n}{n-1}\theta(G-v)$ | `gate0.P3`, `gate3.C7_below_vartheta` | $\phi(C_7)=\tfrac76\theta(P_6)=3.5\ge\vartheta(C_7)$ (excess 0.18233); $\phi(P_3)=\tfrac32\theta(K_2)=1.5<2$. |

## 3. Structural no-go results for symmetric / orbit reductions

1. **Orbit-only weights collapse to uniform.** `C5`, `C7`, `Cbar7` are vertex-transitive (automorphism group orders 10, 14, 14; single orbit), and the 14 gate graphs are these graphs, their strong products and $\overline K_m$, hence vertex-transitive. Any Aut-invariant vertex weight is constant; weighted theta is homogeneous ($\theta_{c\mathbf1}=c\theta$), so normalized orbit-weighted theta $=\vartheta$ identically; weighted fcc similarly reduces to $\bar\chi_f$ (which gives $(C_5,C_7,\overline{C_7})=(2.5,3.5,7/3)$, failing the $C_7$ target). Degree, triangle count and closed-neighbourhood size are constant on each gate graph (see `output.json` → `structural_no_go.orbit_local_weights`).
2. **Symmetrized weighted theta cannot beat $\vartheta$.** $\theta_w(G)=\max_{X\in S(G)}\langle\sqrt w\sqrt w^T,X\rangle$ is convex and homogeneous of degree 1 in $w$. For root-averaged tensormultiplicative weights on a vertex-transitive $G$, $\frac1n\sum_s w^{(s)}=\overline w\,\mathbf1$, so $\frac1n\sum_s\theta_{w^{(s)}}(G)\ge\theta_{\overline w\mathbf1}(G)=\overline w\,\vartheta(G)$; after mean normalization the value is $\ge\vartheta(G)$. Numeric C7 check: $\frac17\sum_s\theta_{w^{(s)}}=2.0\ge \overline w\,\vartheta(C_7)=1.4219$; normalized 4.6667 ≥ 3.3177.
3. **Valid diagonal scaling of the theta corner never lowers the value.** For $D_w\mathrm{TH}(G)$ with $w\ge0$, validity requires $w_v\le1$ for every vertex (single-vertex independent set). Then $D_w\mathrm{TH}(G)\subseteq\mathrm{TH}(G)$ pointwise, so $f_w(G)\ge f_{\mathbf1}(G)=\vartheta(G)$ on every vertex-transitive $G$. Hence no vertex weighting of the theta body itself can give $\phi(C_7)<\vartheta(C_7)$.
4. **Probability-type weighting of theta cannot raise $\overline{C_7}$.** For a vertex-transitive graph the uniform distribution maximizes the probabilistic refinement $F_\theta(G,P)$; any non-uniform type $P$ gives $2^{F_\theta(\overline{C_7},P)}\le\vartheta(\overline{C_7})$, never strictly above the Gate-3 threshold. So vertex-weighted *types* on top of $\vartheta$ cannot realize the required asymmetry.
5. **Why the v5/v6 C4 floor matters.** The old v4 gate accepted the degree-only candidate at $C_7=3.3129$, but C4 and C7 are both 2-regular with $\bar\chi_f=\alpha$ on C4; any degree-only scaling lowering C7 below $\vartheta$ necessarily takes C4 below 2. The survivor uses local 4- and 5-walk counts that distinguish C4 ($c_4=21,c_5=61$) from C7 ($19,51$) while remaining tensor-multiplicative.

## 4. Reproduce

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  runs/round1/pod2_vrana/agents/p2-w04/script.py            # writes output.json
for c in P2-W04-CLOSEDWALK-FCC P2-W04-DEG-FCC P2-W04-PINNED-FCC-050 \
         P2-W04-MAXIS-FCC-112 P2-W04-ROOTWALK-FCC-MEAN \
         P2-W04-ORBIT-THETA P2-W04-DELETED-THETA; do
  d=runs/round1/pod2_vrana/agents/p2-w04/candidates/$c
  (cd $d && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json)
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
       --manifest $d/manifest.json --json-out $d/gate_result.json
done
```

## 5. Files

- `script.py` — master deterministic analysis; writes `output.json` (all candidate values, gate mirror v6, structural no-go).
- `output.json` — captured master output.
- `submission.json` — machine-readable submission.
- `candidates/P2-W04-CLOSEDWALK-FCC/` — **survivor** (`evaluate.py`, `manifest.json`, `output.json`, `gate_result.json`).
- `candidates/P2-W04-DEG-FCC/`, `candidates/P2-W04-PINNED-FCC-050/`, `candidates/P2-W04-MAXIS-FCC-112/`, `candidates/P2-W04-ROOTWALK-FCC-MEAN/`, `candidates/P2-W04-ORBIT-THETA/`, `candidates/P2-W04-DELETED-THETA/` — kills.

**Status vocabulary:** survivor = `numerical` (finite-gate provisional; not a proof). Kills = `killed`/`refuted` on the stated gate checks.
