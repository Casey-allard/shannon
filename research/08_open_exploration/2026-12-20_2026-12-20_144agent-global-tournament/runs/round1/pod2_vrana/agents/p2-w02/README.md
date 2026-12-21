# P2-W02 — `poset_closure`: minimal Vrana poset, finite LP closure, interval audit and partial-functional candidate

**Agent:** `p2-w02` · **Pod:** `pod2_vrana` · **Subteam:** `poset_closure`
**Gate:** `2026-12-20-v6` final rerun (14 Species-2 keys; **38/38 checks passed**; the earlier v5 run also passed 35/35) · **Candidate:** `P2-W02-POSET-CLOSURE-01` — **gate PASSED**.

## 0. Executive answer

Let $x_G := F(G,u_G)=\log_2\phi(G)$ be the log-value at the uniform type, and let $\phi(G)=2^{x_G}$ for the vertex-transitive graphs on which uniform maximises $F$. We built the strong-product / disjoint-union co-homomorphism closure of the minimal poset $\{K_2,P_6,C_5,C_7,\overline{C_7},C_9,\mathrm{Pet}\}$ (plus complements needed for complement duality), truncated at **13 vertices**: **311 isomorphism classes, 19 vertex-transitive**. Every uniform-type Vrana consequence was encoded linearly and solved with HiGHS:

- **Q1.** Exact feasible intervals (all values $\phi=2^x$; LP floats verified against exact closed forms):

| System | $\phi(C_7)$ | $\phi(\overline{C_7})$ | target window $\phi(C_7)<\vartheta(C_7)$, $\phi(\overline{C_7})>\vartheta(\overline{C_7})$ |
|---|---|---|---|
| **S0** poset axioms, **no analytic upper anchor** | $[3686^{1/7},\,4]=[3.232272032089434,\,4]$ | $[2,\,2^{(7/5)(2-h(2/7))}]=[2,\,3.013899277854376]$ | feasible |
| **S1** S0 + universal $\overline\chi_f$ upper anchor | $[3686^{1/7},\,7/2]=[3.232272032089434,\,3.5]$ | $[2,\,7/3]=[2,\,2.333333333333333]$ | feasible |
| **S1 + certified $\Theta(C_7)$ lower bound** | $[3.2588407547461085,\,3.5]$ | $[2,\,7/3]$ | feasible |
| **Sθ-other** $\vartheta$ fixed on all vt graphs except $C_7,\overline{C_7}$ | $[3.232272032089434,\,3.5]$ | $[\vartheta(\overline{C_9}),\sqrt5]=[2.064177772475912,\,2.23606797749979]$ | feasible |
| **Sθ-upper** $\vartheta$ upper anchor $x_G\le\log_2\vartheta(G)$ on all vt graphs | $\{\vartheta(C_7)\}=\{3.3176672073940954\}$ | $\{\vartheta(\overline{C_7})\}=\{2.1099162641747427\}$ | **infeasible** |

  In S1 the joint projection for $(x_{C_7},x_{\overline{C_7}})$ is the exact quadrilateral with vertices
  $A=(L,\log_2(7/L))$, $B=(L,\log_2(7/3))$, $C=(\log_2(7/2),\log_2(7/3))$, $D=(\log_2(7/2),\log_2 2)$, where $L=\log_2(3686)/7$; i.e.
  $L\le\phi(C_7)\le 7/2$, $2\le\phi(\overline{C_7})\le 7/3$, $\phi(C_7)\phi(\overline{C_7})\ge 7$, together with $\phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7)$. All four vertices are LP-feasible. Under the strict target window the projection is exactly $\{L\le\phi(C_7)<\vartheta(C_7),\ \vartheta(\overline{C_7})<\phi(\overline{C_7})\le 7/3,\ \phi(C_7)\phi(\overline{C_7})\ge 7\}$; a strict margin $10^{-4}$ is feasible and the maximum possible $C_7$ margin is $\vartheta(C_7)-3686^{1/7}=0.0853951753$ (or $\vartheta(C_7)-3.2588407547=0.0588264526$ with the certified lower bound).
  Other keys in S1: $\phi(C_5)\in[\sqrt5,5/2]$, $\phi(C_9)\in[4,9/2]$, $\phi(\overline{C_9})\in[2,9/4]$, $\phi(\mathrm{Pet})\in[4,5]$, $\phi(\overline{\mathrm{Pet}})\in[\sqrt5,5/2]$. Without the universal $\overline\chi_f$ upper anchor (S0) they are $\phi(C_5)\in[\sqrt5,3.013899]$, $\phi(C_9)\in[4,8]$, $\phi(\overline{C_9})\in[2,3.013899]$, $\phi(\mathrm{Pet})\in[4,6.027799]$, $\phi(\overline{\mathrm{Pet}})\in[\sqrt5,4]$.

- **Q2. Yes.** An explicit finitely-presented partial functional `P2-W02-POSET-CLOSURE-01` with rational gate values passes the final **gate v6** on all **14** keys (38/38 checks; v5 also passed 35/35). Values:
  $\phi(K_2)=1$ (not a gate key), $\phi(\overline{K_m})=m$ for $m=2,3,4$; $\phi(P_3)=2,\phi(C_4)=2,\phi(P_6)=3$; $\phi(C_5)=9/4$, $\phi(C_7)=33/10$, $\phi(\overline{C_7})=9/4$, $\phi(C_9)=4$, $\phi(\mathrm{Pet})=4$; $\phi(C_5^{\boxtimes2})=81/16$, $\phi(C_7^{\boxtimes2})=1089/100$, $\phi(C_7\boxtimes\overline{C_7})=297/40$.
  Strict margins: $\vartheta(C_7)-3.3=0.0176672074>10^{-9}$; $2.25-\vartheta(\overline{C_7})=0.1400837358>10^{-9}$; $2.25-\sqrt5=0.0139320225>10^{-9}$; products $\phi(C_7)\phi(\overline{C_7})=7.425>7$. This is a **finite partial functional**, not an extension to a spectral point: the LP feasibility checks the finite axiom consequence system on the truncated domain only.

- **Q3.** In the un-anchored finite system **none** of P2, P3, P4 or complement duality makes the strict target window infeasible (ablations in `output.json` all remain feasible; dropping P4 only lowers the $\overline{\mathrm{Pet}}$ lower bound from $\sqrt5$ to $2$). **Complement duality is the axiom that couples the crossing to the $\vartheta$ boundary**: it forces $x_{C_7}+x_{\overline{C_7}}\ge\log_2 7$, i.e. $\vartheta(\overline{C_7})=7/\vartheta(C_7)$. With the extra $\vartheta$ upper anchor it cuts the target through the minimal conflict
  $\{x_{C_7}\le\log_2(\vartheta(C_7)-10^{-4}),\ x_{\overline{C_7}}\le\log_2\vartheta(\overline{C_7}),\ x_{C_7}+x_{\overline{C_7}}\ge\log_2 7\}$
  (each of the three dropped separately makes the system feasible; dropping duality makes the $C_7$-below-$\vartheta$ target feasible). P2 is what converts validity at high strong powers into $\phi(C_5)\ge\sqrt5$ ($\alpha(C_5^2)=5$) and $\phi(C_7)\ge3686^{1/7}$ ($\alpha(C_7^7)\ge3686$), and together with P3+P4 it yields the exact sharp closure bounds $\phi(C_7)\le4$ and $\phi(C_5)\le2^{(7/5)(2-h(2/7))}$ even with no analytic upper anchor.

## 1. What was encoded (and why each row is a consequence of P1–P4)

For every graph $G$ in the closure we use one variable $x_G=F(G,u_G)=\log_2\phi(G)$. The finite linear system contains:

1. **P2 (strong product), uniform type.** For $P=u_{G\times H}$ the marginals are uniform and $I(G:H)_P=0$, so Vrana's P2 collapses to an equality: $x_{G\boxtimes H}=x_G+x_H$. (Encoded for every pair whose strong product has $\le13$ vertices; the gate products $C_5^2,C_7^2,C_7\boxtimes\overline{C_7}$ are then multiplicative by definition.)
2. **P3 (disjoint union), uniform type.** $u_{G\sqcup H}=p\,u_G\oplus(1-p)u_H$ with $p=|V(G)|/(|V(G)|+|V(H)|)$, so $x_{G\sqcup H}=p x_G+(1-p)x_H+h(p)$ (equality). This forces $x_{\overline{K_m}}=\log_2 m$.
3. **P4 (co-homomorphism).** $H\le G$ iff there is a homomorphism $\overline H\to\overline G$. At $P=u_H$, $F(H,u_H)\le F(G,\varphi_*u_H)\le\max_P F(G,P)=x_G$ whenever $G$ is vertex-transitive (uniform maximises a concave automorphism-invariant function). We compute all co-hom relations between the 311 closure graphs and the 19 vertex-transitive targets by exact backtracking (with $\alpha$-pruning and complement bipartiteness pruning).
4. **Complement duality.** $F(G,u_G)+F(\overline G,u_G)\ge H(u_G)=\log_2|V(G)|$ for every complementary pair both present in the closure (deduplicated; 9 pairs).
5. **Validity + perfect graphs.** $x_G\ge\log_2\alpha(G)$ for vertex-transitive $G$; $P_6,\overline{P_6}$ are pinned by concavity/upper bound to $\log_2 3,1$. For perfect vertex-transitive bases this is tight. The extra gate graphs $P_3,C_4$ are perfect with $\alpha=2$ and are assigned their forced values $\phi=2$ in the finite presentation.
6. **P1 concavity.** For every induced vertex-transitive subgraph $H=G[S]$ already in the closure, $x_G\ge (|S|/|V(G)|)x_H$ (from $u_G=\frac{|S|}{n}u_S+\frac1n\sum_{v\notin S}\delta_v$ and $F(G,\delta_v)=0$). 410 such rows. This gives e.g. $x_{\overline{\mathrm{Pet}}}\ge\frac12x_{C_5}$ (the triangular graph $\overline{\mathrm{Pet}}=L(K_5)$ contains an induced $C_5$).
7. **Universal upper anchor $\overline\chi_f$.** Every spectral point satisfies $f(G)\le\overline\chi_f(G)=\chi_f(\overline G)$ (the fractional clique cover is the maximum spectral point). We compute $\overline\chi_f$ exactly by LP (maximal-clique cover) for all 311 graphs and add $x_G\le\log_2\overline\chi_f(G)$ in S1; S0 omits this anchor.
8. **Power/record lower anchors.** $\alpha(C_5^2)=5$, $\alpha(C_7^2)=10$, $\alpha(C_7^3)=33$, $\alpha(C_7^4)=108$, record $\alpha(C_7^7)\ge3686$ give linear lower bounds $d\,x_{C_7}\ge\log_2 M_d$. The optional certified anchors $x_{C_7}\ge\log_2 3.258840066218353$ (pure-kernel Lean) and $\log_2 3.2588407547461085$ (audited $d=700$ checkpoint) are reported separately.

### Closure details

- Seeds: $K_1,K_2,P_6,\overline{P_6},C_5,C_7,\overline{C_7},C_9,\overline{C_9},\mathrm{Pet},\overline{\mathrm{Pet}}$ (the 7-element minimal poset plus $\overline{C_9},\overline{\mathrm{Pet}},K_1$ and the complements needed for duality).
- Closure under $\boxtimes$ and $\sqcup$ with vertex cutoff $13$: **311 isomorphism classes** (by size: 1:1, 2:2, 3:2, 4:4, 5:5, 6:9, 7:12, 8:18, 9:24, 10:36, 11:46, 12:67, 13:85), **19 vertex-transitive**. Cutoff robustness: recomputing with cutoff 10 (113 classes) gives identical intervals for $C_7,\overline{C_7},C_5,C_9,\mathrm{Pet},\overline{\mathrm{Pet}},\overline{C_9}$ in S0 and S1; all binding relations below involve graphs on $\le10$ vertices.
- Exact co-homomorphism relations on the 7-element minimal poset are listed in `output.json` (`minimal_poset_cohom_relations`); every monotonicity row for vertex-transitive targets is generated automatically from the 311-class closure.

## 2. Exact upper bounds with NO analytic upper anchor (written proof from active rows)

The LP optimum without $\overline\chi_f$/$\vartheta$ upper bounds is explained by explicit rows; these are written proofs conditional only on P1–P4 and the displayed exact small graphs:

- $x_{K_2}=0$: validity $x_{K_2}\ge0$; P2 gives $x_{K_4}=2x_{K_2}$ ($K_2\boxtimes K_2=K_4$); P4 with $K_4\le K_1$ gives $x_{K_4}\le x_{K_1}=0$.
- $x_{\overline{K_4}}=2$: $\overline{K_2}=K_1\sqcup K_1$ gives $x=1$, and $\overline{K_4}=\overline{K_2}\sqcup\overline{K_2}$ gives $x=2$ by P3.
- $K_2\boxtimes\overline{K_4}\cong4K_2$: P2 gives $x_{4K_2}=x_{K_2}+x_{\overline{K_4}}=2$, so $\phi(4K_2)=4$.
- $C_7\le4K_2$ (homomorphism $\overline{C_7}\to\overline{4K_2}=K_{2,2,2,2}$): P4 gives $x_{C_7}\le2$, i.e. $\phi(C_7)\le4$.
- $(K_2\sqcup C_5)\le4K_2$: P3 gives $x_{K_2\sqcup C_5}=\frac{2}{7}x_{K_2}+\frac{5}{7}x_{C_5}+h(2/7)\le2$, hence $x_{C_5}\le\frac75(2-h(2/7))$ and $\phi(C_5)\le2^{(7/5)(2-h(2/7))}=2^{16/5}\cdot5/7^{7/5}=3.013899277854376$.
- $C_9\le\overline{K_8}$ gives $\phi(C_9)\le8$; $\mathrm{Pet}\le C_5\sqcup C_5$ gives $\phi(\mathrm{Pet})\le2\phi(C_5)_{\max}=6.027798555708752$; $\overline{\mathrm{Pet}}\le K_4$ gives $\phi(\overline{\mathrm{Pet}})\le4$; $\overline{C_7}\le C_5$ and $\overline{C_9}\le C_5$ give their upper bounds from $\phi(C_5)_{\max}$.
- Lower bounds in S0: $\phi(C_7)\ge3686^{1/7}$ (record code), $\phi(C_5)\ge\sqrt5$ ($\alpha(C_5^2)=5$ + P2), $\phi(C_9)\ge4,\phi(\mathrm{Pet})\ge4,\phi(\overline{C_7})\ge2,\phi(\overline{C_9})\ge2$ (validity $\alpha$); $\phi(\overline{\mathrm{Pet}})\ge\sqrt5$ from P4 $C_5\le\overline{\mathrm{Pet}}$.

The analytic upper anchor $\overline\chi_f$ sharpens the upper endpoints to $7/2,7/3,5/2,9/2,9/4,5,5/2$; these values are exact (LP / vertex-transitive fractional-chromatic formula).

**Important $\vartheta$ caveat.** $\vartheta$ is a spectral point and an upper bound on $\Theta(G)$, but it is **not** a universal upper bound on every spectral point: $\overline\chi_f(C_7)=7/2>\vartheta(C_7)$ is a spectral point with a larger $C_7$ value. The "$\vartheta$ upper anchor" system Sθ-upper ($x_G\le\log_2\vartheta(G)$ for all vt $G$) is therefore an **extra restriction**, not a consequence of P1–P4. We report it explicitly because it is the natural boundary anchor; without it the axioms are feasible in the strict target window.

## 3. Question 3 details: which axiom cuts the target window

- **Ablation of the base S1 system** (drop all rows tagged P2, P3, P4, duality, or P1concavity): target window with $\pm10^{-4}$ margins remains feasible in every case. Single-key intervals are unchanged (the $\overline\chi_f$ and validity bounds do not depend on them), except that dropping **P4** lowers the $\overline{\mathrm{Pet}}$ lower bound from $\sqrt5$ to $2$ (it comes from $C_5\le\overline{\mathrm{Pet}}$).
- The binding geometry at the $\vartheta$ point is complement duality $x_{C_7}+x_{\overline{C_7}}\ge\log_2 7$ crossing $x_{C_7}=\log_2\vartheta(C_7)$, $x_{\overline{C_7}}=\log_2\vartheta(\overline{C_7})$. Without duality, the $C_7<\vartheta(C_7)$ target with the other axioms and $\vartheta$ upper anchors on all other graphs is feasible (`theta_upper_drop_duality` is only infeasible because the separate $\overline{C_7}$ target inequality directly contradicts the $\overline{C_7}$ anchor; the MUS rows show this separation).
- **Minimal infeasible subsets under the $\vartheta$ upper anchors:**
  - `M1`: $\{x_{C_7}\le\log_2(\vartheta(C_7)-10^{-4}),\ x_{\overline{C_7}}\le\log_2\vartheta(\overline{C_7}),\ x_{C_7}+x_{\overline{C_7}}\ge\log_2 7\}$ — infeasible; dropping any one of the three is feasible. Proof: duality + the $\overline{C_7}$ anchor give $x_{C_7}\ge\log_2 7-\log_2\vartheta(\overline{C_7})=\log_2\vartheta(C_7)$, contradicting $x_{C_7}<\log_2\vartheta(C_7)$.
  - `M2`: $\{x_{\overline{C_7}}\ge\log_2(\vartheta(\overline{C_7})+10^{-4}),\ x_{\overline{C_7}}\le\log_2\vartheta(\overline{C_7})\}$ — direct two-row contradiction (minimal).
- **P2/P3/P4 effects that do bind individual targets**: P2 + validity at $C_5^2$ gives $\phi(C_5)\ge\sqrt5$; P2+P4 at $C_7\le4K_2$ give the no-anchor bound $\phi(C_7)\le4$; P3 gives the exact value of $4K_2$ and of all disjoint unions; P4 gives $\overline{C_9}\le\overline{C_7}\le C_5\le C_7$ and $C_9\le\mathrm{Pet}$, which create cross-graph pinches.

## 4. Killed systems / minimal conflicts (falsifying witnesses)

All are saved in `output.json` under `killed_systems`.

1. **K1 — first candidate attempt $(C_5,C_9)=(\sqrt5,4)$ is infeasible.** Rows used: $x_{C_5}=\log_2\sqrt5$; $x_{C_9}=\log_2 4$; complement duality $x_{C_9}+x_{\overline{C_9}}\ge\log_2 9$; P4 chain $\overline{C_9}\le\overline{C_7}\le C_5$ (tags `P4 8<=6`, `P4 6<=4`, and the direct `P4 8<=4`). It forces $x_{\overline{C_9}}\ge\log_2(9/4)$ and $x_{\overline{C_9}}\le\log_2\sqrt5$, impossible because $9/4=2.25>\sqrt5=2.2360679\ldots$ (gap $0.013932$). Equivalently $\phi(C_9)\ge9/\sqrt5=4.024922\ldots>4$.
2. **K2 — first clean rational tuple $(C_7,\overline{C_7},C_9)=(33/10,70/33,4)$ is infeasible.** Rows used: $x_{\overline{C_7}}=\log_2(70/33)$; $x_{C_9}=\log_2 4$; duality $C_9/\overline{C_9}$; P4 $\overline{C_9}\le\overline{C_7}$ (`P4 8<=6`). Forces $x_{\overline{C_9}}\ge\log_2(9/4)$ and $\le\log_2(70/33)$, impossible since $9/4=2.25>70/33=2.121212\ldots$ (gap $0.128788$). Replaced by the valid candidate with $\overline{C_7}=9/4$, where $\overline{C_9}=9/4$ saturates both.
3. **M1 / M2** above are the minimal conflicts for the strict target once $\vartheta$ upper anchors are imposed.

No other candidate values in the report are used; the final candidate of §5 is LP-feasible with max equality residual $1.11\times10^{-15}$ and max inequality violation $4.4\times10^{-16}$ on the full 311-variable system.

## 5. Candidate `P2-W02-POSET-CLOSURE-01` (gate v6 PASSED, 38/38 checks)

Directory: `candidates/P2-W02-POSET-CLOSURE-01/`.

It is a **finitely-presented partial functional**: a rational feasible point $x$ of the 311-variable LP of §1 (stored as `partial_functional.json`, 311 values; base pins $x_{C_5}=x_{\overline{C_7}}=x_{\overline{C_9}}=\log_2(9/4)$,
$x_{C_7}=\log_2(33/10)$, $x_{C_9}=x_{\mathrm{Pet}}=\log_2 4$, $x_{\overline{\mathrm{Pet}}}=\log_2(5/2)$,
$x_{P_6}=\log_2 3$, $x_{\overline{P_6}}=0$), extended on the closure by P2 strong-product additivity and P3 disjoint-union entropy; the two extra perfect graphs $P_3,C_4$ get their forced value $\log_2 2$. The gate graphs and values emitted by `evaluate.py`:

| Key | `Kbar_2` | `Kbar_3` | `Kbar_4` | `P3` | `C4` | `P6` | `C9` | `Pet` | `C5` | `C7` | `Cbar7` | `C5_sq` | `C7_sq` | `C7_x_Cbar7` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| value | 2 | 3 | 4 | 2 | 2 | 3 | 4 | 4 | 9/4 | 33/10 | 9/4 | 81/16 | 1089/100 | 297/40 |

Gate command run from the campaign root with the final shared verifier (`GATE_VERSION 2026-12-20-v6`):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py --manifest runs/round1/pod2_vrana/agents/p2-w02/candidates/P2-W02-POSET-CLOSURE-01/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w02/candidates/P2-W02-POSET-CLOSURE-01/gate_result.json
```

Result: **`passed: true`, `gate_version: "2026-12-20-v6"`, 38/38 checks, exit 0**. (The earlier v5 run passed 35/35; earlier v4/old-9-key outputs are superseded; only the fresh v6 `gate_result.json` is recorded.)

**Honest status / falsifier.** The constructed object is a finite partial assignment consistent with the encoded P1–P4 consequences on the truncated closure, not a full spectral point: extension from 311 uniform types to all graphs and all distributions is open, and if a full extension existed it would prove $\Theta(C_7)<\vartheta(C_7)$ (the open problem). A direct falsifier of the candidate is any gate-v6 check failing on the emitted 14 values, or an explicit inconsistent finite row not satisfied by the LP table; a falsifier of any claimed interval endpoint is an explicit feasible point outside it in the same 311-variable system. Status: **numerical** (LP + exact rational/closed-form verification of the active bounds).

## 6. Closest closed buckets / duplicate audit / prior art

- **Closest buckets:** 3 (Hilbert/PSD/$\vartheta$ family), 16 (fractional/non-commutative Haemers), 2 (GL/rank/Haemers/CVZ). The candidate's value pair crosses the $\vartheta$ boundary but it is **not** constructed from a PSD kernel, an $\ell_p$ norm, a rank/subrank bound, a tensor functor, an entropy channel, or a fixed-level SDP; those mechanisms are closed (Buckets 1–28). Instead it is a finite **linear-feasibility partial functional** in Vrana log-values, so it does not break a closed-bucket assumption by realizing a spectral point; it explicitly remains a partial assignment (see §5). This distinction is recorded so the lead/Pod 6 do not mistake a finite gate pass for a new spectral point.
- **Prior art searched** (repo `rg` over `research/` and the curvature-asymmetry campaign):
  - Vrana P1–P4 and the minimal-poset question: only the curvature-asymmetry campaign (2026-12-20) notes and README, which re-derived the scalar/jump window and found no new spectral point; no earlier finite-poset closure LP was located. The map's `exp90` derivation file is absent (`not found` in the curvature audit).
  - "minimal poset / poset closure / theta anchor / exact jump identity / prior killed candidates" searches found the killed mechanisms `f_a`, repair `f_a`, $\phi_{\mathrm{OH}}$, $\phi_{\mathrm{rect}}$, $F_t$, $C_{\mathrm{loc}}$; none is duplicated here. This work extends the curvature campaign's scalar conclusions to an exact finite LP closure.
  - `curvature-asymmetry/README.md` §2.2 jump identity agrees with our structure: $j+\bar j=\log_2(7/6)+\log_2(xy/7)$; our target window is exactly the feasible crossing with $xy\ge7$, and Sθ-upper shows the $\vartheta$ anchor forces equality at the $\vartheta$ point.
- **Duplicate risk:** none of the closed engines; the only overlap is with the curvature campaign's scalar window (re-derived here programmatically, with an exact LP interval and a partial-functional witness rather than a new full spectral point).

## 7. Files and reproduction

- `script.py` — self-contained deterministic builder of the closure, invariants, co-hom relations, LP systems, ablations, kills, candidate feasibility; writes `output.json`. Runtime on this machine: ~9–11 s (well under 60 s); environment `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.
- `output.json` — exact machine-readable results: closure stats, graph table, minimal-poset co-hom relations, all LP intervals / target endpoints / projection vertices, ablations, killed systems with witnesses, candidate feasibility and full finite assignment table, exact formulas.
- `README.md` — this file.
- `submission.json` — template fields plus candidate metadata.
- `candidates/P2-W02-POSET-CLOSURE-01/`: `manifest.json`, self-contained `evaluate.py` (emits all 14 gate keys), `output.json`, `gate_result.json` (v6, passed 38/38), `partial_functional.json` (the 311-value rational LP assignment certificate).

No `__pycache__`; all files live inside `agents/p2-w02/`.
