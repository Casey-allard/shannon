# p2-w13 — Tropical / max-plus spectral and clique-cover candidates (Pod 2, subteam `tropical`)

**Status: negative exploration + gate audit. No candidate is a valid upper bound on $\alpha$ (hence no candidate is a valid spectral point), and no bound on $\Theta(C_7)$ moved.** Under the final shared gate **v5 (`GATE_VERSION 2026-12-20-v5`), all seven candidates fail the formal gate.** Under the earlier nine-key gate, three (`TROP-CCPOWER`, `MAXPLUS-DEG`, `MAXPLUS-DEGC`) had passed; v5's known-lower-bound anchors (`P3,C4,P6,C9,Pet`, `C7 >= 3.258840066218353`, `C7^2 >= 10`) close those false positives. Each is also killed independently by an explicit validity counterexample $\phi<\alpha$.

All files are inside `agents/p2-w13/`; no protected path was touched, no other pod was read, and no `__pycache__` was created.

## 1. Run and artifacts

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  runs/round1/pod2_vrana/agents/p2-w13/script.py > runs/round1/pod2_vrana/agents/p2-w13/output.json
# each candidate:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py --manifest runs/round1/pod2_vrana/agents/p2-w13/candidates/<ID>/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w13/candidates/<ID>/gate_result.json
```

`script.py` (≈6 s) recomputes every value, every gate inequality, exact-$\alpha$ validity checks on the nine graphs, exhaustive small-graph counterexample searches, and the explicit witnesses; `output.json` is its exact stdout. `build_candidates.py` regenerates the seven candidate folders (`manifest.json`, self-contained `evaluate.py`, captured `output.json`, `gate_result.json`). Each evaluator runs in ≈0.2–2.8 s under the shared verifier.

## 2. Candidate ledger (nine gate graphs)

Exact $\alpha$ used for validity: $\alpha(C_5)=2$, $\alpha(C_7)=3$, $\alpha(\overline{C_7})=2$, $\alpha(C_5^{\boxtimes2})=5$, $\alpha(C_7^{\boxtimes2})=10$, $\alpha(C_7\boxtimes\overline{C_7})=7$; $\alpha(\overline K_m)=m$.

| Candidate ID | Mechanism | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^2$ | $C_7^2$ | $C_7\boxtimes\overline{C_7}$ | Gate v5 result | Falsifier / notes |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `P2-W13-TROP-DDTHETA` | piecewise-linear tropical-PSD deformation of $\vartheta$ | 3 | 5 | 3 | 17 | 41 | 35 | **FAIL**: submultiplicativity on all 3 products + Gate 3 ($C_7$) | $C_5^2:17>9$; $C_7=5>\vartheta$; anchors $P3,C4,P6,C9,Pet=2,2,5,7,7$ pass |
| `P2-W13-TROP-FCCLASS` | max-plus/zerosumfree fractional clique cover = integer clique cover $\bar\chi$ | 3 | 4 | 3 | 8 | 14 | 11 | **FAIL**: Gate 3 ($C_7$) only | $C_7=4>\vartheta(C_7)=3.317667$; anchors `2,2,3,5,5` pass; collapsed duplicate of Thm P4-W3.4 |
| `P2-W13-TROP-CCPOWER` | power-valuation tilted fractional clique cover, $a=0.082$ | 2.361868 | 3.306615 | 2.132322 | 5.578419 | 10.933700 | 7.050768 | **FAIL v5**: gate0 anchors $P3,C4,P6$ | $P3=C4=1.889494<2$; $P6=2.834241<3$; $C9=4.251362$, $Pet=4.723735$ pass; all original nine-key checks passed |
| `P2-W13-MAXPLUS-DEG` | max-plus spectral radius of degree-weighted closed-neighbourhood matrix, $\phi=\max(\Delta+1,c)$ | 3 | 3 | 5 | 9 | 9 | 15 | **FAIL v5**: gate0 anchors $C_7,C_7^2,C_9$ | $C_7=3<3.2588400662$; $C_7^2=9<10$; $C_9=3<4$; $P3,C4,P6,Pet=3,3,3,4$ pass; validity fails on $P_3\sqcup2K_1$: $3<4$ |
| `P2-W13-MAXPLUS-DEGC` | power-normalized max-plus spectral radius, $c=\log_9 10=1.0479516$ | 3.162278 | 3.162278 | 5.401156 | 10 | 10 | 17.079957 | **FAIL v5**: gate0 anchors $C_7,C_9$ | $C_7=3.162278<3.2588400662$; $C_9=3.162278<4$; $P3,C4,P6,Pet=3.162278,3.162278,3.162278,4.274937$ pass; validity fails on $P_3\sqcup2K_1$: $\sqrt{10}=3.162278<4$ |
| `P2-W13-TROPPERM` | tropical permanent (max-plus assignment) + component normalization | 5 | 7 | 7 | 25 | 49 | 49 | **FAIL**: Gate 3 ($C_7$) only | $C_7=7>\vartheta$; anchors $P3,C4,P6,C9,Pet=2,4,6,9,10$ pass; validity fails on star $K_{1,3}$: $2<3$ |
| `P2-W13-TROPDET` | tropical determinant defect (min fixed points of a cycle cover) | 0 | 0 | 0 | 0 | 0 | 0 | **FAIL v5**: gate0 anchors, Gate 2, Gate 3 ($\overline C_7$), duality | anchors $P3,C4,P6,C9,Pet=1,0,0,0,0$; validity fails on $C_5$: $0<2$ |

The new v5 anchor values for the original passers are: `TROP-CCPOWER` `(P3,C4,P6,C9,Pet)=(1.889494082,1.889494082,2.834241123,4.251361684,4.723735205)`; `MAXPLUS-DEG` `(3,3,3,3,4)`; `MAXPLUS-DEGC` `(3.162277660,3.162277660,3.162277660,3.162277660,4.274937341)`. Every gate_result.json is now v5.

For the record (original nine-key gate): `TROP-CCPOWER` passed with $C_7$ margin $0.011052564$, $\overline C_7$ margin $0.022406004$ and duality product $7.050768038$; `MAXPLUS-DEG` passed with products $(9,9,15)$; `MAXPLUS-DEGC` passed with products $(10,10,17.0799565)$ and $C_7$ margin $0.155389547$. All three were nevertheless invalid upper bounds (`P3`; `C7^2`; `P3 disjoint 2K1`) and are now correctly rejected by v5.


**Proved (short written arguments).**

1. **Tropical-PSD theta LP.** Maximizing $\sum_{ij}X_{ij}$ under $X_{ii}=x_i\ge0$, $\sum x_i=1$, $X_{ij}=0$ on edges, and the tropical/max-plus PSD inequality $2|X_{ij}|\le x_i+x_j$ gives $X_{ij}=(x_i+x_j)/2$ on non-edges and objective $\sum_i x_i(1+\mathrm{nondeg}_i)$, hence $\phi_{\mathrm{DD}}(G)=n-\min_i\deg_i$. On $C_5^2,C_7^2,C_7\boxtimes\overline C_7$ this gives $17,41,35$ versus squared values $9,25,15$, so submultiplicativity fails. (This is a genuine piecewise-linear relaxation of $\vartheta$'s PSD cone; the failure is exactly that the tropical diagonal-dominance cone is not Kronecker-closed.)
2. **Tropical fractional clique cover.** Replacing the covering linear constraints by max-plus constraints makes the fractional clique-cover LP collapse to the ordinary integer clique-cover number $\bar\chi(G)$. Values are exact MILP values (2.304 s max including verifier): $(3,4,3,8,14,11)$. It is pointwise valid and submultiplicative, but $C_7=4>\vartheta(C_7)$.
3. **Power-valuation tilted fractional clique cover.** $W_a(G)=\min\{\sum_C w_C|C|^{-a}:\sum_{C\ni v}w_C\ge1\}$, $\phi_a=\max(1,W_a)$. Because $|C\times D|^{-a}=|C|^{-a}|D|^{-a}$, product clique covers prove $\boxtimes$-submultiplicativity for every graph. On the nine vertex-transitive gate graphs the LP dual is tight at $y_v=\omega^{-(1+a)}$, giving $(n/\omega)\omega^{-(1+a)}$; this yields the values above. **Validity fails:** on $P_3$ (cliques two edges of size 2), $\phi_a(P_3)=2\cdot2^{-a}=1.889494082<2=\alpha(P_3)$ (exact exhaustive search finds no counterexample on $n\le2$ and $P_3$ at $n=3$).
4. **Max-plus spectral radius.** With $u_G(i)=\log(\deg_G(i)+1)$ and $(W_G)_{ij}=u_G(i)+u_G(j)$ on the closed neighbourhood $\{i=j\text{ or }ij\in E\}$, every cycle has mean $\frac{2}{k}\sum u_{v_t}\le2\log(\Delta+1)$, attained at a self-loop at a max-degree vertex; Karp computation gives $\rho_{\max}=2\log(\Delta+1)$ on all six connected gate graphs. Since $u_{G\boxtimes H}((i,j))=u_G(i)+u_H(j)$, $W_{G\boxtimes H}=W_G\otimes_{\max}W_H$ and the maximum cycle mean is additive; $\exp(\rho_{\max}/2)=\Delta+1$ and the component count $c(G)$ are both multiplicative, so $\phi=\max(\Delta+1,c)$ and its power version are strong-product submultiplicative. **Validity fails** as listed in the table; for `MAXPLUS-DEGC`, $P_3\sqcup2K_1$ (5 vertices) is the smallest witness found by exhaustive search over all graphs $n\le5$ (none for $n\le4$).
5. **Max-plus cyclicity does not rescue the spectral route.** The critical graph of $W_G$ consists of the max-degree vertices with self-loops (and 2-cycles from undirected edges); on every connected gate graph the cyclicity is 1 (self-loop or odd cycle together with 2-cycles). More generally, unweighted adjacency max-plus eigenvalues have no spectral gap: $\rho_{\max}(A)=\rho_{\min}(A)=1$ on any cycle/triangle-containing graph, and adding loops makes $\rho_{\min}=0$, so the tropical Hoffman-type quotient degenerates to $0$ or $n$. This gives no $C_7$ vs $\overline{C_7}$ curvature asymmetry.
6. **Tropical permanent/determinant.** For $M_G$ with diagonal $0$, edge $1$, non-edge $-\infty$, $\operatorname{per}_{\mathrm{trop}}(M_G)$ is the maximum number of vertices covered by disjoint cycles of length $\ge2$ (a cycle cover with fixed points allowed). On all six connected gate graphs this is $n$ (Hamiltonian cycles; verified by assignment), giving $n$ versus $C_5=5,C_7=7,\overline C_7=7$. For $N_G$ with diagonal $1$, edge $0$, non-edge $-\infty$, $\det_{\mathrm{trop}}(N_G)=n-\mu(G)=0$ on those graphs. The permanent functional is killed by $\bar\chi$/$K_{1,3}$ validity; the determinant functional by $C_5$.

**Numerical / solver-backed.** MILP and LP values, linear-assignment values, and Karp cycle means are computed with HiGHS/NumPy and cross-checked by the closed forms above; the only transcendental numbers are the defined constants (thresholds $\vartheta(C_7),\sqrt5$) and the powers $|C|^{-a}$ / $3^c$. No claim here depends on an unverified solver residual.

**Killed / duplicate.** All seven candidates are killed as valid upper bounds. `P2-W13-TROP-FCCLASS` is additionally a collapsed duplicate of the already-proved zerosumfree semiring/cover collapse (Thm P4-W3.4): the max-plus cover is exactly the ordinary clique-cover number, not a new spectral point.

## 4. Gate v5 closure of the previous loophole (for Pod 6 / lead)

Under the earlier nine-key gate, the verifier checked only $\phi(\overline K_m)\ge m$, the three product inequalities, Gate 2, Gate 3 and duality; it did not check $\phi\ge\alpha$ on the small poset graphs. Three candidates exploited that: `MAXPLUS-DEG` passed even though $\phi(C_7^2)=9<10=\alpha$; `MAXPLUS-DEGC` was valid on all nine original graphs but failed $P_3\sqcup2K_1$ (5 vertices); `TROP-CCPOWER` passed with strict safe margins and was valid on all nine original graphs, yet $\phi(P_3)=1.889494<2=\alpha(P_3)$.

**Gate v5 (`2026-12-20-v5`) now closes this loophole** with gate0 checks: $C_5^2\ge5$, $C_7\ge3.258840066218353$ (Lean lower bound), $C_7^2\ge10$, $C_7\boxtimes\overline C_7\ge7$, $P_3\ge2$, $C_4\ge2$, $P_6\ge3$, $C_9\ge4$, $Pet\ge4$, plus strict Gate-3 margin $10^{-9}$. After adding the five new anchor outputs and rerunning, **all seven candidates fail the shared gate**:
- `TROP-CCPOWER`: fails `gate0.known_lower_bound.P3`, `.C4`, `.P6`.
- `MAXPLUS-DEG`: fails `gate0.known_lower_bound.C7`, `.C7_sq`, `.C9` (and remains invalid on $P_3\sqcup2K_1$).
- `MAXPLUS-DEGC`: fails `gate0.known_lower_bound.C7`, `.C9` (and remains invalid on $P_3\sqcup2K_1$ and $C_7^3$).
- `TROP-DDTHETA`, `TROP-FCCLASS`, `TROPPERM`, `TROPDET`: fail the same checks as before, with all v5 anchor values now recorded in their `output.json`.
No rounding false positive remains; the closest $C_7$ margin among the former passers is `CCPOWER` at $0.01105$, and it is killed by the exact $P_3$ validity witness rather than by margin.

## 5. Distinctness from Bucket 28 and prior tropical work

- **Bucket 28 signed tropical hyperfield rank** is a rank $\operatorname{rk}_{\mathbb{TS}}$ of matrices over the signed tropical hyperfield; on $I_4$ it is $\le3$ via an explicit rank-3 factorization and fails Gate 1. None of the candidates here is a hyperfield rank, a Kapranov/Barvinok rank, or a minimum number of tropical terms; they are ordinary real-valued LP/spectral/assignment functionals. `P2-W13-TROP-FCCLASS` is the only cover/rank-like one: it is not signed and not a hyperfield object, and it collapses to the ordinary clique-cover number $\bar\chi(G)$ (the zerosumfree semiring collapse Thm P4-W3.4), with explicit witness $C_7=4$ (and it fails Gate 3), so it is killed rather than offered as distinct.
- **Prior tropical work in the repository:** M2-6(b)/Stage 26/38/40 (Barvinok, Kapranov and tropical determinant/“nerminant” ranks: barvinok $=\bar\chi_f=3.5$, Kapranov $\ge3.5$, determinant rank $\ge3$ on $C_5$, $\ge4$ on $C_7$); Thm P4-W3.4 zerosumfree semigroup ranks collapse to $\bar\chi_f$; Stage 41 M2-6 lists Lee–Yang/tropical/clique-homology as already closed; cycle1 Banach tropical/Hadamard limit was killed. Our functionals do not reuse those rank objects: the tropical-PSD theta LP uses a PSD-cone replacement, the power tilt uses a multiplicative size valuation with an LP, the max-plus degree functionals use cycle means of log-degree-weighted matrices, and the tropical permanent/determinant use assignment values (not ranks). All are killed on their own witnesses above.

## 6. Files

- `script.py`, `output.json` — full exploration and exact captured output.
- `build_candidates.py` — reproduces candidate directories.
- `candidates/P2-W13-TROP-DDTHETA/`, `.../P2-W13-TROP-FCCLASS/`, `.../P2-W13-TROP-CCPOWER/`, `.../P2-W13-MAXPLUS-DEG/`, `.../P2-W13-MAXPLUS-DEGC/`, `.../P2-W13-TROPPERM/`, `.../P2-W13-TROPDET/` — each has `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`.
- `submission.json` — machine-readable summary; `is_candidate=false`, no valid survivor.
