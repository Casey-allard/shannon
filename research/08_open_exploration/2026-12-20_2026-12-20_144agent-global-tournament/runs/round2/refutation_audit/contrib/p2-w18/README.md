# p2-w18 — Round-2 refutation audit: explicit co-homomorphisms and W04/MS-QUAD reproduction

| Field | Value |
| :--- | :--- |
| Agent / pod | `p2-w18` / `pod2_vrana` |
| Round / task | Round 2 redirect, `refutation_audit` |
| Status | **computer-assisted (exact arithmetic)** for hom maps and MS-QUAD rational values; **numerical LP** (matching gate-v7) for W04 values; both provisional tables **refuted** |
| Scripts run with | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` |

## 1. Explicit co-homomorphism maps (all verified edge-by-edge)

A co-homomorphism $A\le B$ is a homomorphism $\overline A\to\overline B$; Vrana P4 then forces $\phi(A)\le\phi(B)$. The script checks every source edge maps to a target edge (`is_hom=True`).

| co-hom | ordinary hom checked | explicit map | induced inequality |
| :--- | :--- | :--- | :--- |
| $P_3\le\overline{K_2}$ | $\overline{P_3}\to K_2$ | $[0,0,1]$ (0→0, 1→0, 2→1) | $\phi(P_3)\le\phi(\overline{K_2})$ |
| $C_4\le\overline{K_2}$ | $\overline{C_4}=2K_2\to K_2$ | $[0,0,1,1]$ (0,1→0; 2,3→1) | $\phi(C_4)\le\phi(\overline{K_2})$ |
| $P_6\le\overline{K_3}$ | $\overline{P_6}\to K_3$ | $[0,0,1,1,2,2]$ (colour classes {0,1},{2,3},{4,5}) | $\phi(P_6)\le\phi(\overline{K_3})$ |
| $P_6\le C_7$ | $\overline{P_6}\to\overline{C_7}$ | $[0,0,4,4,2,2]$ | $\phi(P_6)\le\phi(C_7)$ |
| $\overline{C_7}\le C_5$ | $C_7\to C_5$ | $[0,1,0,1,2,3,4]$ | $\phi(\overline{C_7})\le\phi(C_5)$ |
| $C_5\le C_7$ | $C_5\to\overline{C_7}$ | $[0,2,0,2,4]$ | $\phi(C_5)\le\phi(C_7)$ |
| $\overline{C_7}\le C_7$ | $C_7\to\overline{C_7}$ | $[0,2,0,2,0,2,4]$ (composition) | $\phi(\overline{C_7})\le\phi(C_7)$ |

Source/target edge lists and mapped edge lists are in `output.json`. The maps $P_6\le\overline{K_3}$ (pair each path edge) and $C_4\le\overline{K_2}$ (proper 2-colouring of $2K_2$) are the exact co-homomorphisms added in gate v7. In particular
$$\phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7)$$
is now an exact co-hom chain.

## 2. Reproduction of W04 (`P2-W04-CLOSEDWALK-FCC`) violations

Independent LP implementation of the definition ($c_j(v)=((I+A)^j)_{vv}$, $w_v=c_4^3c_5^{-2.23}$, $C(G)=D_w\mathrm{QSTAB}(G)^\circ\cap\mathrm{STAB}(G)^\circ$, $\phi=1/\max_{b\in C}\min_v b_v$); no import of p2-w04's evaluator. Closed-walk counts are exact integers. Vertex-transitive values were cross-checked against the closed form $\phi=\overline{\chi}_f(G)/w$.

| graph | W04 φ (LP) | exact ingredients |
| :--- | ---: | :--- |
| $P_3$ | **2.436977360452** | $c_4=[9,17,9]$, $c_5=[21,41,21]$ |
| $C_4$ | **2.068510089292** | $c_4=21$, $c_5=61$ (regular) |
| $P_6$ | **3.373720863911** | $c_4=[9,18,19,19,18,9]$, $c_5=[21,46,51,51,46,21]$ |
| $C_7$ | **3.278602262107** | $(7/2)\cdot 51^{2.23}/19^3$ |
| $\overline{C_7}$ | **2.406254882201** | $(7/3)\cdot 451^{2.23}/93^3$ |
| $C_5$ | **2.551610584596** | $(5/2)\cdot 53^{2.23}/19^3$ |
| $\overline{K_2}$ | **2.000000000000** | exact |
| $\overline{K_3}$ | **3.000000000000** | exact |

Failures of the four v7 co-hom checks (all strict):

| check | W04 LHS | RHS | violation margin |
| :--- | ---: | ---: | ---: |
| $P_3\le\overline{K_2}$ | 2.436977360452 | 2 | **+0.436977360452** |
| $C_4\le\overline{K_2}$ | 2.068510089292 | 2 | **+0.068510089292** |
| $P_6\le\overline{K_3}$ | 3.373720863911 | 3 | **+0.373720863911** |
| $P_6\le C_7$ | 3.373720863911 | 3.278602262107 | **+0.095118601804** |
| $\overline{C_7}\le C_5\le C_7$ | 2.406254882201 ≤ 2.551610584596 ≤ 3.278602262107 | — | passes |

Supplement (already in `runs/round2/pod2_vrana/contrib/p2-w18/`): $\phi_1(\overline{P_6})=2.2740261922>2=\phi_1(\overline{K_2})$, a fifth P4 violation from $\mathrm{Hom}(P_6,K_2)$.

## 3. Reproduction of MS-QUAD (`P2-W22-MS-QUAD-47`) violations — exact rational

Independent exact implementation of $q(G)=\min_{x\in\Delta}x^T(I+\tfrac47A_G)x$: enumerate every nonempty support $S$, solve $M_Sy=\mathbf1$ in exact `Fraction` arithmetic, keep $y>0$, and take $q=\min 1/(\mathbf1^Ty)$. Every support is nonsingular for these graphs, so every global minimizer is captured on its support; this reproduces Round-1 gate values exactly.

| graph | $q$ exact | $\phi=1/q$ exact | decimal |
| :--- | ---: | ---: | ---: |
| $\overline{K_2}$ | $1/2$ | $2$ | 2.000000000000 |
| $\overline{K_3}$ | $1/3$ | $3$ | 3.000000000000 |
| $P_3$ | $1/2$ | $2$ | 2.000000000000 |
| $C_4$ | $1/2$ | $2$ | 2.000000000000 |
| $P_6$ | $61/201$ | $201/61$ | 3.295081967213 |
| $C_7$ | $61/201$ | $201/61$ | 3.295081967213 |
| $\overline{C_7}$ | $61/140$ | $140/61$ | 2.295081967213 |
| $C_5$ | $3/7$ | $7/3$ | 2.333333333333 |
| $K_2$ | $11/14$ | $14/11$ | 1.272727272727 |
| $K_1$ | $1$ | $1$ | 1.000000000000 |

Exact checks against the co-hom inequalities:

| check | MS-QUAD LHS | RHS | result |
| :--- | ---: | ---: | :--- |
| $P_3\le\overline{K_2}$ | $2$ | $2$ | pass (equality) |
| $C_4\le\overline{K_2}$ | $2$ | $2$ | pass (equality) |
| $P_6\le\overline{K_3}$ | $201/61=3.295081967213$ | $3$ | **FAIL, margin $18/61=0.295081967213$** |
| $P_6\le C_7$ | $201/61$ | $201/61$ | pass (equality) |
| $\overline{C_7}\le C_5\le C_7$ | $140/61\le7/3\le201/61$ | — | pass |

Thus MS-QUAD fails exactly one of the four added co-hom checks (`P6_le_Kbar3`), matching the root checkpoint. Supplement: MS-QUAD also violates $K_2\le K_1$ ($14/11>1$) and $\overline{P_6}\le\overline{K_2}$ via $x=(\tfrac3{20},\tfrac7{20},\tfrac7{20},\tfrac3{20},0,0)$ with $x^TMx=61/140<1/2$, so $\phi(\overline{P_6})\ge140/61>2$.

## 4. Files / reproduction

- `script.py` — self-contained; writes `output.json` in ~0.1 s.
- `output.json` — verified maps/edge lists, W04 LP values, exact MS-QUAD rational values, failed-inequality lists, supplement records.
- `submission.json` — refutation-audit submission.

No Round-1 artifacts were modified; no shared evaluator was imported. Candidate copies/verifier reruns are handled by the agents assigned `p2-w03`/`p2-w17`.
