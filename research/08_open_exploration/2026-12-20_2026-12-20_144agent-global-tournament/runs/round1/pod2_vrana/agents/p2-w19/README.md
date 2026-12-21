# p2-w19 — Orbit-reduced SDP/LP feasibility for an asymmetric Vrana value point

**Agent:** `p2-w19` · **Pod:** `pod2_vrana` · **Subteam:** `orbit_sdp` · **Task refs:** tree `c5f2cc0dd3e255de`, pod task `task-2`
**Status:** numerical (exact orbit/group computations; CLARABEL + HiGHS solves). **No new upper bound below $\vartheta(C_7)$ was constructed.** The corridor is unchanged.

## 0. Bottom line

- **Exact automorphism orbits / suborbits** were computed for all six core gate graphs (orders 10, 14, 14, 200, 392, 196; verified by exhaustive bitset automorphism enumeration).
- **Orbit-reduced Lovász theta SDPs** (primal and theta-body handle form) were solved both as exact Fourier-symbol LPs (HiGHS, orbit reduction over Aut) and as full SDPs (CLARABEL). **Everything collapses to Lovász theta**; largest CLARABEL-vs-LP discrepancy is `4.2e-8` on the 49-vertex graphs (residual min-eigenvalues $\gtrsim -8\times10^{-10}$ for the full primal, $+1.4\times10^{-9}$ for the body block; see §2).
- **Diagonal pinning of $C_7\boxtimes\overline{C_7}$ is exact and unique in orbit space.** $\alpha(C_7\boxtimes\overline{C_7})=7$, with exactly **14** maximum independent sets forming a **single** Aut-orbit: 7 slope-`+1` diagonals $\Delta_k=\{(i,i+k)\}$ and 7 slope-`-1` anti-diagonals. Every one of them has second-coordinate count vector $m=(1,\dots,1)$, hence pinch $\sup_{c\in TH(C_7)} m\cdot c=\vartheta(C_7)=3.3176672073940954$. All other **373** independent-set orbits have QSTAB-support $\le 3.000000<\vartheta(C_7)$. The map's phrase “all 7 off-diagonal orbits … (3.000000)” is **not** the full-Aut orbit count: there are 373 lower orbits, 271 of which have QSTAB-support exactly 3.0, and **none** creates pinning; only the unique maximum-independent-set orbit does.
- **Asymmetric window feasibility.** The finite uniform-radius / $\log\lambda$ system on the gate graphs is strictly feasible in the window $(1/\vartheta(C_7),\,1/\Theta_{\rm lo}]=[0.3014166,\,0.3068576]$ — so **no finite gate-graph inequality kills the window**. The obstructions are structural:
  1. *Symmetric relaxation kill:* enlarging the theta Gram body on the zero orbitals raises both $r(C_7)$ and $r(\overline{C_7})$ and instantly violates $r(C_7)r(\overline{C_7})\le 1/7$ (diagonal $\Delta$ validity) and/or Gate 2 on $C_5$ (at symmetric bound $\varepsilon=0.001$, $\varphi(C_5)=2.233307<\sqrt5$).
  2. *Bulge-only kill:* at the window upper end $r(C_7)=1/\Theta_{\rm lo}=0.3068576$, the diagonal constraint forces $r(\overline{C_7})\le \Theta_{\rm lo}/7=0.4655486$, i.e. a **shrink of $0.0084039$ (1.773%)** from $1/\vartheta(\overline{C_7})=0.4739525$; holding $\overline{C_7}$ at its theta radius gives product $0.1454359>1/7$ (excess $0.0025788$).
  3. *Orbit relaxation amount needed:* for $C_7$ the theta body $\lambda_0(M)=2.1099163$ must rise to $2.1480035$ ($+0.0380873$); minimal relaxation of the zero orbital $\pm2$ alone is $\varepsilon_{u_2}=0.0112550$, of $\pm3$ alone $\varepsilon_{u_3}=0.0252897$, of both equally $\varepsilon=0.0077887$. For $\overline{C_7}$, $\lambda_0(M)=\vartheta(C_7)=3.3176672$ must drop to $\Theta_{\rm lo}=3.2588401$ ($-0.0588271$; equivalently $t_2+t_3$ from $1.1588336$ to $\le1.1294200$).
  4. *Scaled-theta corner reduction:* writing $C(G)=\lambda(G)\,TH(\overline G)$ with $\lambda$ supermultiplicative and $\lambda(G)\le\vartheta(G)/\alpha(G)$ gives a finite LP that is feasible at $\lambda(C_7)=1.01$, $\lambda(\overline{C_7})=0.99$, $\lambda(C_5)=1$ ($\varphi(C_7)=3.28482$, $\varphi(\overline{C_7})=2.13123$, product $>7$). Thus finding a natural supermultiplicative asymmetry factor $\lambda$ with $\lambda(C_7)>1>\lambda(\overline{C_7})$ is **exactly** the missing-lemma target in orbit language.

## 1. Files

| File | Content |
|---|---|
| `script.py` | Main reproducible computation: exact Aut groups, orbits/suborbits, independent-set orbits/pinch, orbit-reduced theta SDPs (Fourier LP + CLARABEL full SDP residuals), orbit-level feasibility/sensitivity LPs. Writes `output.json`. |
| `output.json` | Full machine-readable output (all numbers, residuals, orbit difference sets). |
| `make_candidates.py` | Regenerates both candidate directories. |
| `candidates/P2-W19-ORBIT-THETA/{manifest.json,evaluate.py,output.json,gate_result.json}` | Orbit-symmetrised theta candidate; **kill record** (fails strict Gate 3 at exact boundary). |
| `candidates/P2-W19-WINDOW-POINT/{manifest.json,evaluate.py,output.json,gate_result.json}` | 14-value feasibility witness at $\varphi(C_7)=3.30$; passes finite value gate v6 but is **not** a constructed cone family. |
| `explore_orbits.py`, `explore_indep.py` | Exploration scripts (superseded by `script.py`; kept for provenance). |

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (~30 s).

## 2. Exact orbit data (`partI_orbits`)

| $G$ | $n$ | $|{\rm Aut}|$ | vertex orbits | suborbit sizes | orbitals (diag/off; adj/nonadj) | adj orbital sizes |
|---|---:|---:|---|---|---|---|---|
| $C_5$ | 5 | 10 | [5] | [1,2,2] | 3 (1/2; 1/1) | [10] |
| $C_7$ | 7 | 14 | [7] | [1,2,2,2] | 4 (1/3; 1/2) | [14] |
| $\overline{C_7}$ | 7 | 14 | [7] | [1,2,2,2] | 4 (1/3; 2/1) | [14,14] |
| $C_5^2$ | 25 | 200 | [25] | [1,4,4,4,8,4] | 6 (1/5; 2/3) | [100,100] |
| $C_7^2$ | 49 | 392 | [49] | [1,4,4,4,4,8,8,4,8,4] | 10 (1/9; 2/7) | [196,196] |
| $C_7\boxtimes\overline{C_7}$ | 49 | 196 | [49] | [1,2,2,2,2,4,4,4,2,4,4,4,2,4,4,4] | 16 (1/15; 5/10) | [98,98,98,196,196] |

- Aut groups are $D_{10}$, $D_{14}$ ($\times2$), $D_{10}\wr S_2$, $D_{14}\wr S_2$, $D_{14}\times D_{14}$ respectively; all verified exhaustively.
- Difference sets of every orbital (e.g. $C_7\boxtimes\overline{C_7}$: adjacency orbitals $(\pm1,0),(\pm1,\pm2),(\pm1,\pm3),(0,\pm2),(0,\pm3)$ with sizes $98,196,196,98,98$; 10 non-adjacency orbitals) are in `output.json`.
- **Independent sets of $C_7\boxtimes\overline{C_7}$:** counts by size $k=1..7$: $49,833,6027,19257,25823,11515,14$ (total $63518$); Aut-orbits by size: $1,10,37,116,140,69,1$ (total $374$). The unique $k=7$ orbit has size 14 (all slope-$\pm1$ diagonals). QSTAB pinching-upper-bound distribution over all orbits: $\{1.0:5,\ 2.0:97,\ 3.0:271,\ 3.5:1\}$; the single $3.5$ orbit is the max-independent-set orbit with true TH pinch $=\vartheta(C_7)=3.3176672$.

## 3. Orbit-reduced theta SDP values and CLARABEL residuals (`partII_orbit_theta_sdps`)

Orbit-reduced primal = maximize $\langle J,X\rangle$ over Aut-invariant $X\succeq0$, $\operatorname{Tr}X=1$, $X_{ij}=0$ on edges; orbit-reduced theta body = maximize handle overlap $s$ with Gram $M_{ii}=1$, $M_{ij}=0$ on non-edges of $G$; uniform radius $r=s^2$, $\varphi=1/r$.

| $G$ | primal LP (HiGHS) | primal CLARABEL | diff | body radius LP | body radius CLARABEL | $\varphi=1/r$ LP |
|---|---:|---:|---:|---:|---:|---:|
| $C_5$ | 2.236067977500 | 2.236067979342 | 1.8e-9 | 0.447213595500 | 0.447213585921 | 2.236067977500 |
| $C_7$ | 3.317667207394 | 3.317667210430 | 3.0e-9 | 0.301416609168 | 0.301416608064 | 3.317667207394 |
| $\overline{C_7}$ | 2.109916264175 | 2.109916267590 | 3.4e-9 | 0.473952458199 | 0.473952458053 | 2.109916264175 |
| $C_5^2$ | 5.000000000000 | 5.000000001782 | 1.8e-9 | 0.200000000000 | 0.199999967467 | 5.000000000000 |
| $C_7^2$ | 11.006915699018 | 11.006915724698 | 2.6e-8 | 0.090851972282 | 0.090851962232 | 11.006915699018 |
| $C_7\boxtimes\overline{C_7}$ | 7.000000000000 | 7.000000041642 | 4.2e-8 | 0.142857142857 | 0.142857137903 | 7.000000000000 |

CLARABEL residual ranges (all six graphs): primal $\min\lambda(X)\in[-7.9\times10^{-10},-2.6\times10^{-11}]$, trace error $\le1.2\times10^{-13}$, max edge entry $\le2.5\times10^{-15}$; theta-body $\min\lambda(\text{big block})\in[+1.8\times10^{-11},+6.7\times10^{-9}]$, diag error $\le4.8\times10^{-14}$, zero-entry error $\le1.0\times10^{-14}$. Full per-graph residuals are in `output.json`.

Orbit variables of the theta body at optimum: $C_7$: $t_{\pm1}=0.554958132$; $\overline{C_7}$: $(t_{\pm2},t_{\pm3})=(0.801937736,0.356895868)$. These satisfy $\lambda_0(M)=7r$: $C_7$: $7r=\vartheta(\overline{C_7})=2.109916264$; $\overline{C_7}$: $7r=\vartheta(C_7)=3.317667207$.

## 4. Orbit-level feasibility / sensitivity (`partIII_orbit_level_feasibility`)

- $\Theta_{\rm lo}=3.258840066218353$ (Lean), $1/\Theta_{\rm lo}=0.306857648636$; the $d=700$ checkpoint gives $0.306857583803$ (map's $2.148003$ is $7/\Theta_{\rm lo,d700}$; Lean gives $2.14800354$).
- Finite gate-inequality feasible interval for $r(C_7)$: $(1/\vartheta(C_7),\,1/\sqrt{10}]=[0.3014166092,\,0.3162277660]$, strictly containing the certified window $[0.3014166092,\,0.3068576486]$.
- Diagonal pinch numbers are in README §0 and `output.json:partIII...diagonal_pinch`; orbit sensitivity numbers in `...orbit_relaxation_sensitivity`; scaled-theta LP point in `...scaled_theta_corner_LP`.
- **Symmetric zero-orbital relaxation scan** (`...symmetric_zero_orbital_relaxation_scan`; Gram entries on theta zero orbitals bounded by $\varepsilon$ instead of 0): at $\varepsilon=0.001$ the six $\varphi$ values are $C_5=2.23330746$ (Gate 2 deficit $0.00276052$), $C_7=3.30999574$ (strict Gate-3 pass), $\overline{C_7}=2.10757703$ (fails strict Gate 3), $C_5^2=4.98007968$, $C_7^2=10.89786172$, $C_7\boxtimes\overline{C_7}=6.95825050$; the product $\varphi(C_7)\varphi(\overline{C_7})=6.976071$ falls below 7 (complement-duality failure). Submultiplicativity itself still holds on the three checked products. At $\varepsilon=0.0005$: $C_5=2.23468687$, product $=6.988019<7$. Thus symmetric relaxation is killed simultaneously by Gate 2, strict Gate 3 on $\overline{C_7}$, and complement duality.

## 5. Gate results (shared verifier; latest gate version on disk at run time = `2026-12-20-v6`)

| Candidate | v6 passed? | Failed checks | Exact margins |
|---|---:|---|---|
| `P2-W19-ORBIT-THETA` | **False** (kill) | `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` | $C_7=3.317667207394096$ (threshold $\vartheta(C_7)-10^{-9}\cdot\vartheta\approx3.3176672041$); $\overline{C_7}=2.109916264174742$ (threshold $\vartheta(\overline{C_7})+10^{-9}\vartheta(\overline{C_7})$). **Margin exactly 0** (collapse to $\theta$); no rounding false positive. |
| `P2-W19-WINDOW-POINT` | **True** (finite gate only) | none | $C_7=3.30$, margin $\vartheta-C_7=0.0176672$; $\overline{C_7}=7/3.3=2.1212121$, margin $0.0112959$; $C_7\boxtimes\overline{C_7}=7$; $C_7^2=10.89$. **WARNING:** this is only a 14-number feasibility witness, no cone/functional realizing it is constructed. |

## 6. What is proved vs numerical vs killed

- **Exact/computational facts:** automorphism group orders, orbit/suborbit tables, independent-set orbit counts, the 14 maximum independent sets of $C_7\boxtimes\overline{C_7}$ and their single Aut-orbit, and the QSTAB pinch upper bounds. Orbit reduction itself is an exact symmetry argument.
- **Numerical:** all CLARABEL/HiGHS values and residuals; the sensitivity thresholds (bisection to 1e-12).
- **Killed mechanisms:**
  - Aut-symmetrised Lovász theta (primal or theta body) $\equiv\theta$ on every gate graph → fails strict Gate 3 with zero margin; duplicate of Bucket 3/15.
  - Symmetric zero-orbital relaxation of the theta Gram body: enlarges $C_5$ too (at $\varepsilon=0.001$, $\varphi(C_5)=2.233307$, Gate 2 deficit $0.002761$), enlarges $\overline{C_7}$ (fails Gate 3) and cannot satisfy the diagonal product $r(C_7)r(\overline{C_7})\le1/7$ once $r(C_7)>1/\vartheta(C_7)$ with $r(\overline{C_7})$ unchanged.
  - Bulge-only asymmetric relaxation: violates diagonal validity by excess $0.002579$ at the window upper end unless $\overline{C_7}$ is simultaneously shrunk by $\ge1.773\%$ (not achievable by any relaxation of the same type).
  - Pure value-point feasibility: passes the finite gate but is not a spectral point/cone; explicitly not claimed as a survivor mechanism.
- **Blockers:** no non-$\ell_2$/non-Lasserre PSD anti-blocking corner family was found that simultaneously bulges $C_7$ and shrinks $\overline{C_7}$ while preserving tensor closure — this is the same missing lemma as the master map §5 Target (b); the orbit language reduces it to finding a supermultiplicative asymmetry factor $\lambda$ with $\lambda(C_7)>1>\lambda(\overline{C_7})$.

## 7. Prior-art search performed

`rg`/`archive_search` over `research/` for: `curvature-asymmetry` campaign README/notes/KILL ledger, `optimal-face-booleanity` notes, Buckets 3,15,20,27, `theta body convex corner`, `TH(G)`, `orbit`, `Aut(C7^2) order 392`, `diagonal pinning C7 x Cbar7`, `off-diagonal orbits`. Prior work located: `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/` (five killed candidates + reflection mixture), `research/08_open_exploration/2026-12-20_optimal-face-booleanity/` (D4-orbit RLT-2+Shor LP: 10 orbit variables), and the master obstruction map Buckets 3/15/20/27. None of them contains the orbit tables, the independent-set-orbit pinch count, or the orbit-reduced theta-body sensitivity computed here.
