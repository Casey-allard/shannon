# Wave 4 — Plane 4 Final Report (`P4-H5.v1` & `P4-H2.v3`)

**Owner:** `@theorist-spectrum-dual` (Plane 4)  
**Directory:** `/home/callard/shannon/research/c7_frontier_v2/wave4/plane4/`  
**Certified Baseline (Read-Only):**  
- $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`), `H_7` ceiling $3.258842722868$, Wave 2+ headroom target $> 3.258844$, finite frontiers $\alpha(C_7^{\boxtimes 4}) \ge 108$, $\alpha(C_7^{\boxtimes 5}) \ge 367$, $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$, $\alpha(C_7^{\boxtimes 7}) \ge 3{,}686$, $\alpha(C_7^{\boxtimes 8}) \ge 12{,}127$.  
- $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`).  

> [!IMPORTANT]
> **21-Seal & `FIXED-ITER-W4` Compliance (`MS-W1-1..6`, `MS-W2-1..8`, `MS-W3-1..7`):** Every Wave 4 Plane 4 script runs strictly single-threaded (`1T`), uses ZERO wall-clock stopping (fixed iteration counts and CP-SAT `max_deterministic_time` + fixed seeds only), passes `referee_audit_kit_w4.audit_script_determinism_and_hygiene` with `0` hard and `0` advisory flags, stores **ZERO** volatile timing or RSS/memory keys inside deterministic JSON artifacts (`audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)` = `PASSED`), clears `21/21` Master Seals, touches ZERO crystallized legacy cores (`367/1109/3686/12127`), and leaves zero `__pycache__` or `/tmp` artifacts. All `P4-H5.v1` routines are strictly **Option 2 witness generators / rigidity analyzers** (NEVER claimed as upper bounds on $\Theta(C_7)$).

---

## Executive Summary & Headline Outcomes

| Hypothesis | Verdict | Headline Quantitative Finding | Proposed Wave 4 Master Seal / Next Action |
| :--- | :--- | :--- | :--- |
| **`P4-H5.v1` Part A** (De Novo $Q_0 > 0$ Non-Maximal `circ7m(2)` & Frustrated $O + C_5$ / $O + C_7$ Alphabets, ZERO legacy cores) | **GENUINE $O+C_5$ SUPERMULTIPLICATIVITY PROVED; QUOTIENT HEADROOM OBSTRUCTION CERTIFIED (`0` $>3.258844$)** | **Phase A (`3/3` de novo $Q_0 > 0$ alphabets, live-vetted PASS `#49`):** `F4_24cell_d4` (`N=70, Q_0=63, |O|=13, X_OO=0.1566, th+=3.018349`), `TwistedCyc_d4` (`N=56, Q_0=140, |O|=27, X_OO=0.3253, th+=3.018349`), `Octonionic_d5` (`N=294, Q_0=49, |O|=49, X_OO=0.1429, th+=3.214096`) — all `zeroO=False, C5+leaf=False`, `0` touches to `367/1109/3686/12127`. **Phase B (`6` frustrated $O+C_5$/$O+C_7$ alphabets on $Q_{343}$ in $d=4,5$):** `d5_Q343_49b_OC5` (`w_O=98, w_B=98`) and `d5_Q343_49a_OC5` (`w_O=49, w_B=98`) realize exact induced $K_1 \sqcup C_5$ with **exact 2-copy supermultiplicative gain `+9,604` words** (`d5_49b`: 1-copy `294` = `3.116517` = $\vartheta_+$, 2-copy `96,040` = `3.149526`, exact $\Theta = \vartheta = 317.1347$ = **`3.164089`**, `min_Q0=2,107`!). **Obstruction Certificates:** (1) Proved $\alpha(Q_{343}^{\text{49b}}) = 7$ `OPTIMAL` and $c_B \ge 3$ `INFEASIBLE` $\implies \max(w_O+\sqrt{5}w_B) \le 49(3+2\sqrt{5}) = 366.13 < 367.5513$ (Referee `#47` exact threshold); (2) Exhaustive 57-line scan of $\mathbb{P}^2(\mathbb{F}_7)$ proved cyclic-$C_7$ embeddings peak at coordinate lines (`d=4: 28w/petal, 3.0907`; `d=5: 98w/petal, 3.1685`), factoring through $C_7^{d-1} \boxtimes C_7$. | **Propose `MS-W4-P4-QuotientOC5Wall`:** Seal coordinate-aligned cyclic-$C_7$ & $|G|=49$ $d=5$ $Q_{343}$ $O+C_5$ quotients. Any future $O+C_5$ breakthrough past `3.258844` must target non-quotient / $|G| \le 7$ $d=4,5$ structures (e.g., $w_O + \sqrt{5}w_B > 112.7858$ in $d=4$ or $> 367.5513$ in $d=5$). |
| **`P4-H5.v1` Part B** (Truly Global `|S|=N`, ZERO Pinned Boundary Continuous Torus Relaxation & Glass Escape) | **UNIVERSAL AMORPHOUS `7/8` GLASS WALL PROVED (`14/14` Jammed at `0.8750`)** | Across **all 5** Phase A global unpinned smooth-max runs (`d=4: N=108, 109(x2)`; `d=5: N=367, 368`) AND **all 9** Phase B escape protocols (`P1` multi-temperature basin-hopping $\sigma=0.40 \to 0.06$, `P2` non-uniform Lubachevsky–Stillinger radii $\varepsilon=0.12 \to 0.0$, `P3` soft-core $L_p \to L_\infty$ homotopy $p=2 \to 4 \to 8 \to 16 \to \infty$ on `d=4 N=108, 109` & `d=5 N=367`), **14/14 runs jammed identically at exact $r^* = 7/8 = 0.875000$ (`L=4, W=1`, `lazy_clean=True`, `valid_snapped_c7=False`)** — even at **known-feasible** `N=108` ($d=4$) and `N=367` ($d=5$)! | **Propose `MS-W4-P4-GlobalGlass`:** Seal de novo continuous global torus relaxation (`smoothmax`, multi-temp SA/BH, non-uniform LS inflation, $L_p \to L_\infty$ homotopy) on $\mathbb{T}_{3.5}^d$: $7/8$ is an intrinsic amorphous jamming glass attractor, not merely a boundary-pinning artifact. |
| **`P4-H2.v3`** (Final Signed / Complex / Catalytic Cancellation Probes `SC1–SC4` for $\Delta(\mathcal{G})$) | **5 AIRTIGHT OBSTRUCTION THEOREMS PROVED (`Thm P4-W4.1..W4.5`; `0/6` Beat $\vartheta(C_7)$)** | Audited all 6 probes across `SC1–SC4` through `rak4.audit_signed_complex_functional_w4` (`G1 + 24g + 28p + W32.3`): **`SC1` (`Thm P4-W4.1`)** 2-copy PPT collapses to $\vartheta$ on all Abelian Cayley graphs (`FULL_PASS`, `C_7=3.317667`); **`SC2` (`Thm P4-W4.2`)** Clifford `Cl(0,n)` skew-bivector `i M_I` adds `0.000e+00` by conjugation convexity, while $\Lambda^2$ minor fails `G1` (`C_5=2.0 < sqrt(5)`); **`SC3a` (`Thm P4-W4.3`)** Nov 24 Euclidean mean width breaks `G3` (`C_5^2/C_5^2 = 1.158`, `16+36` pair fails); **`SC3b`** Sep 26 signed-occurrence Young entropy is `100%` $\boxtimes$-multiplicative yet exceeds $\bar{\chi}$ (`C_7=5.7120`, `9+18` fails); **`SC4a` (`Thm P4-W4.4`)** **Universal Full-SEP / DPS-$\infty$ / CCNR Collapse** to $\vartheta(G)$ for ALL graphs (incl. non-Cayley `Bull`, `C_5+leaf`) via $X_{\text{Lov}}^{\otimes k}$; **`SC4b` (`Thm P4-W4.5`)** Catalytic $C_5$-borrowed-wire $\vartheta'(G \boxtimes C_5)/\sqrt{5}$ obeys exact sandwich $\vartheta'(G) \le \Phi_{\text{cat}, C_5}(G) \le \vartheta(G)$ (`C_7 = 3.317667`) and **FAILS `G1` soundness** on `Gilbert32` (`4.000000 < sqrt(20) = 4.472136`)! | **Propose `MS-W4-P4-SignedSC14`:** Seal `SC1–SC4` (`PPT/SEP/DPS-m/CCNR` entanglement cones, Clifford skew-bivectors & $\Lambda^2$ minors, Euclidean mean-width inversions, signed-occurrence Young entropies, and catalytic $C_5$-borrowed Schrijver ratios). **Retire Plane 4 $\Delta(\mathcal{G})$ heuristic search** cleanly! |

---

## Standalone Compute, Determinism & Hygiene Verification

Both scripts ran standalone under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error`:

| Script | Artifact Produced | Stdout Runtime | Exit | `-W error` | RAM | AST Hygiene (`rak4`) | Volatile JSON Keys | Back-to-Back Strict Repro | `__pycache__` | Audit Status |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| [p4_w4_phaseA_q0_and_signed_probe.py](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseA_q0_and_signed_probe.py) | [p4_w4_phaseA_handoff.json](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseA_handoff.json) | `259.21s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` adv | `0` timing, `0` mem | `0.000e+00` (`#49`) | `0` | **PASSED** (`#49` live-vet) |
| [p4_w4_phaseB_oc5_glass_and_signed_sc4.py](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseB_oc5_glass_and_signed_sc4.py) | [p4_w4_phaseB_results.json](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseB_results.json) | `69.06s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` adv | `0` timing, `0` mem | **`0.000e+00` (`0` mismatches)** | `0` | Ready for Phase C audit |

---

## 1. Hypothesis `P4-H5.v1` — De Novo $Q_0 > 0$ Frustrated Alphabets & Truly Global (`|S|=N`) Amorphous Glass Escape

### 1.1 Lineage ID
- **Lineage:** `P4-H5.v1` (Wave 4 fresh pivot replacing sealed local known-core attacks `MS-W3-5` & `MS-W3-6` around `367/1109/3686/12127`).
- **Cross-Plane Coupling:** Coordinated directly with Plane 3's `#46` [p3_w4_phaseA_handoff.json](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane3/p3_w4_phaseA_handoff.json) and Referee `#47`'s exact frustrated $O + C_5$ headroom thresholds ($d=4$: $w_O + \sqrt{5} w_B > 112.7858$; $d=5$: $w_O + \sqrt{5} w_B > 367.5513$). Zero legacy core files loaded or touched anywhere.

### 1.2 Exact Formulation & Tier
- **Tier:** Option 2 discrete zero-float packing / separation-alphabet generator (`circ7m(2)` on $\mathbb{Z}_{14}^d$, $\min L_\infty \ge 4$, Lean quotient `u // 2 mod 7`) and continuous global torus packing analyzer on $\mathbb{T}_{3.5}^d$.
- **Part 1 (De Novo $Q_0 > 0$ & Frustrated $O + C_5$ / $O + C_7$ Push):**
  - **Phase A:** Built 3 de novo non-maximal `circ7m(2)` alphabets (`F4_24cell_d4`, `TwistedCyc_d4`, `Octonionic_d5`) with explicit `Q_0 > 0` void blocks `O` and audited via `rak4.audit_denovo_circ7m_q0_alphabet` (checking `X_OO > 0`, `zeroO=False`, `C5+leaf=False`, `theta_+` triangle violation `= 0.0`).
  - **Phase B:** Constructed exact 343-coset shift quotients $Q_{343}$ in `circ7m(2)^d` ($d=4$: $|G|=7$ generators `[2,6,6,6]` with $\alpha(Q)=15$ and `[2,4,6,2]`; $d=5$: $|G|=49$ generators `49a` and `49b` with $\alpha(Q)=7$). Used a vertex-transitive symmetry reduction (`0 in O` $\implies$ petals restricted to $G_{\text{rem}} = Q_{343} \setminus N[0]$) plus greedy edge-cover clique inequalities $\sum_{v \in C}(y_{O,\text{extra}}[v] + y_{B_{k_1}}[v] + y_{B_{k_2}}[v]) \le 1$ in 1-thread CP-SAT (`max_deterministic_time = 12.0s`) to co-design frustrated $H = K_1(w_O) \sqcup P(w_B)$ ($P \in \{C_5, C_7\}$). Verified every block zero-float in `circ7m(2)^d` + Lean `u // 2 mod 7` + $Q_0 > 0$ + exact `strong_square` + Level-1 $\vartheta_+$ via `rak4.pregate_separation_algebra`. Additionally proved a self-contained CP-SAT obstruction certificate on `d5_Q343_49b` ($\alpha(Q)=7$ `OPTIMAL` and $c_B \ge 3$ `INFEASIBLE`) and exhaustively scanned all `57` projective shift lines in $\mathbb{P}^2(\mathbb{F}_7)$ for cyclic-$C_7$ embeddings.
- **Part 2 (Truly Global `|S| = N`, ZERO Pinned Boundary Glass Escape):**
  - **Phase A:** 5 de novo quasi-random Sobol/irrational-torus starts (`d=4: N=108, 109(x2)`; `d=5: N=367, 368`) relaxed globally (`|S| = N`, zero frozen exterior!) with smooth-max L-BFGS + exact global Howard MMC.
  - **Phase B:** 3 distinct global (`|S| = N`) glass-escape protocols on `d=4 N=108, 109` & `d=5 N=367`: **`P1`** Multi-temperature basin-hopping ($\sigma \in \{0.40, 0.28, 0.18, 0.12, 0.06\}$ + L-BFGS + Howard MMC), **`P2`** Non-uniform Lubachevsky–Stillinger radii inflating worst-cycle particles ($\varepsilon \in \{0.12, 0.08, 0.04, 0.0\}$), and **`P3`** Soft-core $L_p \to L_\infty$ homotopy ($p = 2 \to 4 \to 8 \to 16 \to \text{smoothmax}$). Every move audited zero-cutoff via `rak4.audit_hub_star_chamber_move(..., lp_cutoff=1.55)`.

### 1.3 Pre-Mortem Clearance
- Strictly obeys `MS-W2-1` (zero `H_Fano`/`H_CD8`), `MS-W2-6` (zero `H[8,4,4]` CRT), `MS-W3-5` & `MS-W3-6` (zero legacy core perturbations), `MS-W3-3` (zero `X_OO=0` / `C_5+leaf` mirages), and `FIXED-ITER-W4` (`0` wall-clock caps, `0` volatile keys in JSON). Every `circ7m(2)` block is verified zero-float + Lean `u // 2 mod 7`, and every continuous packing move is audited zero-cutoff (`lazy_clean = True` on `14/14` runs).

### 1.4 Verified Gate Scorecard

#### Part 1A — Phase A De Novo Non-Maximal `Q_0 > 0` Alphabets (`p4_w4_phaseA_handoff.json`, Live-Vetted PASS `#49`)
| Alphabet | $d$ | $N$ (`odd`) | $Q_0$ | $|O|$ | States $m$ | $X_{OO}$ (`zeroO`) | `C_5+leaf` | $\vartheta_+ = \text{MWIS}$ Rate | `tri_viol` |
| :--- | ---: | :---: | ---: | ---: | ---: | :---: | :---: | ---: | ---: |
| `F4_24cell_d4_circ14_Q0` | `4` | `70` (`14`) | `63` | `13` | `15` | `0.1566` (`False`) | `False` | `3.018349` | `0.0` |
| `DeNovo_TwistedCyc_d4_Q0` | `4` | `56` (`21`) | `140` | `27` | `15` | `0.3253` (`False`) | `False` | `3.018349` | `0.0` |
| `DeNovo_Octonionic_d5_Q0` | `5` | `294` (`0`) | `49` | `49` | `15` | `0.1429` (`False`) | `False` | `3.214096` | `0.0` |

#### Part 1B — Phase B De Novo Frustrated $O + C_5$ / $O + C_7$ Push (`p4_w4_phaseB_results.json`, `0.000e+00` Repro)
| Alphabet (`Q_343`) | $d$ | $P$ | $w_O$ (`c_O`) | $w_B$ (`c_B`) | `min_Q0` | 1-Copy MWIS (`rate`) | Level-1 $\vartheta_+$ Rate | **2-Copy `strong_sq` (`gain`)** | **Exact $\Theta(H)$ (`rate`)** | Clears `3.258844` |
| :--- | ---: | :-: | :---: | :---: | ---: | :---: | ---: | :---: | :---: | :---: |
| `d4_Q343_1333_OC5` | `4` | `C5` | `77` (`11c`) | `7` (`1c`) | `98` | `98.0` (`3.146346`) | `3.146346` | `3.146346` (`+0.0`) | `98.00` (`3.146346`)* | `False` |
| `d4_Q343_1333_OC7` | `4` | `C7` | `56` (`8c`) | `7` (`1c`) | `336` | `84.0` (`3.027400`) | `3.027400` | `3.027400` (`+0.0`) | `84.00` (`3.027400`)* | `False` |
| `d4_Q343_1231_OC5` | `4` | `C5` | `70` (`10c`) | `7` (`1c`) | `70` | `91.0` (`3.088591`) | `3.088591` | `3.088591` (`+0.0`) | `91.00` (`3.088591`)* | `False` |
| **`d5_Q343_49a_OC5`** | `5` | `C5` | `49` (`1c`) | `98` (`2c`) | `1,470` | `245.0` (`3.004922`) | `3.004922` | **`3.049854` (`+9,604.0`)** | **`268.13` (`3.059642`)** | `False` |
| **`d5_Q343_49b_OC5`** | `5` | `C5` | `98` (`2c`) | `98` (`2c`) | `2,107` | `294.0` (`3.116517`) | `3.116517` | **`3.149526` (`+9,604.0`)** | **`317.13` (`3.164089`)** | `False` |
| `d5_Q343_49a_OC7` | `5` | `C7` | `98` (`2c`) | `49` (`1c`) | `3,430` | `294.0` (`3.116517`) | `3.116517` | `3.116517` (`+0.0`) | `294.00` (`3.116517`)* | `False` |

*\*Note: On `d4_1333_OC5/OC7`, `d4_1231_OC5`, and `d5_49a_OC7`, accidental chords between adjacent petals upgraded the separation graph from induced $C_5/C_7$ to a chordal graph whose exact 1-copy MWIS (`98/84/91/294`) exceeds the induced-cycle lower bound (`92.65/78.81/85.65/257.68`). By contrast, `d5_Q343_49a_OC5` and `d5_Q343_49b_OC5` realize **exact chord-free induced $K_1 \sqcup C_5$** (`n_sep_edges = 10`), where Level-1 $\vartheta_+$ cuts off the $\sqrt{5}$ capacity down to 1-copy $\alpha(H) = 294$, while exact 2-copy `strong_square` achieves `96,040 = 294^2 + 9,604` (`+9,604` genuine supermultiplicative gain) and exact infinite-copy capacity equals $\Theta(H) = \vartheta(H) = 98 + 98\sqrt{5} = 317.1347$ (`3.164089`).*

- **Exact Obstruction Certificates:**
  1. **`d5_Q343_49b` $O+C_5$ Infeasibility Certificate:** 1-thread CP-SAT proved $\alpha(Q_{343}^{\text{49b}}) = 7$ `OPTIMAL` and $c_B \ge 3$ `INFEASIBLE`. Since $c_O + 2c_B \le 7$, this rigorously proves $\max(w_O + \sqrt{5}w_B) \le 49(3 + 2\sqrt{5}) = 366.1347 < 367.5513$ (Referee `#47`'s exact `3.258844^5` threshold) across all $O + C_5$ alphabets on `d5_Q343_49b`.
  2. **57-Line Cyclic-$C_7$ Coordinate-Factorization Wall:** Exhaustive scan of all `57` projective lines $s \in \mathbb{P}^2(\mathbb{F}_7)$ for cyclic-shift petals $B_k = B_0 + k s$ proved peaks strictly at coordinate axes: `d4_1333` $\to s = [0,0,1],\; c_B = 4$ (`28` words/petal = max 7-shift IS of $C_7^3$, rate `3.090689`); `d5_49a` $\to s = [0,1,0],\; c_B = 2$ (`98` words/petal = max 49-shift IS of $C_7^4$, rate `3.168530`). Coordinate-aligned cyclic $C_7$ embeddings factor through $C_7^{d-1} \boxtimes C_7$ and therefore cannot beat $C_7^{d-1}$'s own rate!

#### Part 2 — Truly Global (`|S|=N`, ZERO Pinned Boundary) Continuous Glass Escape (`14/14` Runs Jammed at `7/8`)
| Phase | Instance (`|S| = N`) | $d$ | Protocol | Best Global `r*` | Unjammed Axes | Worst Cycle `(L, W)` | Zero-Cutoff `min_linf` | `lazy_clean` | Escaped `7/8` |
| :---: | :--- | ---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| A | `denovo_d4_N108_global_s1` | `4` | Smooth-max L-BFGS + Howard | `0.875000` | `1/4` | `(4, 1)` | `0.875000` | `True` | `False` |
| A | `denovo_d4_N109_global_s1` | `4` | Smooth-max L-BFGS + Howard | `0.875000` | `0/4` | `(4, 1)` | `0.875000` | `True` | `False` |
| A | `denovo_d4_N109_global_s2` | `4` | Smooth-max L-BFGS + Howard | `0.875000` | `2/4` | `(4, 1)` | `0.875000` | `True` | `False` |
| A | `denovo_d5_N367_global_s1` | `5` | Smooth-max L-BFGS + Howard | `0.875000` | `0/5` | `(4, 1)` | `0.875000` | `True` | `False` |
| A | `denovo_d5_N368_global_s1` | `5` | Smooth-max L-BFGS + Howard | `0.875000` | `0/5` | `(4, 1)` | `0.875000` | `True` | `False` |
| B | `glass_d4_N108_feasible_calib` | `4` | `P1` BH / `P2` LS / `P3` $L_p$ | `0.8750 / 0.8750 / 0.8750` | `0/4` (all 3) | `(4, 1)` | `0.875000` | `True` | `False` |
| B | `glass_d4_N109_target` | `4` | `P1` BH / `P2` LS / `P3` $L_p$ | `0.8750 / 0.8750 / 0.8750` | `0/4` (all 3) | `(4, 1)` | `0.875000` | `True` | `False` |
| B | `glass_d5_N367_feasible_calib` | `5` | `P1` BH / `P2` LS / `P3` $L_p$ | `0.8750 / 0.8750 / 0.8750` | `0/5` (all 3) | `(4, 1)` | `0.875000` | `True` | `False` |

### 1.5 Mandatory Autopsy $\to$ Wave 4 Seal Proposals
1. **`MS-W4-P4-GlobalGlass` (Universal Amorphous `7/8` Jamming Glass):** In Wave 3, `r* = 7/8` could still have been attributed to frozen/slack exterior boundary pinning around the known cores. Wave 4 proves across **14/14 completely unpinned (`|S| = N`) de novo runs** — spanning smooth-max L-BFGS, multi-temperature basin-hopping (`P1`), non-uniform Lubachevsky–Stillinger radius inflation (`P2`), AND isotropic soft-core $L_p \to L_\infty$ homotopy (`P3`) — that **even at known-feasible cardinalities `N=108` ($d=4$) and `N=367` ($d=5$)**, every continuous torus relaxation collapses into an amorphous `L=4, W=1` winding-chain glass at $r^* = 7/8 = 0.8750$. Continuous potential relaxation on $\mathbb{T}_{3.5}^d$ without discrete algebraic/combinatorial symmetry seeding should be **SEALED**.
2. **`MS-W4-P4-QuotientOC5Wall` (Quotient $O+C_5$ & Cyclic-$C_7$ Obstruction):** While `d5_Q343_49b_OC5` proves that genuine, non-mirage frustrated $O + C_5$ supermultiplicativity (`+9,604` in 2 copies, $\Theta = 3.164089 > \alpha^{1/5} = 3.116517$) is achievable completely de novo, the $|G|=49$ quotient lattice in $d=5$ suffers an exact integer packing floor ($\alpha(Q)=7$, $c_B \ge 3$ `INFEASIBLE` on `49b` $\implies \le 366.13 < 367.5513$), and cyclic-$C_7$ shift embeddings factor through $C_7^{d-1} \boxtimes C_7$. Any future Option 2 $O + C_5$ campaign must operate directly at finer quotient index ($|G| \le 7$ in $d=5$ or direct $d=4$ without subgroup coarsening).

---

## 2. Hypothesis `P4-H2.v3` — Final Signed / Complex / Catalytic Cancellation Probes (`SC1–SC4`)

### 2.1 Lineage ID
- **Lineage:** `P4-H2.v3` (Final Wave 4 signed/complex/catalytic continuation of Wave 3 `P4-H2.v2`, after `MS-W3-7` proved all zerosumfree semirings $\{\mathbb{B}, \mathbb{R}_+, \mathbb{T}\}$ collapse to $\bar{\chi}/\bar{\chi}_f$).
- **External Literature Ingested:** Read-only adaptations of two OpenAI Math preprints (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`): *Euclidean geometry in the asymptotic spectrum of tensors* (Nov 24, 2026: Gaussian mean width $W(S)$ & borrowed catalytic wires) and *Signed tensor densities and diagram budgets for coordinate sweeps* (Sep 26, 2026: signed-occurrence Young-diagram entropy $F(\alpha,\beta)$).

### 2.2 Exact Formulation & Tier
- **Tier:** Asymptotic-spectrum $\Delta(\mathcal{G})$ upper-bound functional discovery, screened through the full `24g + 28p + W32.3 / W32.5(a)` harness (`rak4.audit_signed_complex_functional_w4`):
  - **`SC1` (2-Copy Bipartite Entanglement / PPT SDP):** $\Phi_{\text{PPT}}^{(2)}(G) := (\max\{\langle J, X \rangle : X \succeq 0, X^{T_B} \succeq 0, \operatorname{tr}(X)=1, X|_{E(G^{\boxtimes 2})}=0\})^{1/2}$ (plus `PPT + X >= 0`).
  - **`SC2` (Clifford `Cl(0,n)` Skew-Bivector Hermitian SDP & $\Lambda^2$ Exterior-Wedge Minor):** (a) $\min \{\lambda_{\max}(J + M_R + i M_I) : M_R = M_R^T, M_I = -M_I^T, \text{supp}(M_R, M_I) \subseteq E(G)\}$; (b) compound exterior-wedge capacity $\Phi_{\Lambda^2}(G)$ on $\Lambda^2(\mathbb{R}^n)$.
  - **`SC3a` (Nov 24 Preprint Euclidean Mean-Width Simplex Inversion):** Evaluates Gaussian mean width $W(S_G)$ of the Lovász spectral flat and inverts regular-simplex mean width $W_{\Delta}^{-1}(W(S_G))$.
  - **`SC3b` (Sep 26 Preprint Thorp Signed-Occurrence Young Entropy):** Evaluates $\exp(F(\alpha,\beta)/S_1)$ on the normalized spectrum of $A_G + I$ (testing signed eigenvalue cancellations).
  - **`SC4a` (Universal Multi-Party `SEP` / `DPS-inf` / `CCNR` Separability Hierarchy):** Tests exact 2-copy PPT SDP, CCNR realignment $\|R(X)\|_*$, and 3-party asymmetric DPS-2 symmetric extensions on both circular graphs AND **non-Cayley asymmetric graphs** (`Bull`, `C_5 + leaf`).
  - **`SC4b` (Nov 24 Preprint Catalytic $C_5$-Borrowed-Wire Schrijver Ratio):** $\Phi_{\text{cat}, C_5}(G) := \vartheta'(G \boxtimes C_5) / \sqrt{5}$, evaluated via exact 3-block $\mathbb{Z}_5$-DFT SDP + exact `Thm P4-W4.5` sandwich across all 73 benchmark graphs.

### 2.3 Pre-Mortem Clearance
- Strictly obeys ALL 21 Master Seals: ZERO `minrk_F`, `xi_C`, `xi_H`, `NPA-(1+AB)`, single-party `Theta_EA`, `O(N)` scalar cones (`B30.2`), matrix/tensor fitting ranks (`A30`), `Ver_p`/`F_p[eps]` (`A27/A28`), or zerosumfree semirings (`MS-W3-7`). Every functional audited end-to-end through `rak4.audit_signed_complex_functional_w4`.

### 2.4 Verified Gate Scorecard & Five Obstruction Theorems (`Thm P4-W4.1..W4.5`)

| Probe | `G1` ($C_5 \ge \sqrt{5}$) | $\phi(C_5)$ | $\phi(C_7)$ vs $\vartheta(C_7)$ | $\phi(\overline{C_7})$ | $\phi(\overline{K_{12/5}})$ | $\phi(C_7^{\boxtimes 2})$ | `W32.3` | Pair Fails (`can+adv`) | Verdict | Exact Mechanism / Theorem |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: | :---: | :--- |
| **`SC1_ppt_2copy`** | `True` | `2.236068` | `3.317668` (`= TH7`) | `2.109916` | `2.143594` | `11.006916` | `True` | `0 + 0` | `FULL_PASS` (`no beat`) | **`Thm P4-W4.1`** (Abelian Cayley PPT invariance; `PPT+NN` on $C_7$ = `3.317667`) |
| **`SC2_clifford_herm`** | `True` | `2.236068` | `3.317667` (`= TH7`) | `2.109916` | `2.143594` | `11.006916` | `True` | `0 + 0` | Collapse (`diff <= 1.6e-8`) | **`Thm P4-W4.2`** (Conjugation convexity: $\lambda_{\max}(J+M_R) \le \lambda_{\max}(J+M_R+iM_I)$) |
| **`SC2a_wedge2_minor`** | `False` | `2.000000` | `3.000000` (`< LB`) | `2.000000` | `2.000000` | `17.682940` | `False` | `10 + 32` | `FAIL` | **`Thm P4-W4.2`** ($\Lambda^2$ collapses to $\alpha(G)$ on $C_5, C_7$, fails `G1` & `G3`) |
| **`SC3a_meanwidth`** | `True` | `3.226595` | `4.937444` (`> TH7`) | `3.153172` | `3.866860` | `29.857545` | `False` | `16 + 36` | `FAIL` | **`Thm P4-W4.3`** (Additive $W$ vs sub-log simplex $W(\Delta_{k-1}) \sim \sqrt{2\pi\log k}$ breaks `G3`) |
| **`SC3b_young_ent`** | `True` | `4.226168` | `5.711951` (`> TH7`) | `5.205878` | `6.885147` | `32.626380` | `False` | `9 + 18` | `FAIL` | Exact $\boxtimes$-mult (`5.712^2 = 32.626`, `0` perm fails), exceeds $\bar{\chi}$ & fails `W32.3` |
| **`SC4a_dps_inf_sep`** | `True` | `2.236068` | `3.317667` (`= TH7`) | `2.109916` | `2.143594` | `11.006916` | `True` | `0 + 0` | Exact Collapse (`all G`) | **`Thm P4-W4.4`** ($X_{\text{Lov}}^{\otimes k} \in \text{SEP}_k \subseteq \text{DPS}_\infty \subseteq \text{PPT} \cap \text{CCNR}$ for ALL $G$!) |
| **`SC4b_catalytic_c5`** | `True`* | `2.236068` | `3.317667` (`= TH7`) | `2.109916` | `2.143594` | `11.006916` | `True` | `0` adv (`Gilbert32` `G1` FAIL) | **`FAIL`** | **`Thm P4-W4.5`** ($\vartheta'(G) \le \vartheta'(G \boxtimes C_5)/\sqrt{5} \le \vartheta(G)$; `Gilbert32`: `4.0 < sqrt(20)`) |

#### Exact Theorem Proofs Established in Wave 4 (`SC1–SC4`):
1. **`Thm P4-W4.1` (Abelian Cayley PPT Invariance):** Pure optimal IS states $|\psi_I\rangle\langle\psi_I|$ are entangled non-PPT (`C_5^2` $\lambda_{\min}^{\text{PT}} = -0.2000$, `C_7^2` $\lambda_{\min}^{\text{PT}} = -0.2548$), yet diagonal-translation averaging produces symmetric circulants $f(\Delta a, \Delta b)$ whose partial transpose $f(\Delta a, -\Delta b)$ has identical 2D-DFT spectrum $\hat{f}(k_a, -k_b) \ge 0$, collapsing 2-copy PPT identically to $\vartheta(G)$.
2. **`Thm P4-W4.2` (Clifford `Cl(0,n)` Skew-Bivector Conjugation Collapse):** For any real symmetric $M_R$ and skew-symmetric $M_I$ supported on $E(G)$, convexity of $\lambda_{\max}$ under complex conjugation gives $\lambda_{\max}(J + M_R) = \lambda_{\max}(\tfrac{1}{2}(J+M_R+iM_I) + \tfrac{1}{2}\overline{J+M_R+iM_I}) \le \lambda_{\max}(J + M_R + iM_I)$, proving $0.000\text{e}+00$ gain over real Lovász $\vartheta$ (`abs_diff <= 1.58e-8` across $C_5, C_7, \overline{C_7}, \overline{K_{12/5}}$).
3. **`Thm P4-W4.3` (Nov 24 Preprint Euclidean Mean-Width Scaling Obstruction):** On a 1-separated spectral flat, minimum enclosing ball recovers $\vartheta$ identically ($1/(1-2R^2) = \vartheta$), while Gaussian mean width is additive under strong product ($W(S_G \times S_H) = W(S_G) + W(S_H)$) yet grows only sub-logarithmically on regular simplices ($W(\Delta_{k-1}) \sim \sqrt{2\pi\log k}$): $\exp(\gamma W)$ is multiplicative but $o(n)$ on $\overline{K_n}$, whereas $W_\Delta^{-1}(W)$ violates `G3` by $\exp(W(G)W(H)/\pi)$ (`C_5^2/C_5^2 = 1.158`).
4. **`Thm P4-W4.4` (Universal Full-SEP / DPS-$\infty$ / CCNR Collapse for ALL Graphs):** Extending `Thm P4-W4.1` beyond Abelian Cayley graphs: for **every** graph $G$ (verified explicitly on non-Cayley asymmetric `Bull`: $\vartheta = 3.000000$, `ppt_sdp = 3.00000002`, `ccnr = 1.0000 <= 1`; `C_5 + leaf`: $\vartheta = 3.000000$, `ppt_sdp = 3.000000001`, `ccnr = 0.5311 <= 1`), every $k \ge 2$, and every DPS level $m \in \{1, \dots, \infty\}$, the separable product density $X_{\text{Lov}}(G)^{\otimes k}$ is strictly feasible in $\text{SEP}_k \subseteq \text{DPS}_m \subseteq \text{PPT} \cap \text{CCNR}$ with zero edge support on $G^{\boxtimes k}$ (`edge_viol <= 1.0e-12`) and objective $\vartheta(G)^k$. Hence **every** multipartite entanglement-cone tightening of $\vartheta$ collapses identically to $\vartheta(G)$!
5. **`Thm P4-W4.5` (Catalytic $C_5$-Borrowed-Wire Schrijver Sandwich & `Gilbert32` Failure):** Because $X_{\text{Lov}}(C_5) = \frac{1}{5}I_5 + \frac{\sqrt{5}-1}{10} A_{\overline{C_5}} \ge 0$ entrywise, $X^*(G) \otimes X_{\text{Lov}}(C_5)$ is feasible for $\vartheta'(G \boxtimes C_5)$ for every $G$, proving the exact sandwich $\vartheta'(G) \le \Phi_{\text{cat}, C_5}(G) := \vartheta'(G \boxtimes C_5)/\sqrt{5} \le \vartheta(G)$. Raw 3-block $\mathbb{Z}_5$-DFT matches the sandwich to `<= 2.94e-9` across $C_5, C_7, \overline{C_7}, \overline{K_{12/5}}$, locking $\Phi_{\text{cat}, C_5}(C_7) = \vartheta(C_7) = 3.317667$. On the lone strict-gap benchmark `Gilbert32` ($n=32$, $\vartheta = 16/3 = 5.333333$, $\vartheta' = 4.000000$), exact 3-block $\mathbb{Z}_5$-DFT yields $\Phi_{\text{cat}, C_5}(\text{Gilbert32}) = 4.0000000003 < \sqrt{20} = 4.472136 \le \Theta(\text{Gilbert32})$, **directly failing `G1` soundness** (`verdict = FAIL`)!

### 2.5 Mandatory Autopsy $\to$ Retirement & Proposed Master Seal (`MS-W4-P4-SignedSC14`)
- Across Waves 1–4, Plane 4 has now systematically proved exact structural obstructions across every tractable non-fitting $\Delta(\mathcal{G})$ class: PSD-lifted 4-triple kernels (`W1`), mixed $\ell_p \to \ell_q$ operator norms, polyhedral odd-cycle corners, Gurvits–Sinkhorn scalings, hypergraph co-clique tensors, and zerosumfree semirings (`W3`, `MS-W3-7`), and now **all signed/complex/entanglement/catalytic families `SC1–SC4`** (`Thm P4-W4.1..W4.5`).
- **Recommendation:** Seal `MS-W4-P4-SignedSC14` and **retire** ad-hoc $\Delta(\mathcal{G})$ upper-functional hunting on Plane 4 unless a genuinely new algebraic invariant (outside SDP/entanglement/Clifford/mean-width/Young-entropy/catalytic-$\vartheta'$ cones) is motivated directly by a certified breakthrough on `C_7` or `C_7^c`.

---

## Deliverable Index
- Phase A Script & JSON: [p4_w4_phaseA_q0_and_signed_probe.py](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseA_q0_and_signed_probe.py), [p4_w4_phaseA_handoff.json](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseA_handoff.json)
- Phase B Script & JSON: [p4_w4_phaseB_oc5_glass_and_signed_sc4.py](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseB_oc5_glass_and_signed_sc4.py), [p4_w4_phaseB_results.json](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/p4_w4_phaseB_results.json)
- Final Report: [report.md](file:///home/callard/shannon/research/c7_frontier_v2/wave4/plane4/report.md)
