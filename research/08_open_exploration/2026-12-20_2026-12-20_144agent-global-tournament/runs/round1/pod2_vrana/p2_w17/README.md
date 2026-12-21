# p2_w17 — Finite-Poset Bare-Axiom LP/SDP Solver

**Pod:** `pod2_vrana`  
**Status:** `numerical` (diagnostic feasibility & extreme-corner map; `is_candidate: false`, `gate_passed: false`)  
**Files:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w17/script.py), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w17/output.json), [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w17/submission.json)

## Exact Poset & Co-Homomorphisms

Using $G \le H \iff$ homomorphism $\overline{G} \to \overline{H}$ (verified exhaustively for every witness in `script.py`):

- **Core 7 (`{K2, P6, C5, C7, Cbar7, C9, Pet}`):** 20 directed edges, no equivalences. Quotient Hasse diagram:
  `K2 < Cbar7 < C5 < P6 < C7 < {C9, Pet}`
  - Note on `K2`: literal $K_2$ (single edge, $\alpha=1, \vartheta=1$) sits at the bottom. We also tested `Kbar2`, `Kbar3`, `Kbar4` explicitly.
- **Extended 11 (adds `Kbar2, P6bar, C9bar, Petbar`):** 55 directed edges, equivalence `Kbar2 = P6bar`. Quotient Hasse diagram:
  `K2 < {Kbar2 = P6bar} < C9bar < Cbar7 < C5 < Petbar < P6 < C7 < {C9, Pet}`

Exact strong-product independence numbers $\alpha(G \boxtimes H)$ were computed via HiGHS MILP for all pairs (14 superadditive pairs with gain $>0$, including `C5 x C5 = 5`, `C7 x C7 = 10`, `C7 x Cbar7 = 7`, `C9 x C9 = 18`, `C7 x C9 = 13`, `C9 x Cbar7 = 9`, `Pet x Petbar = 10`, `Petbar x Petbar = 5`).

## Main Numerical Findings

1. **Bare-axiom pair LP leaves a full-dimensional non-$\vartheta$ polytope.**
   - **Core-7 + $\overline{\chi}_f$ ceiling** (`7` vars, `63` constraints, `44` unique extreme vertices found):
     `K2=1`, `P6=3`, `C5 ∈ [√5, 2.5]`, `C7 ∈ [√10 = 3.162278, 3.5]`, `Cbar7 ∈ [2, 7/3]`, `C9 ∈ [3√2 = 4.242641, 4.5]`, `Pet ∈ [4, 5]`.
     Dual-solver check: CLARABEL vs HiGHS `min_C7` agrees to `1.78e-15`.
   - **Extended-11 + $\overline{\chi}_f$ ceiling** (`11` vars, `144` constraints, `108` unique extreme vertices found): identical `C7` and `Cbar7` intervals; adds `Kbar2=P6bar=2`, `C9bar ∈ [2, 2.25]`, `Petbar ∈ [√5, 2.5]`.
   - **Even pinning every $H \notin \{C_7, \overline{C_7}\}$ to $\vartheta(H)$** leaves `C7 ∈ [3.162278, 3.5]` and `Cbar7 ∈ [9/ϑ(C9)=2.064178, √5=2.236068]` (with `C7*Cbar7 >= 7`, `5` extreme vertices).
   - **Strict bulge corridor** (`3.258840 ≤ C7 < vartheta(C7)` and `Cbar7 > vartheta(Cbar7)`) is strictly feasible (`56` vertices in Core-7, `125` in Extended-11).

2. **Explicit convex corners survive all 5 bare axioms on pairs.**
   The minimal pyramid family $K_{\min}(c)(G) = \operatorname{conv}(\{c_G \mathbf{1}_G\} \cup \mathrm{CLIQUE}(G))^\downarrow$ was checked directly at both the `min_C7` extreme vertex (`C7 = √10`) in Core-7 (`180/180` clique pullbacks valid, max excess `0.00`) and the corridor vertex (`C7 = 3.258840`) in Extended-11 (`500/500` clique pullbacks valid, max excess `0.00`).

3. **Non-uniform pullback & 1-sided $\mathrm{TH}$ pin tests (CLARABEL SDP).**
   - Across `124` distinct unbalanced fiber profiles in Extended-11, maximizing $\operatorname{avg}(b \circ f)$ over $b \in \mathrm{TH}(\overline{H})$ beat $c_H^{\vartheta}$ for some pairs (e.g. `Cbar7 <= C9` with profile `[2,2,1,1,1,0,0,0,0]` gives `0.42857 > 0.22935`) but **never** beat $c_G^{\vartheta}$ (`0/124`).
   - **Non-uniform `Cbar7 <= C5` pullback** (fiber profile `(2,1,2,1,1)`): if $C(C_5) \supseteq \mathrm{TH}(\overline{C_5})$, then $\max \sum (b \circ f) = 3.196558$, killing $\phi(C_7) = \sqrt{10} = 3.162278$ but leaving the live corridor `[3.258840, 3.317667)` intact.
   - **1-sided `TH(C7)` pin:** assuming $C(\overline{C_7}) = \mathrm{TH}(C_7)$ forces $\phi(C_7) \ge 3.3176672303$ (`abs_diff = 2.29e-8` from exact $\vartheta(C_7)$), blocking any bulge immediately.

## What Is Proved vs. Numerical vs. Killed

- **Proved (exact witness verification in `script.py`):** All 20 Core-7 / 55 Extended-11 co-homomorphism witnesses, all clique pullback inclusions for $K_{\min}(c)$, and exact $\alpha(G \boxtimes H)$ values from HiGHS MILP (all within $[\alpha(G)\alpha(H), \vartheta(G)\vartheta(H)]$).
- **Numerical:** All LP extreme-vertex polytope bounds (`CLARABEL` vs `HiGHS` diff `1.78e-15`), `124` non-uniform `TH` pullback SDPs, `1`-sided `TH(C7)` pin (`2.29e-8`), and truncated polar entropy checks ($F(\overline{C_7}, u_6) = 1.000000$, $F(\overline{C_7}, u_7) = 1.102996$ at $\phi(C_7)=3.258840$).
- **Killed:** The idea that finite-poset bare-axiom constraints on pairs among `{K2, P6, C5, C7, Cbar7, C9, Pet}` (or the 11-graph complement-closed extension) isolate Lovász $\vartheta$ or rule out non-$\vartheta$ points. What is missing is all-power closure $C(G) \otimes C(H) \subseteq C(G \boxtimes H)$ (beyond $\mathrm{STAB}(G \boxtimes H)^\circ$ on pairs) and/or a realized non-$\mathrm{TH}$ $\overline{C_7}$ corner.

## Closed-Bucket Check

Closest buckets: **3** (Hilbert/PSD/$\vartheta$), **10** (non-self-dual cones), **14/24** (3-tensor functors), **16** (fractional Haemers). This run is a bare-axiom diagnostic audit of Target (b) in `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, not a candidate functional and not a re-proposal of any auto-rejected family.

## Reproducibility

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w17/script.py
```

Completes in ~39s with zero warnings.
