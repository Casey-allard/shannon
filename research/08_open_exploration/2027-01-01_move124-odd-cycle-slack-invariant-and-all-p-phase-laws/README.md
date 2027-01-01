# Move 124 — Odd-Cycle Compatibility Slack Invariant $\sigma_{\mathrm{odd}}(G)$ & All-$p$ Phase Laws

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Compute exact odd-cycle compatibility slack $\sigma_{\mathrm{odd}}(G)$ and all-$p$ phase laws $\alpha(G \boxtimes C_p)$ across odd cycles, circular cliques, $C_5^{\boxtimes 2}$, $C_5 \boxtimes C_7$, $C_7^{\boxtimes 2}$, $C_5 \boxtimes E_{11/4}$, $C_5 \boxtimes E_{10/3}$, and $G_{27} / \overline{G_{27}}$ |
| Builds on | [`move123`](../2027-01-01_move123-quadratic-bridge-and-odd-cycle-d3-synergy/README.md) |
| Assumption it breaks | Replaces isolated finite-$p$ `3`-factor MILP checks with a single exact compatibility-graph invariant $\sigma_{\mathrm{odd}}(G)$ and middle-layer odd-girth criterion proving all-$p$ ($p \to \infty$) phase laws and exposing delayed large-$p$ jumps (`p = 13`, `p = 21`) invisible at `p <= 11`. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 124 results ([`REPORT_M124_ODD_CYCLE_SLACK.md`](REPORT_M124_ODD_CYCLE_SLACK.md)):**
  - **Theorem 124.1 (`proved (written)`):** Exact duality $\alpha(G \boxtimes C_p) = (p\alpha(G) - \sigma_p(G))/2$, parity law, middle-layer odd-girth criterion ($\sigma_{\mathrm{odd}} = 0 \iff \alpha$ even and $\mathcal{M}(G)$ non-bipartite), stabilization lemma, and exact baseline across `C_5..C_{13}`, `E_{10/3}, E_{11/4}, E_{11/3}, E_{17/4}`, and `P_{13}, P_{17}` (all $\sigma_{\mathrm{odd}} \in \{0, 1\}$).
  - **Theorem 124.2 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Infinite-family zero-synergy rigidity beating $\lfloor\vartheta\rfloor$ forever:
    - **`C_5^2`:** `sigma_odd = 5` $\implies \alpha(C_5^{\boxtimes 2} \boxtimes C_p) = 5(p-1)/2$ **for all odd $p \ge 3$** (exact 2-layer Dijkstra + `17`-orbit DP `p=3..21`).
    - **Triangle-unique $\alpha = 3$ (`K_3 □ K_3`-bar, $\overline{G_{27}}$):** zero-computer 7-line proof `sigma_odd = 3` $\implies \alpha(G \boxtimes C_p) = 3(p-1)/2$ **for all odd $p \ge 3$**.
    - **`G_{27}` (`SRG(27,10,1,5)`):** `sigma_odd = 4` $\implies \alpha(G_{27} \boxtimes C_p) = 3p - 2$ **for all odd $p \ge 5$** (exhaustive `244`-source `slack <= 2` proof + verified `13`-IS in $G_{27} \boxtimes C_5$).
  - **Theorem 124.3 (`computer-assisted (exact arithmetic)`):** Complete all-$p$ phase laws & delayed transitions:
    - **`C_5 ⊠ C_7`:** `p=3: 7` · `p=5: 15` (slack `5`, Thm 124.2(a)) · `p∈{7,9,11}: (7p-3)/2` (`23, 30, 37`) · **`p≥13: (7p-1)/2` (`45, ...`, exhaustive `420` `w1` edges)**.
    - **`C_7 ⊠ C_7`:** `p=3: 10` · `p∈{5,7}: 5p-2` (`23, 33`) · **`p∈{9..19}: 5p-1` (`44..94`)** · **`p≥21: 5p` (`105, ...`, exhaustive odd girth of $\mathcal{M}(C_7^{\boxtimes 2})$)**.
    - **`C_5 ⊠ E_{11/4}`:** `σ_odd = 1`, **`p≥9: (5p-1)/2` (`22, ...`)**. **`C_5 ⊠ E_{10/3}`:** `σ_odd = 0`, **`p≥5: 3p` (`15, ...`)**.
  - **Proposition 124.4 (`scope boundary`):** Normalized length-7 slack $\sigma_7(C_7^{\boxtimes d})/\alpha_d = [1.000, 0.333, 0.400, 0.455, 0.204]$ oscillates across $7 - 2\vartheta(C_7) = 0.364666$; $\sigma_{\mathrm{odd}}(G)$ captures an $O(1)$ parity defect, not a multiplicative rate gap on $\Theta(C_7)$.
- **Next step (`Move 125`):** Test whether the $\mathbb{Z}_7^2$ middle-layer odd-girth/holonomy structure (`6` non-bipartite components `[2352,2352,1225,1225,245,245]` of $\mathcal{M}(C_7^{\boxtimes 2})$, odd girth `21`) generalizes to $C_7^{\boxtimes 2} \boxtimes C_p$ for `p = 21` and higher odd products (e.g., `C_7 ⊠ C_9`, `C_7 ⊠ C_{11}`, `C_5 ⊠ C_9`, `C_5^2 ⊠ C_7` vs `C_5 ⊠ C_7^2`), and probe whether **growing-dimension** compatibility slack $\sigma_p(G^{\boxtimes d})$ or product-layer odd girth gives a rate-level obstruction beyond fixed-$G$ $O(1)$ defects.

### Independent question

Do all $C_p \boxtimes C_q$ ($p, q$ odd) and $C_7^{\boxtimes 2} \boxtimes C_p$ delayed transitions obey a closed arithmetic formula in $(p, q)$ (notice `C_7^2` hits `σ_odd = 0` at `p = 21 = 3·7`, `C_5 x C_7` jumps at `p = 13`), and why does replacing $C_7$ by $E_{10/3}$ collapse the threshold from `p = 13` (slack `1`) to `p = 5` (slack `0`)?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M124_ODD_CYCLE_SLACK.md` | Written proofs of Theorems 124.1–124.3, Proposition 124.4, and all verified tables | yes |
| `checks/check_track1_sigma_odd_atlas.py` | Track 1 standalone verifier (`PASS`, `exit 0` under `-W error`, `6.59s`) | yes |
| `checks/check_track2_c5c7_c7sq_phase_diagrams.py` | Track 2 standalone verifier (`PASS`, `exit 0` under `-W error`, `4.73s`) | yes |

## Evidence

1. **Track 1 (`check_track1_sigma_odd_atlas.py`, `PASS`, `6.59s`):** Verified exact $(\sigma_{\mathrm{odd}}, p_0)$ and stabilization edges on all `11` baseline graphs (`C_5..C_{13}, E_{10/3}, E_{11/4}, E_{11/3}, E_{17/4}, P_{13}, P_{17}`); proved `sigma_odd(C_5^2) = 5` (all `1,411` ISs + `17`-orbit DP `p=3..21` + slack-0 census `100 K_2, 25 P_3, 1 K_{1,10}`); proved triangle-unique `sigma_odd = 3` on `K_3 □ K_3`-bar and $\overline{G_{27}}$ (DP `p=3..15`); proved `sigma_odd(G_{27}) = 4` (exhaustive `244`-source `slack <= 2` check + verified `13`-IS `[2,4,1,4,2]` in $G_{27} \boxtimes C_5$).
2. **Track 2 (`check_track2_c5c7_c7sq_phase_diagrams.py`, `PASS`, `4.73s`):** Verified exact all-$p$ phase laws for `C_5 ⊠ C_7` (`p=13 -> 45`-IS exhaustive over `420` `w1` edges; `p=5 -> 15`; `p=7 -> 23` stabilized to `30, 37`), `C_7 ⊠ C_7` (`p=21 -> 105`-IS exhaustive odd girth of $\mathcal{M}(C_7^{\boxtimes 2})$; `p=9 -> 44`-IS; zero bit-0 Case A at `p<=7`; `p=5 -> 23` stabilized to `33`), `C_5 ⊠ E_{11/4}` (`p=9 -> 22`-IS exhaustive), `C_5 ⊠ E_{10/3}` (`p=5 -> 15`-IS exhaustive), and `sigma_7(C_7^{\boxtimes d})/\alpha_d` table.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M124.1` (Theorem 124.1: Exact Duality, Parity, Middle-Layer Odd Girth & Stabilization)** | `proved (written)` | `REPORT_M124_ODD_CYCLE_SLACK.md` §1 | `check_track1_sigma_odd_atlas.py` §1 | `C_5..C_{13}, E_{10/3}, E_{11/4}, E_{11/3}, E_{17/4}, P_{13}, P_{17}` |
| **`M124.2` (Theorem 124.2: Zero-Synergy Rigidity of `C_5^2`, Triangle-Unique $\alpha=3$, & `G_{27}`)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M124_ODD_CYCLE_SLACK.md` §2 | `check_track1_sigma_odd_atlas.py` §§2–4 | `C_5^2`, `K_3 □ K_3`-bar, $\overline{G_{27}}$, $G_{27}$ |
| **`M124.3` (Theorem 124.3: All-$p$ Phase Diagrams for `C_5⊠C_7`, `C_7^2`, `C_5⊠E_{11/4}`, `C_5⊠E_{10/3}`)** | `computer-assisted (exact arithmetic)` | `REPORT_M124_ODD_CYCLE_SLACK.md` §3 | `check_track2_c5c7_c7sq_phase_diagrams.py` Parts A–C | `C_5⊠C_7, C_7^2, C_5⊠E_{11/4}, C_5⊠E_{10/3}` |
| **`M124.4` (Proposition 124.4: Fixed-Length-7 Slack Diagnostic & Honest Scope Boundary)** | `computer-assisted (exact arithmetic)` | `REPORT_M124_ODD_CYCLE_SLACK.md` §4 | `check_track2_c5c7_c7sq_phase_diagrams.py` Part D | `C_7^0..C_7^4` |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/checks/check_track1_sigma_odd_atlas.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/checks/check_track2_c5c7_c7sq_phase_diagrams.py
```

## Closing summary

*(Closed 2027-01-01 — superseded by [`move125`](../2027-01-01_move125-complete-c5-cp-cq-and-quadratic-epq-uniqueness/README.md), which completed $\alpha(C_5 \boxtimes C_p \boxtimes C_q)$ for all odd $p, q \ge 3$ and extended slack rigidity to $E_{(q^2+1)/q}^{\boxtimes 2}$.)*
