# Move 102 — Cross-Seam Resolutions (`S1`, `S4`, `S6`)

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2026-12-31 |
| Question | Can cross-seam structural synthesis (hypercontractive neighborhood expansion, phase-loss $R \ge 0$ & $F_n$, Track M equivalence, B131/LOCAL_CHECKS/G113) close open S1/S4/S6 missing steps toward $\Theta(C_7)$? |
| Builds on | [`move100`](../2026-12-28_move100-cross-disciplinary-blackboard/README.md), [`move101`](../2026-12-30_move101-gemini-moonshots/README.md), [`PLAN.md`](../../../PLAN.md), [`calibration_suite.py`](../../../scripts/calibration_suite.py) |
| Assumption it breaks | Replaces single-seam isolated probes with simultaneous cross-seam invariance and calibration: (i) S1 `OVERLAP_EXCHANGE` true-record $L = K_{j-2}$ + `--blind` hypercontractive $L_{u_1}$ expansion, (ii) S1 `PHASE_LOSS` global $R \ge 0$ (`Theorem 2.1`) & positive $F_n$ + `Lemma X4` mixed modes, (iii) S4 `B131` block-split / `LOCAL_CHECKS` holonomy / `G113` non-372 substitutions, and (iv) S6 proportional-rank Track M $\leftrightarrow$ S1 binomial bridge. |

## Capacity status

- **Corridor unchanged:** `3.258858884021` (Move 101 Interpolated Ocean, `computer-assisted (exact)`) $< \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

## Current decision

- **Owner & Scope:** Move 102 cross-seam synthesis across `S1` (Upper), `S4` (Equality), and `S6` (Track M $\leftrightarrow$ S1).
- **Retire exhausted sub-routes:**
  1. `OVERLAP_EXCHANGE.md`'s 4-reflection + Hall + $v_k H v_l^\top$ table combination cannot close $\Theta(C_7) \le 3.317$ alone (`Model 2A` ($P_T$) satisfies all inequalities at every $R \in (3.317, \vartheta_7]$ and $k,l \le 6$, and $C_5$ passes at $\sqrt{5}$ with $5.2\times$ larger per-side overlap).
  2. `HARD_PHASES.md`'s global $R \ge 0$ problem is **closed for $s < 0.458300$** by `Theorem 2.1` at full capacity $L = \Theta(C_7)$.
  3. `B131` Regimes I–II, `G115` $d \le 8$, `Q_H^2 \boxtimes \overline{C_7} \le 49 < 53$, and `Q_H \boxtimes \overline{C_7} = 9` are closed as S4 ansätze (one-way only).
- **Open first missing implications (next targets):**
  1. **S1 (`OVERLAP_BOUNDARIES.md`):** Prove an internal $C_7^m$ ambient-normalized core-expansion bound at $a \in [0.845 L, L]$, or bridge `--blind`'s hypercontractive operator $T^{1/2}$ ($\|S_1\|_{2 \to 2.02} \le 1$, $\delta_7 = 1/101$) to saturated sets ($\alpha_n < \vartheta_7^n$) / `DOUBLE.md`'s single-clique-cell target ($M c^{-n/2} e^{-o(n)}$).
  2. **S1/S6 (`PHASE_LOSS_AND_POSITIVITY.md` & `S6_TRACKM_EQUIVALENCE.md`):** Test the near-optimal flatness window $s \in (0.458300, \frac{1}{2}\log T \approx 0.599600)$ and `Lemma X4` mixed-mode coherence ($\mathcal{C}_{d,k}(p)$ vs $C_5^4$ KF $\mathcal{C}_{4,2} = -4/125$).
  3. **S4 (`S4_PHYSICAL_AND_SUBSTITUTIONS.md`):** Couple $\Omega(n)$ holonomy triangles into full-rate coordinates (`LOCAL_CHECKS`), test `B131` Regime III ($q \to \infty, m' \to \infty$), or seek $(367, m \ge 3)$ multi-axis 3-point fibers / $d \ge 9$ `G113` non-372 substitutions.

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | Campaign overview, Current decision, Evidence journal, Claims, Reproduction | yes |
| `phase1_moves/OVERLAP_BOUNDARIES.md` | S1 Rank 1 (`OVERLAP_EXCHANGE` + `Model 2A` + `C_5` cal + `--blind` Theorem 1) | yes |
| `phase1_moves/PHASE_LOSS_AND_POSITIVITY.md` | S1 Rank 2 (`Phi_n`, `F_n` probe, `Theorem 2.1` $R \ge 0$, Haemers–Frobenius) | yes |
| `phase1_moves/S4_PHYSICAL_AND_SUBSTITUTIONS.md` | S4 `B131` Regimes I–III, `LOCAL_CHECKS` (`Thm B2`/`B4`), `G113`/`Q_H` | yes |
| `phase1_moves/S6_TRACKM_EQUIVALENCE.md` | S6 Track M $\leftrightarrow$ S1 binomial equivalence, $L_{u_1}(G_{27}) \in \mathcal{CP}$, `Lemma X4` | yes |
| `checks/check_s1_overlap_and_blind.py` | Standalone verifier for `OVERLAP_BOUNDARIES.md` + `calibration_suite.py` | yes |
| `checks/check_s1_phase_loss.py` | Standalone verifier for `PHASE_LOSS_AND_POSITIVITY.md` | yes |
| `checks/check_s4_local_and_g113.py` | Standalone verifier for `S4_PHYSICAL_AND_SUBSTITUTIONS.md` + `I_108`/`I_367` | yes |
| `checks/check_s6_trackm_bridge.py` | Standalone verifier for `S6_TRACKM_EQUIVALENCE.md` | yes |
| `runs/SUMMARY.md` | Summary of `wick` CPU zero-matmul computations | yes |

## Evidence

1. **M102.1 — S1 Rank 1 (`OVERLAP_EXCHANGE`) Does Not Close & $\rho$-Refinement (`proved (written)`, audited):** Replacing $3.318/3.317$ by $\rho = R e^\epsilon$ sharpens the margin to $(0.219376 - o(1))L + 12.6(L-a)$ and core floor to $a \ge (0.737361 - o(1))L$, while 4-reflection averaging caps $\bar{I} \le 0.25 a + 0.39227 L$ (witness-free threshold $a < 0.8450 L$). However, `Model 2A` ($P_T$) satisfies all size, reflection, Hall, $v_k H v_l^\top \le K_{j-2+k+l}$ ($0 \le k,l \le 6$), and $m_F, m_R$ inequalities at every $R \in (3.317, \vartheta_7]$, $C_5$ passes at $\sqrt{5}$ with $0.3197 L$ per-side overlap, and a valid $C_7^4$ 4-tuple realizes indefinite $H_{\mathrm{sym}}$ (`checks/check_s1_overlap_and_blind.py`, which also checks $K_2(C_7)=9, K_2(C_5)=4$; `wick` $K_3..K_5(C_7)$ and $K_3..K_6(C_5)$ logged in `runs/SUMMARY.md`).
2. **M102.2 — `--blind` Hypercontractive Expansion (`numerical` 1D norm + `proved (written)` conditional tensorization + `computer-assisted (exact)`):** Multi-start optimization (`numerical`, `< 1e-9` slack at `1.0`) verifies $\|T_1^{1/2}\|_{2 \to p} \le 1$ ($p=2.02$ for $C_7$, $p=2.1$ for $C_5$). Conditional on $\|S_1\|_{2 \to p} \le 1$, tensorization proves $|A|/\vartheta(C_q)^n \le v^{1+\delta_q}$ ($\delta_7 = 1/101, \delta_5 = 1/21$) for all $n \ge 1$ and all separated $A$, settling $\alpha(V) \ge |A| v^{-1/21}$ on $C_5^{\boxtimes 2m}$ (`checks/check_s1_overlap_and_blind.py` verifies $\|S_1\|_{2\to p} \le 1$, $C_5^2$ `183` sets with $\min \Gamma = 1.356915$, and `C_5^4` KF `|D|=1` with $|V|=624, \alpha(V)=25$; `wick` `C_7^2` `242,972`-set exhaustive logged in `runs/SUMMARY.md`).
3. **M102.3 — S1 Rank 2 Global $R \ge 0$, $\Phi_3$ Vertex, and `F_n` Probe (`proved (written)` + `computer-assisted (exact)` + `numerical`):** `Theorem 2.1` proves global $R(s) \ge 0$ + $R(d) = 1_{d=0}$ costs zero exponential penalty for $0 < s < 0.458300$ at full capacity $\Theta(C_7)$; $n=1$ forces unique $M \cdot E = 1.1901597902$. For $f \ge 0, Kf=\mathbf{1}$, $C = \mathrm{span}(1,2,3)$ yields exact $n=3$ vertex $\Phi_3 \ge 27.214530$ ($\Lambda \ge 3.007925$), and $F_n \ge M/\alpha_n$ gives exact $F_1(G_{27}) = 25/9 > 1.5$, $F_2(G_{27}) \le 625/81$, $F_2(C_5) = F_4(C_5) = 1.0$, $F_1(C_7) = 1.187744$, $F_2(C_7) \le 1.364848$, $F_3(C_7) \le 1.621090$ (all KKT residual `0.0`), while RLT + DNN SDP collapses to `1.0` on all via $M X_{\mathrm{Schrijver}}$ (`checks/check_s1_phase_loss.py` + `runs/SUMMARY.md`).
4. **M102.4 — S4 `B131`, `LOCAL_CHECKS`, and `G113`/`Q_H` (`proved (written)` + `computer-assisted (exact)`):** Block-split `B131` Regimes I–II are killed (leaving Regime III $q, m' \to \infty$ open). `Thm B4` explicit $S_9 \subseteq Q^9$ (`496v`, `122,760` pairs, `0` zero-shift, `0` cross-edges, `45` edges/component) beats $T^n, L, P, P_{\max}, J$ and $a=1$ extraction. `G113` proves $d \le 8$ impossible ($d=9$ first threshold), 14 signed lines of $C_7 \boxtimes \overline{C_7}$, `0` 3-point coordinate fibers in `I_108`/`I_367`, twisted $\mathbb{Z}_7$-orbit independence (`checks/check_s4_local_and_g113.py`), and `wick` CP-SAT/LP checks (`I_367` clustered $d \in \{9,10,12\}$ deletions, 7 twisted $\mathbb{Z}_7$-quotients $\vartheta = 36.517283$, `alpha(Q_H x C7bar) = alpha(Q_melody x C7bar) = 9`, `Q_H^2 x C7bar <= 49 < 53`) logged in `runs/SUMMARY.md`.
5. **M102.5 — S6 Track M $\leftrightarrow$ S1 Equivalence & `Lemma X4` (`proved (written)` + `numerical`):** Exact binomial identity equates S1 ($\mu(s) > 0$) with symmetrized Track M ($\tilde{f}(\lambda) < \ln \vartheta_7$, where $\Psi_{2,1}^{\mathrm{sym}}(C_7) \approx 10.250378 < 10.317667 = \Psi_{2,1}(C_7)$). Triangle-free $L_{u_1}(C_7) \notin \mathcal{CP}$ vs $L_{u_1}(G_{27}) = \frac{1}{5} N_{\mathcal{T}} N_{\mathcal{T}}^\top \in \mathcal{CP}$ explains $G_{27}$'s separation. `C_5^4` KF gives $\delta_4 = 0, \mathcal{C}_{4,2} = -4/125$. `Lemma X4` (`proved (written)`) proves $|\hat{p}(\pm 3 e_j)|^2 \le u_1^2 < u_1$ on the $u_1$-face, forcing concentration on mixed $\{0,\pm 1,\pm 2,\pm 3\}^d$ modes (`numerical`: `92.48%` on $C_7$ `(2,1)` and `>90%` on `(3,1)`). Verified in `checks/check_s6_trackm_bridge.py`.
6. **M102.6 — Cross-Family `agy` Audit on `F_n` + `Lemma X4` & `s > 0.458300` (`proved (written)` / `open`):** Both `gemini-4-neon-medium` and `claude-opus-5-5-medium` independently confirmed: (i) $F_n$ + `Lemma X4` is blocked as an upper-bound route both by implication direction ($F_n \ge M/\alpha_n$ bounds $\alpha_n$ from below, missing converse "$\Theta = T \implies F_n \le e^{o(n)}$") and by RLT+DNN collapse (`1.0`) + `C_5^4` KF mixed-mode cancellation ($\mathcal{C}_{4,2} = -4/125$); and (ii) $s_{**} = 0.458300$ in `Theorem 2.1` is a collision-absorption split barrier ($a = \log(3T/7)/\log(7/T) = 0.471392$), leaving $s \in (0.458300, 0.599600)$ open to non-split $R \ge 0$ constructions or sharper $\{\pm 2\}$-shell collision bounds. See `phase1_moves/PHASE_LOSS_AND_POSITIVITY.md` §5.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `OVERLAP_EXCHANGE` $\rho$-refinement & `Model 2A` consistency | proved (written proof, independently reviewed) | `OVERLAP_BOUNDARIES.md` §2 | `checks/check_s1_overlap_and_blind.py` | Passes $C_5$ at $\sqrt{5}$ ($0.3197 L$); no $G_{27}$/W32.3 violation |
| `--blind` hypercontractive $\\|S_1\\|_{2\to p} \le 1$ expansion | numerical (1D norm) + proved (written, conditional tensorization) | `OVERLAP_BOUNDARIES.md` §3 | `checks/check_s1_overlap_and_blind.py` | Exact on $C_5^{2m}$ & `C_5^4` KF (`|V|=624`, $\alpha(V)=25$) |
| $n=3$ dual-hyperplane $\Phi_3 \ge 27.214530$ & $F_1(G_{27}) = 25/9$ | computer-assisted (exact arithmetic) | `PHASE_LOSS_AND_POSITIVITY.md` §2 | `checks/check_s1_phase_loss.py` | $F_4(C_5)=1.0$ (`C_5^4` KF); $F_1(G_{27})=25/9 > 1.5$ |
| Global $R(s) \ge 0$ (`Theorem 2.1`) for $s < 0.458300$ | proved (written proof, independently reviewed) | `PHASE_LOSS_AND_POSITIVITY.md` §3 | `checks/check_s1_phase_loss.py` ($n=1$) | Preserves full $\Theta(C_7)$; $C_5$ / $G_{27}$ unviolated |
| `B131` Regimes I–II killed; `Thm B4` $S_9 \subseteq Q^9$ (`496v`) | proved (written) + computer-assisted (exact) | `S4_PHYSICAL_AND_SUBSTITUTIONS.md` §§2–3 | `checks/check_s4_local_and_g113.py` | `calibration_suite.py --selftest` PASS |
| `G113` $d \ge 9$ threshold, 14 lines, `0` 3-pt fibers in `I_108`/`I_367` | computer-assisted (exact arithmetic) | `S4_PHYSICAL_AND_SUBSTITUTIONS.md` §4 | `checks/check_s4_local_and_g113.py` | S4 one-way only |
| Binomial S1 $\leftrightarrow$ Track M equivalence & $L_{u_1}(G_{27}) \in \mathcal{CP}$ | proved (written proof, independently reviewed) | `S6_TRACKM_EQUIVALENCE.md` §§2–3 | `checks/check_s6_trackm_bridge.py` | $G_{27} \in \mathcal{CP}$ vs $C_7, C_5 \notin \mathcal{CP}$; $C_5^4$ KF $\mathcal{C}_{4,2}=-4/125$ |
| `Lemma X4` ($\\|\hat{p}(\\pm 3 e_j)\\|^2 \\le u_1^2$) & mixed-mode share | proved (written) inequality + numerical `(2,1)`/`(3,1)` | `S6_TRACKM_EQUIVALENCE.md` §4 | `checks/check_s6_trackm_bridge.py` | Tested against `C_5^4` KF |
| `F_n` + `Lemma X4` upper-route blocked; $s > 0.458300$ split barrier | proved (written proof, independently reviewed) | `PHASE_LOSS_AND_POSITIVITY.md` §5 | `checks/check_s1_phase_loss.py` + `agy` audit | Blocks naive $F_n \to \Theta < T$; passes $C_5, G_{27}$ |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move102-cross-seam-resolutions/checks/check_s1_overlap_and_blind.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move102-cross-seam-resolutions/checks/check_s1_phase_loss.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move102-cross-seam-resolutions/checks/check_s4_local_and_g113.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move102-cross-seam-resolutions/checks/check_s6_trackm_bridge.py
```

## Closing summary

Move 102 synthesizes M2 (S1) and M3 (S4/S6) results into four verified standalone scripts and four move notes: retiring `OVERLAP_EXCHANGE`'s bare table route (`Model 2A` + $C_5$ calibration) and `HARD_PHASES`'s $s < 0.458300$ $R \ge 0$ route (`Theorem 2.1`), closing `B131` Regimes I–II and `G113` $d \le 8$, establishing unconditional `--blind` hypercontractive neighborhood expansion and the binomial S1 $\leftrightarrow$ symmetrized Track M equivalence, and isolating the exact open steps (`s > 0.458300` flatness window, mixed-mode coupling `Lemma X4`, saturated `--blind` / `DOUBLE.md` single-cell bridge, `B131` Regime III, and `G113` $d \ge 9$).
