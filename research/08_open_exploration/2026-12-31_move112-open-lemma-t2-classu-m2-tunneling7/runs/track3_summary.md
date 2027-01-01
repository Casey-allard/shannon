# Move 112 Track 3 Summary (`S4` Lower / Structural — $d = 6$ Cyclic 7-Chain & Asymptotic Tunneling-Defect Mechanism)

**Status:** `PASS` ([`checks/check_track3_tunneling_7chain_s4.py`](../checks/check_track3_tunneling_7chain_s4.py) $\to$ [`data/track3_tunneling_7chain_s4.json`](../data/track3_tunneling_7chain_s4.json), single-threaded `-W error`, `allow_nan=False`, all §3.2 calibration controls passing).
**Full Writeup:** [`phase1_moves/TRACK3_TUNNELING_7CHAIN_S4.md`](../phase1_moves/TRACK3_TUNNELING_7CHAIN_S4.md).
**Corridor:** Unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

## Key Verified Findings

1. **`M112.T3.1` (`computer-assisted (exact arithmetic)` — 50-Orbit Shift-Chain Taxonomy & Weight-$\le 2$ Closure):**
   - Across all `50` canonical shifts $v \in \{0,1,2,3\}^5$ ($\max v_j \ge 2$) of $G_v = C_7^{\boxtimes 6} / \langle (1, v) \rangle$ (`2` wt-1, `5` wt-2, `43` wt-$\ge 3$ = `9` wt-3 + `14` wt-4 + `20` wt-5):
     - `2` weight-1 shifts give $\vartheta = \vartheta' = \vartheta_7^4 = 121.152193$, exact $\alpha = 108 \implies 7\alpha = 756 < 1198$.
     - All `5` weight-2 shifts obey $\alpha(G_{(a,b)}^{(2)}) \le 4$ (exact BnB across all `7` 2D quotients) $\implies \alpha(G_v) \le \lfloor \frac{7}{2}\lfloor \frac{7}{2}\lfloor \frac{7}{2}\cdot 4 \rfloor \rfloor \rfloor = 171 < 172 \implies 7\alpha(G_v) \le 1197 < 1198$ unconditionally (`(0,0,0,1,3)` and `(0,0,0,2,2)` also hit Schrijver $\vartheta' = 169.143549 \implies 7\alpha \le 1183 < 1198$).
     - `46` shifts (including all `43` wt-$\ge 3$ and `3` wt-2 shifts) hit $\vartheta = \vartheta_7^6/7 = 190.501711$, with certified zero-conflict witnesses `G_{(0,0,3,3,3)} = 150` (`1,050`, via $I_{10} \times I_{15}'$), `G_{(3,3,3,3,3)} = 133` (`931`), and `Q_{v,w} = 20` (`980`).
2. **`M112.T3.2` (`proved (written proof, independently reviewed)` — Non-Shift & Partial-Locking Bounds):**
   - Incidence-Parity Bound $|I_6| \le \frac{7}{2}\alpha_5 - \frac{1}{2}\#\{x : n_J(x)\text{ odd}\}$ drops $I_{367}+tv$ (`196` max overlap at `(0,1,6,2,0)`) to `945` (`1,036` after LNS, slices `[175,128,159,143,124,176,116]`).
   - `baseR5`/cavity-port 7-sheets yield $2a+c+b$ (`1,109` at $b=8$, requiring $b \ge 97$ at $a=c=367$).
   - Partial-Locking Rigidity $3\alpha_5 \le 1197 < 1198$ (`3*395 = 1185`) forces $2-\bar{q}_j(0) \ge 13/1198 = 0.010851$ and $\varepsilon_j \ge 13/(78\cdot 1198) = 0.0001391$ on all 6 axes for any $|I_6| \ge 1198$.
3. **`M112.T3.3` (`computer-assisted (exact arithmetic)` — Weak-Wall & Overlap-Choking Audit):**
   - Certified `d6_1109` has `100%` weak-wall ($k \le 1$) vortices (`20,430/20,430`), $F(1/2) = 1.587701$, $p_2 = 0.659899$, and step-2 overlap sum `12` on axes `0..4` (`399` on axis `5`, $\le 739.33$ cap), matching `I_33..I_367` (`100%`) and clean zeroing (`N_3=0, p_2=0, 0/0` vortices) across `C5_2..tree9`.
4. **`M112.T3.4` (`proved (written proof, independently reviewed)` — Asymptotic Lifting & Saturation Obstruction):**
   - Fixed-support shift families saturate at $\Theta(C_7)$; recursive cavity-port 7-sheet lifts $a_{d+1} = (3+\varepsilon_d)a_d$ saturate below Ocean whenever $\varepsilon_d < 0.258859$ (`baseR5` has $8/367 = 0.02180$); Odd-Cycle Overlap-Choking forces aperiodic seam shear above $3\alpha_{d-1}$.
5. **`M112.T3.5` (`numerical` — $d=6$ Search Landscape):**
   - `G_v` peaks at `150` (`1,050`), 2D quotients $Q_{v,w}$ at `20` (`980`), non-shift `I_367`-seeded LNS at `1,036`, and soft-core SA at target `1,198` from `d6_1109` hits `min_E = 313 > 0`.
   - *(Council tool note: two isolated Round 1 `agy` runs timed out with exit code `3` / `print_timeout` at `240s` and `360s`; all proofs and computations were verified independently.)*
