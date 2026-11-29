# HANDOFF — Shannon capacity of C7 in Lean 4

## Goal and strategy
Determine $\Theta(C_7)$, or tighten its lower and upper bounds, in Lean `v4.32.2` with Mathlib `v4.32.2`. $\Theta(C_7)$ remains an open problem. The repository uses pure-kernel proofs only: zero `sorry`, zero `native_decide`, zero `partial`, and axioms strictly within `{propext, Classical.choice, Quot.sound}`.

## Proven (`ShannonC7/Main.lean`)
- **Core:** Fekete limit (`c7_shannonCapacity_tendsto`), and $\Theta(C_7)$ on `ZMod 7` equals $\Theta$ on `SimpleGraph.cycleGraph 7`.
- **Certified `C7` sandwich (`c7_shannonCapacity_sandwich`):**
  - Lower (`W2BLower.lean`, `W2BJ10Data.lean`, `W2BJ15Data.lean`, `shannon_capacity_c7_lower_w2b`, `d = 660`, `J₁₀^{W2B} + J₁₅^{W2B}`): `3258838151461088 / 10^15 = 3.258838151461088 ≤ Θ(C₇)` (339-digit witness `m660Card_w2b`), strictly surpassing `ParityPeakLower` (`3.258838085571675`, `d=660`), `TandonLower` (`3.258835618853760`, `d=620`), `PortfolioLower` (`3.258827798879807`, `d=220`), `FrontierLower` (`3.258822357711717`, `d=220`), BPZ v2 (`3.258827985920007`), Tandon (`3.258832620353266`), and external bundle `M_660` (`3.258838060196527`).
  - Upper (`LovaszC7.lean`, `CubicBounds.lean`): `Θ(C₇) ≤ ϑ(C₇) < 3317667207395 / 10^12`; `t³+7t²−49t+49=0`; Galois unattainability (`c7_lovasz_unattainable`).
- **Exact & finite-power bounds:**
  - $\alpha(C_7)=3$, $\alpha(C_7^2)=10$, $\alpha(C_7^3)=33$ (`alpha_c7_pow3`, `AlphaC7Cube.lean`).
  - $108 \le \alpha(C_7^4) \le 114$ (`c7_pow4_sandwich`, `alpha_c7_pow4_le_114` in `AlphaC7Quad.lean`).
  - $367 \le \alpha(C_7^5) \le 399$ (`c7_pow5_sandwich`, `alpha_c7_pow5_le_399` in `AlphaC7Quad.lean`).
  - $\alpha(C_7^6) \ge 1{,}109$ (`alpha_c7_pow6_ge_1109`, `c7_pow6_lower` in `Pow6Lower.lean`).
- **Complement $\overline{C_7}$ (`ComplementLower.lean`):**
  - $\alpha(\overline{C_7}^5) \ge 35$ (`alpha_c7_compl_pow5_ge_35`, `c7_compl_lower_35`).
  - At `d=140`, `c7_compl_lower_frontier` proves `2036581869953041 / 10^15 ≤ Θ(C₇ᶜ)`, strictly beating Bohman–Holzman $17^{1/4}$ (`c7_compl_lower_gt_bh`, `c7_compl_sandwich`, `c7_compl_sandwich_gt_bh`).
- **Structural & obstruction theorems (`StructuralBounds.lean`, 107 declarations):**
  - Exact odd-cycle squares $\alpha(C_{2k+1}^{\boxtimes 2}) = k^2 + \lfloor k/2 \rfloor = \lfloor k(2k+1)/2 \rfloor$ (`oddCycle_pow2_indepNum`), fractional clique covers ($7/2$, $7/3$), $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$, $\mathbb{Q}(\cos(\pi/7))$ identities, $2^d$-torus box packing & Rosenfeld blowups, `Gilbert32` Schrijver failure ($\vartheta'=4 < \sqrt{20}$), `Haemers27`/`Schlafli27` Gate G3 ($7\cdot 3 = 21 < 27$), and Bukh–Cox fractional Haemers ($\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 > \vartheta(C_7)$).

## Open / honest barriers
- $\Theta(C_7)$ itself and $\Theta(C_7) < \vartheta(C_7)$ remain open (`OpenQuestion_StrictGap`, `OpenQuestion_ExactValue`).
- In the pure Lean 4 kernel, $\alpha(C_7^4) \le 113$ and $\le 112$ remain open (`AlphaC7Quad.lean` certifies $\le 114$ and $\alpha(C_7^5) \le 399$). Unformalized C++17 `n113_solver.cpp` (`2,032/2,032` checkpoints, `total_unresolved = 0`) computationally refutes $N=113$ (`α(C₇^⊠4) ≤ 112`, `α(C₇^⊠5) ≤ 392`), outside Lean 4.
- Across `49` Track B / Wave 2 `W2-D` obstruction-gated evaluations (`35` M6/M7 + `14` Wave 2 `W2-D`; Barriers `B1–B15`), `0` breakthroughs `< \vartheta(C_7)` occurred; `consult_geodesic` closed Ihara-zeta / `SPD(n)` geodesic shortcuts; all Wave 2 (`W2-A..D`) unformalized explorations (`Γ_fine` `3.2604062`, `W2-D` `3.266129`) and dead ends are documented in `notes/RESEARCH_BREAKTHROUGHS.md`.
- M1 5D/10D dead ends (`M1_SEARCH_NOTES.md`) and complement $d=4..7$ open leads ($\alpha(\overline{C_7}^4) \in \{17,18\}$, $\alpha(\overline{C_7}^5) \ge 35$, `36..41` open; $d=6 \ge 70$, $d=7 \ge 140$).

## Verification commands
```bash
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build
python3 -B search/lower/verify_witness.py --witness search/lower/witnesses/frontier_c7_d220_partgadget.json --verify-lean ShannonC7/FrontierLower.lean
python3 -B search/lower/verify_m1_tandon.py
```

See `RESULTS.md`, `PROJECT.md`, and `notes/progress.md` for full details.
