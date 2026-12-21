# p4_w15 — `d=8` Cross-Product Augmentation & Exact Conflict Auditor

## Summary
Strictly isolated round-1 exploration of heterogeneous factor-product gluing (`1+7`, `2+6`, `3+5`, `4+4`), nonlinear coordinate permutations, quotient-graph lifting from staged `d=4..7` records, and dual exact zero-conflict auditing on $C_7^{\boxtimes 8}$ (`|V| = 7^8 = 5,764,801`).

- **Not an upper-bound candidate** (`is_candidate: false`, `gate_passed: false`): does not produce a Species 2 multiplicative functional or Species 1 all-$7^d$-coordinate margin beating $(3/7)^d$. Does not touch the certified corridor $3.258840066218353 \le \Theta(C_7) \le 3.3176672073940954$.
- **Closest closed buckets:** Buckets **1** (nonnegative packing) and **19** ($2^d$-clique hole-counting, used strictly as an exact independent-set verifier). Not inside any auto-rejected upper-bound family (Lasserre/Terwilliger SDP, $\ell_2$/Hilbert norm, Haemers rank, degree-2 RLT/Shor LP, scalar 3-tensor functor).

## Key Results

### 1. Proved (Written Proof) + Computer-Verified
- **Cross-Factor Shear Null Result:** For any independent sets $A \subseteq C_7^{\boxtimes d_1}$, $B \subseteq C_7^{\boxtimes d_2}$ and **any** map $g : \mathbb{Z}_7^{d_1} \to \mathbb{Z}_7^{d_2}$, the shear $\Phi_g(x, y) = (x, y + g(x)) \bmod 7$ is a bijection mapping $A \times B$ onto a zero-conflict independent set of exact size $|A||B|$ (distinct $x \ne x'$ already satisfy Lee distance $\ge 2$ in the first factor; equal $x = x'$ applies a constant torus translation to $B$). Verified across all 4 splits (`1+7: 11,058`, `2+6: 11,090`, `3+5: 12,111`, `4+4: 11,664`) for both quadratic and cubic S-box shears (`0` conflicts, `0` free vertices, `0` gain).
- **`P_4`-Tail $I'$ Theorem on $C_7^{\boxtimes k} \boxtimes G_8$:** Extracting the 8-piece 5D quotient graph $G_8$ (710 vertices, weights `[327, 315, 32, 20, 5, 5, 3, 3]`) from staged `d=7 (3,686)` reveals isolated $P_2(32)$ and an induced path $P_5(5) - P_4(5) - P_7(3) - P_6(3)$ with $N(P_0) \cap \{P_4..P_7\} = \emptyset$, $N(P_1) \cap \{P_3, P_5, P_7\} = \emptyset$, and $N(P_3) \cap \{P_4, P_6\} = \emptyset$. Therefore, for **any** valid $(S_0, S_1, S_2) \subseteq \mathbb{Z}_7^k$ ($S_0 \perp S_1, S_0 \perp S_2$) and **any** independent set $I' \subseteq \mathbb{Z}_7^k \setminus (N[S_1] \cap N[S_2])$, assigning
  - $P_5, P_6 \leftarrow I' \setminus (N[S_1] \cup N[S_2])$,
  - $P_4, P_6 \leftarrow I' \cap (N[S_2] \setminus N[S_1])$,
  - $P_5, P_7 \leftarrow I' \cap (N[S_1] \setminus N[S_2])$,
  - $P_2 \leftarrow I_\alpha$ (a maximum independent set of $C_7^{\boxtimes k}$),
  yields a conflict-free independent set of $C_7^{\boxtimes (k+5)}$ of exact size:
  $$327|S_0| + 315|S_1| + 20|S_2| + 8|I'| + 32|I_\alpha|.$$

### 2. Computer-Assisted (Exact Arithmetic)
- **Staged factor & pure-product audits (all `zero_conflict = true`, `maximal = true`):**
  - Factors: `d=1: 3`, `d=2: 10`, `d=3: 33`, `d=4: 108`, `d=5: 367`, `d=6: 1,109`, `d=7: 3,670`, `d=7: 3,686`.
  - Pure `d=8` products: `1+7 (from 3670): 11,010`, `1+7 (from 3686): 11,058`, `2+6: 11,090`, `3+5: 12,111`, `4+4: 11,664`.
- **Pigeonhole projection deficits to beat verified `d=8` record `12,143` (Map §6 E3):**
  - `1+7`: needs $\pi_7 \ge 4,048$ (deficit `362` vs staged `3,686`).
  - `2+6`: needs $\pi_6 \ge 1,215$ (deficit `106` vs staged `1,109`; `97` vs Map §6 E3 record `1,118`).
  - `3+5`: needs $\pi_5 \ge 368$ (deficit `1` vs staged `367`).
  - `4+4`: needs $\pi_4 \ge 109$ under C++-verified $\alpha(C_7^{\boxtimes 4}) \le 112$ (deficit `1` vs staged `108`; under Lean-certified $\le 114$, $\pi_4 \ge 107$).
- **`G_8` Calibrations (exact):** `alpha(G_8) = 367`, `alpha_f(G_8) = 371.0`, `C_7^1 × G_8 = 1,109`, `d=7 (3,686)` `P_4`-tail formula `327·8 + 315·2 + 20·2 + 8·10 + 32·10 = 3,686` (fiber sum `3,686`).
- **Explicit `d=8` `M = 12,127` Witness ([witness_d8_p4tail_12127.txt](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w15/witness_d8_p4tail_12127.txt)):**
  - `seed_index = 10`, `shift_dir = [0, 1, 0]`, `|S0| = 3`, `|S1| = |S2| = 30`, `|Z_7^3 \ (N[S1] ∩ N[S2])| = 13`, exact `alpha_free = 5` (`diff = +2`, gain `+16` over `33·367 = 12,111`).
  - Layer counts: `P0(327)=3, P1(315)=30, P2(32)=33, P3(20)=30, P4(5)=2, P5(5)=3, P6(3)=2, P7(3)=3`.
  - Distinct 5D projections: `710` (all of `G_8`); distinct 3D projections: `68`; $12127^{1/8} \approx 3.239434269$.
  - **Gap below verified world record `12,143`:** `-16`. *(Independently supplies explicit coordinates matching the `M=12,127` size noted as missing coordinates in Map §6 E3.)*
  - Also constructs `M = 12,119` (`+8`, `|S0|=1, |S1|=|S2|=32, |I'|=2`, `seed=0, shift=[0,0,1]`).
  - **Dual independent exact verification (after disk reload):**
    - **Auditor A** ($2^8$-clique multiplicity tensor + closed-nhd dilation over all `5,764,801` vertices): `unique = 12,127`, `duplicates = 0`, `max_2powd_clique_occ = 1`, `bad_2powd_cliques = 0`, `zero_conflict = true`, `free_vertices_in_Z7d = 0`, `maximal = true` (`0.0548s`).
    - **Auditor B** (zero-shared-code blocked pairwise Lee-distance check over all `73,526,001` pairs): `duplicate_pairs = 0`, `conflict_edges = 0`, `zero_conflict = true` (`0.6581s`).

### 3. Numerical
- Weighted Lovász theta (CLARABEL): `theta_w(G_8) = 367.564591`, giving `theta(C_7)^3 * theta_w(G_8) = 13,422.4603`.

### 4. Killed / Refuted
- **Global nonlinear coordinate permutation gluing (`global_quad_shear`):** Breaks Lee-distance symmetry on all 4 splits, producing `58,011` (`1+7`), `89,754` (`2+6`), `84,297` (`3+5`), and `77,464` (`4+4`) conflicts; greedy MIS repair + exact $\mathbb{Z}_7^8$ free-vertex augmentation collapses maximal sizes to `6,768`, `6,740`, `6,797`, and `6,944`.
- **Two-sheet nonlinearly permuted copies (`B` vs `Phi(B)`):** Heavy overlap/cross-edges across all 4 splits for `sbox_pow5`, `sbox_inv`, and `quad_shear` (e.g., `d=7 (3,686)`: `31,437–42,400` cross-edges; `d=6 (1,109)`: `6,762–7,989`).
- **Cross-factor shears `(x,y) -> (x, y+g(x)) mod 7` as an augmentation route:** Strictly zero gain (proved exact).
- **Beating `12,143` via single-shift `S_2 = S_1 + d` `P_4`-tail on `G_8`:** Not achieved in this search (all single-root unit-shift gains capped at `+16` → `12,127`, `-16` below `12,143`).

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w15/script.py
```
Runtime: `13.846s`. Files written: `script.py`, `output.json`, `witness_d8_p4tail_12127.txt`, `submission.json`, `README.md`.
