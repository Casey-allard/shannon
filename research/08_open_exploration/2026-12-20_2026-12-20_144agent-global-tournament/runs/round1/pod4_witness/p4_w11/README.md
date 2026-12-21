# p4_w11 — d=8 keyed/twisted product lifts (108×108 & 33×367)

## Scope & Obstruction-Map Attestation
- **Task:** Construct and verify `d=8` independent sets in $C_7^{\boxtimes 8}$ ($7^8 = 5{,}764{,}801$ vertices) by applying nonlinear keying/twisting and cross-slicing to `108 × 108` (`11,664`) and `33 × 367` (`12,111`), benchmarking against `Pow8Lower = 12,119` (repo context: `ShannonC7/Stage21Records.lean` also certifies `alpha_c7_pow8_ge_12143`).
- **Inputs (read-only):**
  - `d=3 (33)`: `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt` (`uncovered = 0/343`)
  - `d=4 (108)`: `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` (`uncovered = 0/2,401`)
  - `d=5 (367)`: `research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json` (`uncovered = 0/16,807`)
- **Candidate / Closed Buckets:** `is_candidate = false`, `gate_passed = false`. This is a finite primal witness construction in $C_7^{\boxtimes 8}$, not a Species 2 upper-bound functional or a Species 1 asymptotic lower-bound margin certificate. Closest diagnostic buckets in `MASTER_OBSTRUCTION_MAP_2026-12-20.md` are **18** (multi-mode Bohr structure of record codes) and **19** ($2^d$-cube packing rigidity).

## Exact Zero-Conflict Verification
Every `d=8` construction in [script.py](script.py) is verified by two independent exact checks (recorded in [output.json](output.json)):
1. **Exact $2^8$-cube disjointness** on $\mathbb{Z}_7^8$ (`uint8[5,764,801]`): $u \simeq v$ in $C_7^{\boxtimes 8}$ iff $(u + \{0,1\}^8) \cap (v + \{0,1\}^8) \ne \emptyset \pmod 7$. Checks uniqueness and zero conflicts simultaneously (`0.13–0.35s` each).
2. **Independent chunked pairwise Lee-distance check** over all $\binom{n}{2}$ pairs (plus base-7 uniqueness check, `1.42–1.90s` each).

## Summary of Results

| Construction | Dimension | Size | Rate $M^{1/d}$ | vs Base | vs `Pow8Lower` (`12,119`) | Uncovered | Verification |
|---|---:|---:|---:|---:|---:|---:|---|
| Plain `108 × 108` | 8 | `11,664` | `3.2237097955` | `0` | `-455` | `0 / 5,764,801` | Exact (dual) |
| Nonlinear fiber-twisted `108 × 108` | 8 | `11,664` | `3.2237097955` | `0` | `-455` | `0 / 5,764,801` | Exact (dual) |
| Venn $O\sqcup H$ $C_5$-hom `108 × 108` | 8 | `11,664` | `3.2237097955` | `0` | `-455` | — | Exact (dual) |
| Plain `33 × 367` | 8 | `12,111` | `3.2388997092` | `0` | `-8` | `0 / 5,764,801` | Exact (dual) |
| Nonlinear fiber-twisted `33 × 367` | 8 | `12,111` | `3.2388997092` | `0` | `-8` | `0 / 5,764,801` | Exact (dual) |
| **Venn $O\sqcup H$ $C_5$-hom `33 × 367`** | **8** | **`12,112`** | **`3.2389331373`** | **`+1`** | **`-7`** | **`0 / 5,764,801`** | **Exact (dual)** |
| Bonus Venn $O\sqcup H$ $C_5$-hom `33 × 108` | 7 | `3,565` | — | `+1` (vs `3,564`) | — | — | Exact pairwise |

For reference: `Pow8Lower = 12,119` (`3.2391670664`), `Stage21Records.lean = 12,143` (`3.2399682128`), and $\vartheta(C_7)^8 = 14{,}677.8539$.

## What Is Proved / Computer-Assisted Exact
1. **Fiber-automorphism maximality preservation:** For any fiber-wise map $(a, b) \mapsto (a, \sigma_a(b))$ with $\sigma_a \in D_{14}^{d_2} \rtimes S_{d_2}$ (tested with quadratic shifts mod 7, parity-keyed sign flips, and cubic-keyed coordinate rolls), maximal factors yield a maximal product of identical size (`11,664` and `12,111`, both `0 / 5,764,801` uncovered).
2. **Source-code cavity rigidity:** Exact unique-owner (`cnt=1`), pair-bridge (`cnt=2`), and triple-bridge (`cnt=3`) counts show:
   - `d3_33`: `cnt1 = 33` (`0` extra unique cells), `cnt2 = 114` (`96` pairs), `cnt3 = 156` (`126` triples), `0` pair $C_5$ cavities, `0` triple $C_7$ cavities.
   - `d4_108`: `cnt1 = 112` (`4` extra unique cells), `cnt2 = 284` (`234` pairs), `cnt3 = 699` (`586` triples), `0` pair $C_5$ cavities, `0` triple $C_7$ cavities.
   - `d5_367`: `cnt1 = 368` (`1` extra unique cell), `cnt2 = 237` (`234` pairs), `cnt3 = 1,493` (`1,471` triples), `0` pair $C_5$ cavities, `0` triple $C_7$ cavities.
3. **Exact `12,112` lift ([witness_d8_12112.json](witness_d8_12112.json)):**
   - `d3_33` union with shifts `[0,0,0], [3,4,5], [1,5,1]` (`61` vertices, LP `33.5`) splits with `0` cross-edges into $|O_3| = 21$ and $|H_3| = 25$ (`28` edges, exact $C_5$-homomorphism weights `[11, 11, 1, 1, 1]`, $\alpha = 12$, `21 + 12 = 33`).
   - `d5_367` union with shifts `[0,0,0,0,0], [2,6,0,6,0], [1,0,2,6,0]` (`654` vertices, LP `367.5`) splits with `0` cross-edges into $|O_5| = 206$ and $|H_5| = 323$ (`484` edges, exact $C_5$-homomorphism weights `[160, 158, 1, 1, 3]`, $\alpha = 161$, `206 + 161 = 367`).
   - Selecting the 5-pair independent set `{(0,1), (1,4), (2,2), (3,0), (4,3)}` in $C_5 \boxtimes C_5$ yields $11\cdot 158 + 11\cdot 3 + 1\cdot 1 + 1\cdot 160 + 1\cdot 1 = 1{,}933 = 12\cdot 161 + 1$, giving
     $$21\cdot 206 + 21\cdot 161 + 12\cdot 206 + 1{,}933 = \mathbf{12{,}112}$$
     with `0` conflicts, `0` duplicates, and `0 / 5,764,801` uncovered vertices.
4. **Exact `d=4` perm-twist zero-loss $C_5$-tuple:** Using `A4`, `(A4[:, [0,3,2,1]] + [0,4,0,3]) % 7`, and `(A4 + [1,1,0,5]) % 7` gives `|O_4| = 18`, `|H_4| = 181`, `w = [83, 85, 7, 3, 3]`, `alpha = 90` (`18 + 90 = 108`). Its `C_5 × C_5` self-product achieves `8,100 = 90^2` (`11,664`, `+0`), while pairing with `d3_33` yields `3,565` (`+1` over `3,564`) in $C_7^{\boxtimes 7}$.

## What Was Killed / Negative Results
- **Beating `Pow8Lower = 12,119` (and `12,143`) from 3-copy shift/twist $C_5$-homomorphism lifts:** Not achieved (`12,112` is `-7` below `12,119` and `-31` below `12,143`).
- **Coarse bitmask Venn products (unsplit bitmask atoms):** Stayed at `12,111` (`+0`) and `11,664` (`+0`) because unsplit atoms almost always conflict across disjoint bitmasks.
- **Pair (`|S|=2`) and triple (`|S|=3`) odd-hole cavity swaps:** `0` induced $C_5$ pair cavities and `0` induced $C_7$ triple cavities across all three codes (`d3_33`, `d4_108`, `d5_367`).
- **Unrestricted `108 × 108` $C_5$-homomorphism lift:** Best discovered zero-loss $C_5$-tuple (`w = [83, 85, 7, 3, 3]`, `LP = 108.5`) yields `8,100` (`+0`) on `C_5 × C_5` due to weight imbalance (`w_1 + w_3 = 88 < 90`), and a balanced `[89, 89, 1, 1, 1]` re-coloring was not found.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w11/script.py
```
Runtime: `17.3s` on CPU.
