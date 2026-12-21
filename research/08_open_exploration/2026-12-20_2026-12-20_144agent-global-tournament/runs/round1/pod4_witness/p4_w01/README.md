# p4_w01 — Flat-Spectrum Independent Set Synthesis in $C_7^{\boxtimes 4}$

- **Pod:** `pod4_witness`
- **Status:** `numerical` (with exact integer zero-conflict verification of all 36 saved witnesses)
- **Candidate (`verify_candidate.py`):** `false` (witness-space diagnostic targeting **Bucket 18 — Multi-Mode Bohr-Set Dichotomy**; not a Species 1 `d=4..7` bound or Species 2 multiplicative upper-bound functional)

## Normalization
Matches `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Buckets 12 & 18:
$$\hat{x}(\chi) = \frac{1}{|I|}\sum_{v \in I} e^{-2\pi i (\chi \cdot v)/7}, \qquad \hat{x}(0)=1, \qquad \sum_{\chi \in \mathbb{Z}_7^4} |\hat{x}(\chi)|^2 = \frac{7^4}{|I|}.$$
Here $L^4_{\mathrm{nz}} = \sum_{\chi \ne 0} |\hat{x}(\chi)|^4$ (so $E_{\mathrm{add}}/|I|^3 = (|I|/7^4)(1 + L^4_{\mathrm{nz}})$), `max3` is the exact maximum fraction of $I$ in 3 consecutive cosets $\chi \cdot v \in \{s, s+1, s+2\} \pmod 7$ over all 1,200 nonzero $\{\chi, -\chi\}$ pairs, $b(\chi) = |\{j : \chi_j \in \{3,4\}\}|$, and `rk.25` / `rk.30` are the $\mathbb{F}_7$-ranks of $\{b(\chi)=1 : |\hat{x}(\chi)| \ge \tau\}$.

## What Is Exact (Zero-Heuristic)
- **Exact zero-conflict verification:** All 36 saved independent sets across `witnesses.json` and `probe_m103_106_witnesses.json` pass independent $O(M^2)$ exact integer verification on $\mathbb{Z}_7^4$ (distinct vertices, coords in $\{0,\dots,6\}$, zero conflicts in $C_7^{\boxtimes 4}$), plus Parseval and Lovász $\sum_\chi \lambda(\chi)|\hat{x}(\chi)|^2 = 7^4/M$ checks.
- **Staged record baseline (`witness_REPAIRED_d4_108_from107_108v.json`):** `M=108` (`108^{1/4} = 3.223710`), `exact_conflicts = 0`, `free_adds = 0`, `valid_1_swaps = 4`, `max|xhat| = 0.682408`, `L4_nz = 3.536330`, `max3 = 95/108 (0.8796)`, `b1 = 0.6372`, `b0_nz = 0.0725`, `rk.30 = 4`.

## What Is Numerical
- **Certified-form Delsarte floor (CLARABEL float64, 35 $D_{14}^4 \rtimes S_4$ orbits):** Rigorous convex-averaging lower bound formulation on $\max_{\chi \ne 0}|\hat{x}(\chi)|$, $L^4_{\mathrm{nz}}$, and $b=1$ share range for every independent set of size $M$ in $C_7^{\boxtimes 4}$ (note: this is a flatness calibration floor, NOT a new $\Theta(C_7)$ upper bound — Bucket 10 records $\vartheta' = \vartheta$).
- **Key synthesis findings (`output.json`, `witnesses.json`, `probe_m103_106_output.json`):**

| $M$ | $M^{1/4}$ | Delsarte LB ($\max\|\hat{x}\|$) | Best $\max\|\hat{x}\|$ | Best $L^4_{\mathrm{nz}}$ | Min `3cos` | $b=1$ | `rk.25` / `rk.30` | Rand $\max\|\hat{x}\|$ (no edges) | Source / Overlap w/ 108 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 90 | 3.0801 | 0.1242 | **0.21172** | 0.4953 | 52/90 (0.5778) | 0.5683 | 0 / 0 | 0.2856±0.0215 | scratch (`ov=2`) |
| 95 | 3.1220 | 0.1236 | **0.21596** | **0.4676** | 56/95 (0.5895) | 0.5806 | 0 / 0 | 0.2785±0.0204 | scratch (`ov=4`) |
| 98 | 3.1463 | 0.1233 | **0.22721** | **0.4561** | 57/98 (0.5816) | 0.5865 | 0 / 0 | 0.2727±0.0213 | scratch (`ov=7`) |
| 100 | 3.1623 | 0.1231 | **0.22571** | **0.4516** | 59/100 (0.5900) | 0.6059 | 0 / 0 | 0.2683±0.0243 | scratch (`ov=5`) |
| 102 | 3.1780 | 0.1229 | **0.26378** | **0.4914** | 62/102 (0.6078) | 0.5898 | 3 / 0 | 0.2656±0.0243 | scratch (`ov=3`) |
| 103 | 3.1857 | 0.1228 | **0.26895** | **0.5144** | 64/103 (0.6214) | 0.6111 | 4 / 0 | 0.2654±0.0211 | scratch grown (`ov=2`) |
| 104 | 3.1934 | 0.1227 | 0.42366 | 0.8650 (probe: 0.8328) | 71/104 (0.6827) | 0.6376 | 4 / 4 | 0.2611±0.0188 | Track B (`ov=46`) |
| 105 | 3.2011 | 0.1227 | 0.57534 | 1.4403 | 85/105 (0.8095) | 0.6137 | 4 / 4 | — | Track B (`ov=77`) |
| 106 | 3.2087 | 0.1226 | 0.59840 | 1.9057 | 88/106 (0.8302) | 0.6222 | 4 / 4 | — | Track B (`ov=88`) |
| 107 | 3.2162 | 0.1226 | 0.64582 | 2.5881 | 92/107 (0.8598) | 0.6427 | 4 / 4 | — | Track B (`ov=86`) |
| 108 | 3.2237 | 0.1225 | 0.67050 | 3.5046 | 96/108 (0.8889) | 0.6345 | 4 / 4 | 0.2569±0.0197 | Track B (`ov=101`) |
| **REF** | 3.2237 | 0.1225 | **0.68241** | **3.5363** | **95/108 (0.8796)** | **0.6372** | **4 / 4** | — | staged `d=4, M=108` |

## Main Findings & Bucket 18 Impact
1. **Substantial improvement over `exp113` prior art (`M=95: max=0.2987, L4=0.6389`):**
   - At `M=95`: `max|xhat| = 0.21596` (**-27.7%**), `L4_nz = 0.4676` (**-26.8%**), `max3 = 56/95 (0.5895)`, `rk.25 = rk.30 = 0`.
   - At `M=100` (`3.1623/dim`): `max|xhat| = 0.22571` (**-24.4%** vs `exp113`'s `M=95`), `L4_nz = 0.4516` (**7.83×** below staged `M=108`), `max3 = 59/100 (0.5900)`, `rk.25 = rk.30 = 0`.
   - Flattening extends from scratch to **`M=103` (`3.1857/dim`)** with `max|xhat| = 0.26895`, `L4_nz = 0.5144`, `max3 = 64/103 (0.6214)`, `rk.30 = 0`, `overlap = 2/103`.
2. **Flatter than uniform random subsets of $\mathbb{Z}_7^4$:** For `M=90..102`, our exact zero-conflict independent sets have strictly lower `max|xhat|` and `max3` than 100-trial uniform random subsets of $\mathbb{Z}_7^4$ ignoring all graph edges.
3. **$b=1$ Parseval mass stays invariant under flattening:** Across both ultra-flat (`M=90..103`, `rk.30=0`) and Bohr-spiked (`M=104..108`, `rk.30=4`) witnesses, unweighted $b=1$ non-DC mass stays tightly in `[0.5683, 0.6427]`. Flattening disperses energy horizontally across the $b=1$ shell rather than moving it out of $b=1$.
4. **Honest boundary caveat (`M=104..108`):** Track A plateau growth stalled at `M=103`, and Track B tunneling SA stalled at `M=104` (`0.4237`, `ov=46`) through `M=108` (`0.6705`, `ov=101`, `valid_1_swaps=4` on staged `M=108`). This is a **local-search barrier, NOT a proof** that flat independent sets cannot exist at $M \in [104, 108]$ or that staged `M=108` is uniquely Bohr-locked.

## What Was Not Achieved / Closed
- Did **not** build a Species 1/2 upper-bound candidate or break Bucket 18's obstruction (no inverse theorem ruling out flat sets at $(\vartheta - \varepsilon)^d$; in fact, flat sets are pushed *farther* up, from `M=95` to `M=103`).
- Did **not** construct a flat `M=104..108` independent set or prove impossibility of one.

## Files & Reproduction
- `script.py` — main dual-track synthesizer + 35-orbit Delsarte LP/QP + exact verification
- `probe_m103_106.py` — focused boundary probe (`M=103` growth, `M=104..108` tunneling, `M=95,100` polish)
- `output.json` / `witnesses.json` — full metrics, baselines, and verified vertex lists
- `probe_m103_106_output.json` / `probe_m103_106_witnesses.json` — probe outputs and witnesses
- `submission.json` — structured tournament record

Reproduce:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error probe_m103_106.py
```
