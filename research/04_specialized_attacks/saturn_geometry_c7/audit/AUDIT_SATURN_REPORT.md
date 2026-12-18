# Independent Zero-Shared-Code Audit Report: `saturn_geometry_c7/`

**Verifier Script:** `/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/audit/verify_saturn_c7.py`  
**Audit Output JSON:** `/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/audit/audit_saturn_out.json`  
**Compute:** CPU-only (`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=8`, `CUDA_VISIBLE_DEVICES=""`, ZERO GPU)  
**Zero-Shared-Code Compliance:** 100% — zero imports from `saturn_primal/` or `saturn_dual/`; all mathematical checks re-derived from scratch.  
**Elapsed Runtime:** `11.027s`

---

## Overall Verdict

| Audit Pillar | Status | Summary |
|---|:---:|---|
| **Pillar 1 — Track 1 (`saturn_primal/`)** | **PASS** | 100% zero-sampling witness verification (`108, 338, 1089, 3380`; `0` duplicates, `0` edges across all `6,365,657` pairs); exact Clarabel `\vartheta_w(H_6)/\vartheta_w(H_7)` & `s2aFam` match; **`0` prose discrepancies** in `REPORT_SATURN_PRIMAL.md`. |
| **Pillar 2 — Track 2 (`saturn_dual/`)** | **PASS (Math) / MINOR PROSE DISCREPANCIES FLAGGED** | 100% mathematical recomputation PASS on void-fluid topology, Lovász crossover `d^*(k)`, and all 3 `W32.3` families. Flagged **17 minor `O(10^{-5})` stale-value discrepancies** in Table 1.2 of `REPORT_SATURN_DUAL.md` vs `probeS2A_out.json` (plus 1 prose ordering note on Family 1 `Renyi_inf < Renyi_2` on `C_7`, and witness-dependence note on `C_7^2`). |
| **Pillar 3 — Workspace & Read-Only Hygiene** | **PASS** | `0` `__pycache__`, `0` `.pyc`/binaries/non-`.py` executables, `0` scratch leftovers, `0` modified tracked files in `/home/callard/shannon/`. |

---

## Pillar 1: Track 1 (`saturn_primal/`) Independent Verification

### 1.1 100% Zero-Sampling Exact Witness Verification
Every saved witness JSON was decoded in base 7 to `{0..6}^d`, checked for integer type, bounds `0 <= v < 7^d`, exact uniqueness, exact cardinality matching `probeS1A_out.json`, and 100% exhaustive pairwise non-adjacency in `C_7^{\boxtimes d}` (`\max_j \min(|u_j-v_j|, 7-|u_j-v_j|) \ge 2`):

| Witness | `d` | Cardinality | Duplicates | Pairs Checked | Edges in `C_7^{\boxtimes d}` | `|S|^{1/d}` | Matches `probeS1A_out.json` | Status |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `witness_d4.json` | 4 | 108 | 0 | 5,778 | **0** | `3.22370980` | Exact | **PASS** |
| `witness_d5.json` | 5 | 338 | 0 | 56,953 | **0** | `3.20467019` | Exact | **PASS** |
| `witness_d6.json` | 6 | 1089 | 0 | 592,416 | **0** | `3.20753433` | Exact | **PASS** |
| `witness_d7.json` | 7 | 3380 | 0 | 5,710,510 | **0** | `3.19250038` | Exact | **PASS** |

### 1.2 Independent Weighted Lovász `\vartheta_w(H_6)` / `\vartheta_w(H_7)` & `s2aFam` Verification
Re-derived the 7-letter separation system `[B, N, A, D, O, H, V]` and all 11 separated pairs directly from read-only `ShannonC7/LayeredSubstLower.lean` (`Letter.sep`) and solved the weighted Lovász SDP from scratch via Clarabel (`tol = 1e-11`), along with the exact `S2a` substitution recurrence (`T2aList`):

| Realization | `d` | Weights `[B,N,A,D,O,H,V]` | Recomputed `\vartheta_w` | Reported `\vartheta_w` | `|\Delta\vartheta_w|` | Recomputed `\vartheta_w^{1/d}` | Recomputed `s2aFam` LB | Reported `s2aFam` LB | Status |
|---|---:|---|---:|---:|---:|---:|---:|---:|:---:|
| `baseR5` (`H_7` & `H_6`) | 5 | `[359,322,19,26,0,8,8]` | `367.81775425` | `367.81775450` | `2.55e-07` | `3.25931652` | `3.25880070` (6-step) | `3.25880070` | **PASS** |
| `d5_saturn_cold` | 5 | `[336,333,1,1,2,2,2]` | `338.00000000` | `338.00000985` | `9.85e-06` | `3.20467019` | `3.20467019` | `3.20467019` | **PASS** |
| `d5_crystal367` | 5 | `[359,330,4,3,8,8,8]` | `367.00000000` | `367.00001151` | `1.15e-05` | `3.25786597` | `3.25786597` | `3.25786597` | **PASS** |
| `d6_hexagon` | 6 | `[1083,1043,8,14,6,6,5]` | `1089.00000000` | `1089.00002462` | `2.46e-05` | `3.20753433` | `3.20753433` | `3.20753433` | **PASS** |
| `d7_saturn_cold` | 7 | `[3378,3364,8,8,2,2,2]` | `3380.14962986` | `3380.14969435` | `6.45e-05` | `3.19252057` | `3.19250262` (5-step) | `3.19250262` | **PASS** |
| `d7_septagon_3670` | 7 | `[3654,3524,26,25,16,16,16]` | `3670.00000001` | `3670.00006051` | `6.05e-05` | `3.23026394` | `3.23026394` | `3.23026394` | **PASS** |

- Confirmed `|\vartheta_w(H_7) - \vartheta_w(H_6)| = 5.69 \times 10^{-11}` on `baseR5`.
- Confirmed `d7_saturn_cold` achieves a genuine strict boost `\vartheta_w(H_7) = 3380.14963 > 3380` (`s2aFam` 5-step `= 3.19250262`, 6-step `= 3.19250450 > 3.19250038`).

### 1.3 `REPORT_SATURN_PRIMAL.md` Cross-Check
**0 discrepancies found.** All calibration, strike, witness, `\vartheta_w`, `s2aFam`, and double-conflict numbers (`0`, `30`, `95`) match `probeS1A_out.json` and `probeS1B_out.json` cleanly.

---

## Pillar 2: Track 2 (`saturn_dual/`) Independent Recomputation & `W32.3` Audit

### 2.1 Void-Fluid Topology & Lovász Crossover Dimensions `d^*(k)`
Independently constructed `2^d`-tile covers and void-fluid graphs `E_S = \mathbb{Z}_n^d \setminus \bigcup_{s \in S} (s + \{0,1\}^d)` from scratch (`C_7^3` parsed directly from read-only `ShannonC7/SmallPowers.lean` `c7Pow3Trie`):

| Graph | `|S|` | `|E_S|` | 1D Odd-Parity OK | 1D-Line Void Hist | L1 Comps | Isolated Frac | Giant Frac | L1 `E_{vv}` | Matches `probeS2A_out.json` |
|---|---:|---:|:---:|---|---:|---:|---:|---:|:---:|
| `C5^2` | 5 | 5 | `True` | `{1: 10}` | 5 | `1.0000` | `0.2000` | 0 | **Exact PASS** |
| `C7^2` | 10 | 9 | `True` | `{1: 12, 3: 2}` | 5 | `0.3333` | `0.3333` | 4 | **Exact PASS**\* |
| `C7^3` | 33 | 79 | `True` | `{1: 107, 3: 35, 5: 5}` | 3 | `0.0127` | `0.9241` | 82 | **Exact PASS** |

*\*Audit Note on `C_7^2` Witness Dependence:* `C_7^2` admits multiple non-isomorphic optimal 10-vertex independent sets. The witness `[(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]` reproduces `probeS2A_out.json` identically (`[3,3,1,1,1]`, `iso=3/9`, `giant=3/9`), whereas `c7Pow2List` from `SmallPowers.lean` has identical `|E_S|=9`, odd-parity, `{1:12, 3:2}` histogram, `5` components, and `4` L1 edges, but component partition `[5,1,1,1,1]` (`iso=4/9`, `giant=5/9`).

**Lovász Crossover Dimensions `d^*(k)` on `C_7`** (`1 - (2\vartheta(C_7)/7)^d \ge 1 - (2/7)^k \alpha(C_7^k)`):
- `k=1` (`\alpha=3`, `\rho_{\min}=0.14285714`): **`d^*(1) = 3`** (`\rho_{\text{Lovász}} = 0.14828494`) — **PASS**
- `k=2` (`\alpha=10`, `\rho_{\min}=0.18367347`): **`d^*(2) = 4`** (`\rho_{\text{Lovász}} = 0.19265511`) — **PASS**
- `k=3` (`\alpha=33`, `\rho_{\min}=0.23032070`): **`d^*(3) = 5`** (`\rho_{\text{Lovász}} = 0.23471381`) — **PASS**
- `k=4` (`\alpha=108`, `\rho_{\min}=0.28029988`): **`d^*(4) = 7`** (`\rho_{\text{Lovász}} = 0.31237219`) — **PASS**
- `k=5` (`\alpha=367`, `\rho_{\min}=0.30124353`): **`d^*(5) = 7`** (`\rho_{\text{Lovász}} = 0.31237219`) — **PASS**

### 2.2 Independent `W32.3` Gate Verification Across All 3 Families
All representative functionals were re-derived from scratch (real Clarabel SDP, Bron–Kerbosch clique LP via HiGHS, real `2n \times 2n` block Hermitian SDP, and exact 3D DFT + Clarabel entropy maximization):

| Functional | `C_5` | `C_7` | `C_7^c` | `C_7 \boxtimes C_7^c` | Extra Check | Status |
|---|---:|---:|---:|---:|---|:---:|
| **F1:** Sandwiched Rényi-`1/2` / Fidelity (`=\vartheta`) | `2.23606798` | `3.31766721` | `2.10991626` | `7.00000004` | Exact `=\vartheta` | **PASS** |
| **F1:** Non-Signaling `\alpha^*` (Clique LP) | `2.50000000` | `3.50000000` | `2.33333333` | `8.16666667` | Exact `n/\omega(G)` | **PASS** |
| **F2:** Complex Hermitian Lovász (`\phi=0`) | `2.23606798` | `3.31766721` | `2.10991627` | `7.00000330` | Exact `=\vartheta` | **PASS** |
| **F2:** Chiral Target `J_{\pi/7}` | `2.23109193` | `3.28662384` | `2.05337241` | `7.10918103` | `C_6 = 2.97766165 < 3` (unsound!); `7.10918 > 6.74866` (submult fail!) | **PASS** |
| **F3:** DFT-Gauge 3-Tensor (`C_7`, `K_3`) | — | `6.25732475` (`35/49` triads, `6` free coeffs) | — | — | Exact `5^{1/3}7^{2/3} = 6.25732475`; `K_3 = 1.00000000` (`1/9` triads) | **PASS** |

### 2.3 `REPORT_SATURN_DUAL.md` Prose-vs-JSON Audit (Discrepancies Flagged)
- **Table 1.1 (`contour_analysis`):** **0** discrepancies.
- **Table 2.1 (`W32.3` 18-functional table):** **0** discrepancies.
- **Table 1.2 (`coupled_void_fluid_sdp`) — 17 minor `O(10^{-5})` stale-value discrepancies flagged against `probeS2A_out.json`:**
  - `C_5^1` `SDP_base`: report `2.099094` vs JSON `2.09910636` (diff `-1.24e-5`)
  - `C_7^1` `SDP_base`: report `3.184603` vs JSON `3.18462316` (diff `-2.02e-5`)
  - `C_7^2` `SDP_base`: report `10.724521` vs JSON `10.72454435` (diff `-2.34e-5`)
  - `C_7^3` `\vartheta^d`: report `36.517284` vs JSON `36.51728327` (diff `+7.3e-7`)
  - `C_7^3` `SDP_base`, `+1D_lin`, `+1D_quad`: report `36.344874` vs JSON `36.34488800` (diff `-1.40e-5`, 3 cells)
  - `C_7^4` `\vartheta^d` & all 4 SDP cols: report `121.152198` vs JSON `121.15219321..121.15219325` (diff `+4.8e-6`, 5 cells; true `\vartheta(C_7)^4 = 121.15219321`)
  - `C_7^5` `\vartheta^d` & all 4 SDP cols: report `401.942670` vs JSON `401.94265850..401.94265938` (diff `+1.1e-5`, 5 cells; true `\vartheta(C_7)^5 = 401.94265850`)
  - *Note:* None of these `O(10^{-5})` stale prose values alter any qualitative or mathematical conclusion (collapse to `\vartheta(C_7)^d` at `d=4, 5` holds identically in the JSON and analytically).
- **Executive Summary Line 21 Note (Family 1 ordering):** Prose writes `C_7: 4.6091 / 4.7270 / 3.8644 >= 3.3177` under a monotonic ordering statement; note that in `probeS2B_out.json`, `F1_Q_Sandwiched_Renyi_inf_FF2` (`4.609058`) is numerically `< F1_Q_Sandwiched_Renyi_2` (`4.726973`) due to local minima in the heuristic non-convex Gram optimizer (both remain strictly `\ge` Umegaki `3.864429 \ge \vartheta(C_7) = 3.317667`).

---

## Pillar 3: Strict Workspace & Read-Only Hygiene Audit

| Check | Result | Count |
|---|:---:|---:|
| `__pycache__` directories in `saturn_geometry_c7/` | **PASS** | `0` |
| `.pyc`/`.pyo`/`.bin`/`.o`/`.so`/`.a`/`.out` or non-`.py` executables in `saturn_geometry_c7/` | **PASS** | `0` |
| Leftover files in `/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch/` | **PASS** | `0` |
| Modified tracked files in `/home/callard/shannon/` (`git status --short --untracked-files=no`) | **PASS** | `0` |
