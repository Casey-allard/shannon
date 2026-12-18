# Stage 16 Wedge 1 — Cycle 2 Report (`c2_phase.md`)

**Agent:** `phase-engine` (`CPU <= 8 threads`, `PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero `.pyc`)  
**Scripts & Artifacts:**
- [`c2_ub_observables.py`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c2_ub_observables.py) → [`phase_c2_lobes.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c2_lobes.json) (`-> @d4-anatomist`, `@synth-formal`)
- [`c2_lb_seeded.py`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c2_lb_seeded.py) → [`phase_c2_seeds.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c2_seeds.json) (`-> @brick-forge`)

---

## 1. UB Mutation 1: Non-$O(d)$-Moment Observable Matrix (`d4_c1_telemetry.json` + GPU Bricks Ingested)

Calibrated for **exact zero excess on $C_5^{2,4}$** and tested across all certified extremizers (`108, 367, 1109, 3686`), `@brick-forge`'s non-`baseR5` GPU sets (`1107, 3670`), and **five adversary classes** (including a mutated `Ghost_n3dm1` tail on $n_3 = d-1$):

| Witness / Adversary | $M/\vartheta^d$ | $\Lambda_1$ | `lobeDef` | `MGF05` | $\min G_V$ | $\min B_d^T S$ | `maxForb` | `top_d%` | `kurtTop` | Status / Kill |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`C5^2` (`5`) / `C5^4` (`25`)** | 1.000 | **0.000** | **0.000** | **1.0000** | **0.00 / 2.00** | **3.0 / 9.0** | 0.500 / 0.167 | **0.00%** | 0.00 | **0-excess baseline** |
| **`C7^4_108` / `C7^5_367`** | 0.891 / 0.913 | 0.000 | 0.000 | 1.0000 | 0.52 / 1.86 | 5.0 / 5.0 | 0.0853 / 0.0476 | 0.29% / 0.95% | 3.44 / 6.29 | True IS |
| **`C7^6_1109` / `1107_gpu`** | 0.832 / 0.830 | 0.000 | 0.000 | 1.0000 | 13.14 / 13.54 | 6.0 / 6.0 | 0.0690 / 0.0542 | 0.41% / 0.22% | 9.78 / 6.85 | True IS (non-`baseR5` cleaner) |
| **`C7^7_3686` / `3670_gpu`** | 0.833 / 0.830 | 0.000 | 0.000 | 1.0000 | 31.93 / 36.50 | 11.0 / 10.0 | 0.0547 / 0.0192 | 0.05% / 0.07% | 15.40 / 3.80 | True IS (non-`baseR5` cleaner) |
| **`S3_d3` / `S3^2_d6`** | 1.006 / 1.013 | **2.00 / 8.00** | **1.33 / 5.22** | 1.0000 | 0.00 / 3.56 | 6.0 / 36.0 | 0.250 / 0.129 | 0.00% | 0.00 | **Killed by $\Lambda_1$, `lobeDef`** |
| **`Bernoulli` (`d=4..6`)** | 0.97..1.04 | 0.000 | 0.000 | **1.10** | -1.33..-0.46, **+2.57** | **0.0** | 0.015..0.057 | 0.06%..0.54% | 2.35..3.14 | **Killed by `MGF05`, $\min B_d^T S=0$** |
| **`D4_115.5` (`(1,3,3,3)`)** | 0.953 | **2.618** | **1.913** | 1.0021 | +0.30 | 6.1 | **0.2622** | 0.00% | 0.00 | **Killed by `maxForb > 0.0853` & `lobeDef`** |
| **`Ghost_rand` (`d=4..7`)** | 1.000 | **2.60..9.87** | **1.84..7.01** | 1.0019 | -0.87, -0.98, **+0.63, +6.93** | 9.2..40.0 | **0.622..0.724** | **61.0%..86.2%** | 2.61..3.13 | **`G_V` flips $>0$ at $d\ge 6$; killed by $\Lambda_1$, `lobeDef`, `top_d%`, `maxForb`** |
| **`Ghost_n3dm1` (`d=4..6`)** | 1.000 | **2.54..6.50** | **1.83..4.59** | 1.0019 | -0.87, -0.98, **+0.63** | 8.6..25.1 | **0.489..0.497** | **0.00%** | 0.00 | **Evades `top_d%`; killed by $\Lambda_1$, `lobeDef`, `maxForb`** |

**Key UB Diagnostics:**
1. **`G_V >= 0` & `min B_d^T S >= 5` Are Finite-$d$ Only:** `min_GV` kills `Ghost_rand` and `Ghost_n3dm1` at $d=4, 5$ (`-0.87, -0.98`), yet flips strictly positive by $d=6$ (`+0.63`) and $d=7$ (`+6.93`) because $(7/\vartheta)^d$ overtakes $2^{d+1}$ asymptotically (`d >= 14`). Similarly `min_BdTS` passes (`8.6..40.0`) on Ghost realizations.
2. **Orbit-Averaged `maxForb` Clarification:** On `seed_d4_108`, pointwise `f(z)` reaches `0.5833` (`63/108` at `(2,6,6,0)`), whereas the $D_7 \wr S_4$-orbit average `maxForb` is `0.08526` (matching `@d4-anatomist`'s `0.0853`) vs `0.2622` on `115.5` and `0.49–0.72` on Ghosts (`C_5^4` has `0.1667`).
3. **`S=1`-Lobe Coupling `lobe_couple_defect` & `Ghost_n3dm1`:** Shifting the Ghost tail from `n_3 = d` to `n_3 = d - 1` cleanly evades `top_d%` (`0.00%`), proving why pure quadratic spectral-band caps fail (`Wall 27`) — while coupled real-space `lobeDef := M^{-1}(\|\sigma(1-\tilde{S})\|_1 + \|\tilde{S}\sigma_-\|_1)` (`1.83 -> 7.01`) and $\Lambda_1$ (`2.54 -> 9.87`) catch both Ghosts and `S_3`.

---

## 2. UB Mutation 2: Refined $M$-Sweep (`d=4: 108, 112..116`; `d=5: 367..385`)

Enforcing `sigma >= 0 + E_Lov <= cap + G_V >= 0 + B_d^T S >= 5 + f_orb <= orb_cap` (`0.0853` at $d=4$, `0.0476` at $d=5$):
- **$d=4$:** `M = 108.0` passes cleanly (`neg_L1 = 0.00`, `cont_feas S01_rms = 8e-5`, `min_BdTS = 5.0`, `min_GV = 0.5185`, `max_forb = 0.08526`). For **`M = 112.0..116.0`**, continuous feasibility collapses completely (`cont_feas = None`, `neg_L1 = 176.0..224.8`), with `min_BdTS` dropping `5.0 -> 0.0` at `M = 114.0` (`lov_exc: 0.032 -> 0.138`).
- **$d=5$:** Snapped `neg_L1 = 1,847.9..2,132.6` (`Lambda_1 = 9.60..11.62`, `min_BdTS = 0`), with `cont_feas = None` on `367..375, 385` and `S01_rms = 0.1777` at `380`.

---

## 3. LB Mutation: Seeded Spectral Continuation (`d = 6, 7, 8` `-> @brick-forge`)

Exported verified seeds to [`phase_c2_seeds.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c2_seeds.json) (all `purified_pts` verified `0` edges):
- **`d=6` (`> 1,050` achieved):** `d6_lift367_shatter1107_M1115` hit **`raw_edges = 14`** at `M = 1,115` (`1,118` at `17` edges!) and `0`-edge **`1,101`** (`E_Lov = 0.2112`, `min_BdTS = 5.0`).
- **`d=7` (`> 3,500` achieved):** `d7_lift1107_shatter3670_M3700` hit `0`-edge **`3,668`** (`E_Lov = 0.2062`, `maxF/M = 0.7262`, `min_BdTS = 8.0`), plus pure non-`baseR5` lift **`3,321`** (`3*1107`).
- **`d=8` (First `d=8` seeds!):** `d8_lift3670_M12140` (`raw=12,140`, `18,269` edges) -> `0`-edge **`11,010`** (`3*3670`, `min_BdTS = 10.0`).

**Cycle 3 Readiness:** In Cycle 3, break the `{0,2,4}` `maxF/M = 0.7490` 1D slice bias in `build_drifted_lift` via symmetric 7-slice spectral lifts (`maxF/M <= 0.45`) and test smoothed log-barrier `B_d^{-1} S` updates + non-quadratic `S=1` coupling laws for UB-1.
