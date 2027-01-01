# Move 142 — Deep Gap Anatomy & Cross-Pollination (`V_d = vartheta^d/alpha - 1`)

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Where does the `V_d = vartheta^d/alpha - 1` gap physically and spectrally live on `C_7^{1..6}`, how does `C_7`'s gap fingerprint compare to zero-gap `C_5/C_9`, weighted `P*/P_R`, and proven exponential-gap Haemers `G_27`, and how much of `V_d` is pure `{0,1}` Fourier leakage vs strict edge-freeness? |
| Builds on | Move 129 `REPORT_M129_ENTANGLED_COLLAPSE_PSI_SPLIT_AND_D6.md`, Move 141 (`REPORT_M141_ASYMMETRIC_PR_PSTAR_K56_AND_M6_MIXED_PARITY_C5.md`) |
| Assumption it breaks | Studies the gap object `V_d` directly rather than chasing bounds: decomposes `V_d` simultaneously in frequency space (`{0,+-1,+-2}^d \ {0}`), real space (exact multiplicity shells `m(u)` on `I^c`), across 3 regimes (`C_5/C_9`, `C_7/C_11/C_13`, `G_27`, `P*/P_R`), and without edge-freeness (`V_d^{free}` at `floor(vt^d)`). |

## Current decision

**Status:** `active` (all three Move 142 tracks passed single-threaded under `-W error`, zero warnings; exact Parseval & variance-split identities verified `< 1e-10`; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - **`m(u)` is a mirage (`Track 1`):** `R^2_mult` on `I^c` collapses **`1.000 → 0.585 → 0.273 → 0.140 → 0.086 (I_367) → 0.065 (M1120)`**. By `d=5`, **`91.4%`** of `Within I^c` is long-range `±2/±3` interference at fixed `m(u)`; `m=1` near-holes drop to `0.7%`; negative pockets grow `0.0% → 11.3%`.
  - **Diffuse, bulk `±2`-mixed modes (`Track 1`):** On `I_367`, `wt/d = 0.821`, **`90.9%`** of `V_5` has `n_2 >= 1`, and **`N_eff = 421.6` (`13.5%` of active modes)** — vs products (`wt/d = 0.433, N_eff = 0.1%`). `d6_M1120` leaks low-weight slice waves (`wt/d = 0.740`).
  - **3-regime split (`Track 2`):** Galois-silent `C_9` drains `0.090 → 0.056 → 0.023` (`R^2_mult=1.000, N_eff_frac=0.006` at `d=3`); Galois-obstructed `C_11` mirrors `C_7` (flat `0.077 → 0.075 → 0.093`, collapsing `R^2_mult=0.190`, diffuse `N_eff_frac=0.322`); `G_27` explodes `0.500 → 1.250 → 2.375` (`R^2_mult=1.000`); `P*/P_R` grow sub-linearly (`0.0016 → 0.0047`).
  - **Pure `{0,1}` leakage (`Track 3`, SA upper bounds):** Extending `I_max` to `floor(vt^d)` lowers `V` on `C_7` (`d=5: S_401` with `124` edges gives **`0.0902 < 0.0952`**), whereas `C_9 d=3 M=82` rises (`0.0233 → 0.0346`). `G_27` drops `0.500 → 0.178`, `1.250 → 0.238`.
- **What changes next:** Stop guiding `C_7^6` searches by `m(u)` or low-weight slices; test **lifting soft-edge `S_401` (`V_5 = 0.0902`) to `d=6`** + **FFT `Psi`-variance descent** targeting diffuse `wt/d >= 0.82` modes, and test whether the `n_2 >= 1` (`90.9%`) modes obey a Galois-conjugate `{0,1}` uncertainty floor separating `C_7, C_11` from `C_9`.

## Evidence

- **Full report:** [`REPORT_M142_GAP_ANATOMY_FOURIER_REALSPACE_G27_AND_BINARY_LEAKAGE.md`](REPORT_M142_GAP_ANATOMY_FOURIER_REALSPACE_G27_AND_BINARY_LEAKAGE.md)
- **Track 1 (`0.50s PASS`, `0` warnings):** [`check_track1_c7_gap_spectral_and_realspace_anatomy.py`](checks/check_track1_c7_gap_spectral_and_realspace_anatomy.py) · [`track1_results.json`](data/track1_results.json)
- **Track 2 (`28.96s PASS`, `0` warnings):** [`check_track2_cross_regime_gap_fingerprint.py`](checks/check_track2_cross_regime_gap_fingerprint.py) · [`track2_results.json`](data/track2_results.json)
- **Track 3 (`31.56s PASS`, `0` warnings):** [`check_track3_binary_leakage_floor_and_cross_pollination.py`](checks/check_track3_binary_leakage_floor_and_cross_pollination.py) · [`track3_results.json`](data/track3_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `C_7` `R^2_mult`: `1.00→0.086 (I_367)→0.065 (M1120)`; `n_2>=1=90.9%`, `N_eff_f=0.135` | computer-assisted (exact `<1e-10`) | `track1_results.json` | Parseval + 3-way split + LoTV | `C_5 I_5, 25_lin/kf = 0.000` |
| `C_9` drains (`0.023`, `R^2=1.0`, `Neff=0.006`); `C_11` mirrors `C_7`; `G_27` explodes `0.5→2.375` | computer-assisted (exact `<1e-10`) | `track2_results.json` | `27x27` eigenbasis + conflict checks | `C_5, C_9, G_27` |
| `V_d^{free}(floor(vt^d))` upper bnds (`C_7 S_401: 0.0902 < 0.0952`; `C_9 M=82: 0.0346 > 0.0233`) | numerical (SA upper bnd, exact Parseval `<1e-8`) | `track3_results.json` | FFT/eigenbasis `Q` re-check | `C_7, C_9, G_27` |

## Closing summary

Move 142 remains `active` as the latest session anchor; Move 141 was marked `closed`. The corridor is unchanged. Dissecting `V_d` directly revealed why `m(u)`-based and slice-based heuristics fail on `C_7` (`91.4%` long-range `±2/±3` interference, `90.9%` `n_2 >= 1` diffuse bulk modes), placed `C_7` in the exact same fingerprint class as Galois-obstructed `C_11` (distinct from both crystalline `C_9` and SRG `G_27`), and identified soft-edge `S_401` (`V_5 = 0.0902 < 0.0952`) as a fresh gap-native `d = 6` lift seed.
