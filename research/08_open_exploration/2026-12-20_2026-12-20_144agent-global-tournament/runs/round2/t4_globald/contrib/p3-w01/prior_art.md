# p3-w01 (Round 2) prior-art search log

Searches were `rg` under `research/`; Round-1 pod outputs and the Round-2 runs tree were
excluded with `--glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/**'`
so no other worker's Round-2 output was read. Commands were run from `cwd=research`.

1. **Where the M=1118 champion files are referenced historically**
   ```sh
   rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/**' \
     -e 'd6_chiral_1118_champion' -e 'd6_cycle2_champion' -e 'd6_sprint25_champion' .
   ```
   **38 matching files**, in `05_exact_theta_stages/stage36_*`, `stage40_*`, `stage41_*`
   (e.g. `probe_t36_1_lfic_and_records.py`, `audit_b_m3.py`, `m3_strike1b_fourier_shells.py`,
   `audit_b_m2_replay.py`, `m2_wp21a_anatomy_and_nulls.py`). These are historical consumers of
   the stored d=6 M=1118 champion records; the records themselves are archived originals, not
   new objects invented in Round 2.

2. **M=1118 mentions in the producing stage**
   ```sh
   rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/**' \
     -e '1118' 04_specialized_attacks/stage25_theta_c7/primal
   ```
   **30 matching files**, including the stored coordinate files
   `d6_chiral_1118_champion.json`, `d6_cycle2_champion.json`, `d6_sprint25_champion.json`,
   the stage report `SPRINT_2_5_REPORT.md`, `verify_sprint25.py`, and other stage-25 JSON
   outputs. This confirms stage 25 as the origin of all three champion JSONs.

3. **Intersection/union claim text**
   ```sh
   rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/**' \
     -e 'intersection 718' -e 'union 1518' .
   ```
   **Only `01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`** (the newly
   appended E3 erratum) contained the phrase outside the tournament campaign; the claim is
   new in SYNC_01 / the append and is verified numerically here.

**Conclusion.** The d=6 M=1118 champions are archived stage-25 records already used by
stages 36/40/41; this worker adds the independent finite-level provenance, SHA-256,
exact-independence and SYNC_01 claim verification, and emits the corrected canonical
benchmark table. It re-proposes no closed upper-bound family and claims no Theta(C7) bound.
