# p3-w01 prior-art search log

All searches were `rg` over `research/` with the exclusion glob
`--glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*'`
so no other pod's Round-1 directory was read. Commands were run from `cwd=research`.

1. **Seed-file consumers / names**
   ```sh
   rg -n -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' \
     -e 'seed_d4_108' -e 'seed_d5_367' -e 'seed_d6_1109' -e 'seed_d7_3686' \
     -e 'seed_3670_chiral' -e 'd7_seed_3670' .
   ```
   **202 matching files.** The four txt seeds have many consumers across stages 1–41, the Socratic
   steps, and mechanism campaigns (loaders/audits in `02_discovery_stages`, `04_specialized_attacks`,
   `05_exact_theta_stages`, `06_socratic_steps`, `07_mechanism_campaigns`).
   Notable exact matches: `07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_FI4.md:36`
   records the $d=4$ seed's SHA-256 `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`
   (identical to our computed digest) and "all C(108,2)=5778 pairs ... bad_pairs=0";
   `W6_INTEGRATION.md:62` repeats the local recheck. `05_exact_theta_stages/stage40_.../M3_DIAGONAL_CUBE_A2_SHEETS.md:67`
   lists `C7_d4_108`, `C7_d5_I_tandon_367`, `C7_d6_1109`, `C7_d7_3686` as archived witnesses.

2. **3670 chiral seed provenance**
   ```sh
   rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' \
     -e 'd7_seed_3670_chiral|3670.*chiral|chiral.*3670' .
   ```
   **6 matching files.** The writer is
   `research/04_specialized_attacks/stage25_theta_c7/primal/build_d6_d7_d8_nonbase_seeds.py`
   (line ~209): `d7_seed_3670_chiral.json` is documented there as the strictly chiral Cartesian
   seed `I1_d2 (10) x W11 (367)` = 3,670 words, with `raw_inv = 0`; this matches the stored JSON
   header we read (`d=7, size=3670, min_1d_slice=367, raw_inv=0`). Other hits were
   `d5_hyperplane_pool.json`, `stage26 ... forge12a...json`, `stage23/wedge_d_c2.md`, and two
   `08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/checks/*.py` files.
   Note: `CYCLE7_REPORT.md` also contains the number `3670` in unrelated cost tables and mentions a
   `d7_3682` chiral shear; it is not the same object as our 3670 JSON.

3. **Exact SHA-256 occurrences**
   ```sh
   rg -n --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' \
     -e 'fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20' \
     -e '6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806' \
     -e 'a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a' .
   ```
   Only the $d=4$ digest appears elsewhere in the searched tree (`W6_FI4.md`, `W6_INTEGRATION.md`,
   both recording 0 conflicts over 5778 pairs). No prior occurrence was found for the 3670 JSON digest
   or the 3686 txt digest, i.e. those two hashes are first recorded by this audit.

4. **Stage-25 primal directory**
   ```sh
   rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' \
     -e 'd7_seed_3670' -e 'seed_d7_3686' -e '3670' 04_specialized_attacks/stage25_theta_c7/primal
   ```
   **8 matching files**, including `build_d6_d7_d8_nonbase_seeds.py`, `d7_seed_3670_chiral.json`,
   `CYCLE7_REPORT.md`, `CYCLE8_REPORT.md`, and verification scripts that check zero-conflict
   independent sets (`verify_cycle2_all.py`).

**Conclusion of prior-art check.** The five codes are archived, reused records (not new objects);
the $d=4$ hash and its pairwise independence were already documented in Wave 6. This worker adds a
single reproducible five-file audit (hashes, strict coordinate-domain parse, exact integer
autocorrelation over all $3^d$ neighbour shifts, independent rounded-FFT cross-check, Parseval,
and scaling ratios). It does not duplicate or revive any closed upper-bound mechanism.
