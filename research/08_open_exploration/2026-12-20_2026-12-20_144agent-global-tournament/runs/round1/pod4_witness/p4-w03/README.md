# p4-w03 — Exact standalone verification of d=7 record witnesses

**Agent:** `p4-w03` (Pod 4, `pod4_witness`)
**Status:** `computer-assisted (exact arithmetic)`
**Scope:** d=7 (Z/7)^7 independent-set witnesses in C_7^{⊠7}; no asymptotic upper bound is claimed.
**Run command (from this directory):**

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt   # ~1-2 min wall clock, CPU only
```

`output.json` is the exact JSON emitted by `script.py` (byte-identical to `captured_output.txt`).
The script is standalone (stdlib + numpy only); it imports no other verifier.

## What is exactly verified

All **38** discovered d=7 coordinate/integer witness files pass: zero conflicting pairs, zero
duplicates, zero out-of-range coordinates, zero parse/arity errors. This includes the two staged
headline records:

| record | format | declared M | parsed/decoded M | duplicates | out-of-range | conflicting pairs | pass | sha256 of input | M^(1/7) |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| `.../pod4_witness/data/seed_d7_3686.txt` | coordinates | 3686 | **3686** | 0 | 0 | **0** (of C(3686,2)=6,791,455 pairs) | **PASS** | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 3.2322720320894334 |
| `.../pod4_witness/data/d7_WIT_STRIKE3_3670.txt` | integer base-7 (big-endian) | 3670 | **3670** | 0 | 0 | **0** (of C(3670,2)=6,732,615 pairs) | **PASS** | `d234f992f51a258f58b84408f372f3cb17beede88c3c9e2afe14439f0f8a3f91` | 3.2302639388852024 |
| `.../pod4_witness/data/d7_WIT_STRIKE3_3670_coords.txt` | coordinates | 3670 | **3670** | 0 | 0 | **0** | **PASS** | `49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54` | 3.2302639388852024 |

(Full paths: the three files live in
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/`.)

Exact consequence (finite lower records only): each verified file of size M is an explicit
independent set in C_7^{⊠7}, so α(C_7^{⊠7}) ≥ M and hence Θ(C_7) ≥ M^{1/7}. For M=3686 this gives
the finite-power lower record Θ(C_7) ≥ 3686^{1/7} = **3.2322720320894334** (M=3670 gives
3.2302639388852024). These are finite lower records, weaker than the existing d=700 checkpoint
3.2588407547461085; no improvement of the corridor, no optimality of M, and no asymptotic upper
bound is claimed.

## Verification method (exact integer arithmetic)

Independence in C_7^{⊠d}: for every distinct u,v there is a coordinate j with
(u_j − v_j) mod 7 ∈ {2,3,4,5}; equivalently no pair has all coordinate differences in
{−1,0,1} mod 7.

Two independent exact methods are run on **every** file and agree on every file
(`summary.all_files_methods_agree = true`, and every `max_conflict_degree = 0`):

* **Method A (bitmask):** for each coordinate j and value a ∈ Z_7 build the Python-big-int bitmask
  `B[j][a]` of vertices with coordinate value a. For each vertex u the vertices conflicting with u
  are `AND_j ( B[j][u_j−1] | B[j][u_j] | B[j][u_j+1] )` minus u itself; their bit_count must be 0.
* **Method B (dense pair matrix, numpy):** build the (M×M) boolean matrix
  `AND_j [ (v_j−u_j) mod 7 ∈ {0,1,6} ]`, clear the diagonal, sum the strict upper triangle.

Both are exact; floats appear only in the informational rate M^(1/7).

## Decoding-convention check for `d7_WIT_STRIKE3_3670.txt`

The integer file contains 3670 one-per-line integers, min 196 and max 821238, all < 7^7 = 823543
(see `decoding_convention_check` and the integer-format records in `output.json`). Two base-7 conventions were re-decoded for every integer:

* **Big-endian** (first coordinate = 7^6 digit): e.g. 196 = `0000400_7` → `(0,0,0,0,4,0,0)`;
  206 = `0000413_7` → `(0,0,0,0,4,1,3)`. This reproduces the staged coordinate file
  **line-for-line (3670/3670 rows)**, and the decoded set is zero-conflict.
* **Little-endian** (first coordinate = 7^0 digit): e.g. 196 → `(0,0,4,0,0,0,0)`; it does **not**
  match the staged coordinate lines. It is exactly the coordinate-reversed image of the big-endian
  set, and it is **also** zero-conflict (0 conflicts) — as it must be, because coordinate reversal
  is an automorphism of C_7^{⊠7}. So zero-conflict independence alone does not distinguish
  endianness; the staged coordinate file fixes the convention to **big-endian**, which is also the
  convention documented by the lead's `materialize_witstrike.py`.

The integer files are byte-identical to the stage5 originals
`research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_STRIKE3_D7_FINAL_d7_sz3670.txt`
(sha256 `d234f992...`) and the staged `seed_d7_3686.txt` is byte-identical to
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt`
(sha256 `a03c2231...`).

## Full table — all 38 checked d=7 coordinate/integer files

Sorted by parsed M descending then source path. "declared / parsed" gives the declared M found in
the filename (or assignment) when present, otherwise "—". All files have duplicates=0,
out-of-range=0, conflicting pairs=0 and **PASS**. Full records (pairs checked, conflict examples,
parse stats, canonical vertex-set hashes) are in `output.json`.

| source path | format | declared / parsed M | dup | oor | conflicts | pass | sha256 | M^(1/7) |
|---|---|---|---:|---:|---:|---|---|---:|
| `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | coords | 3686 / 3686 | 0 | 0 | 0 | PASS | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 3.232272032 |
| `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt` | coords | — / 3686 | 0 | 0 | 0 | PASS | `0ddd040020823bfed668df65e06ad252b8c26483b5daf7f0426f37476ce0ad0d` | 3.232272032 |
| `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_release_from_func.txt` | coords | — / 3686 | 0 | 0 | 0 | PASS | `dc78e7b27ceea7e7f2a61218cd31abafa79717d92d5e481195ee68eeec72b96a` | 3.232272032 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7_full_multibasin_fc0.txt` | coords | — / 3686 | 0 | 0 | 0 | PASS | `489aa674dd1cecd55af2578f40f0b6f081e4fced56f6b50d1d2f167ad87949f7` | 3.232272032 |
| `research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt` | coords | — / 3686 | 0 | 0 | 0 | PASS | `901b8f20583981c6b51ec33cd1fe5be0c1165bdd0a98158cd9777fb3a276981c` | 3.232272032 |
| `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d7_3686.txt` | coords | 3686 / 3686 | 0 | 0 | 0 | PASS | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 3.232272032 |
| `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func.txt` | coords | — / 3684 | 0 | 0 | 0 | PASS | `6346caa9b9baa0621409b3d32ae5112559eb01be0484140df5fa25c51a113516` | 3.232021430 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7_func_fc1.txt` | coords | — / 3684 | 0 | 0 | 0 | PASS | `947bd28a48b0f4eb715c99eb0ebc5ef939e3a3573a7f16c120fb8494feb08daf` | 3.232021430 |
| `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_wg7_0000013.txt` | coords | — / 3673 | 0 | 0 | 0 | PASS | `c7a757e8ad3c4dfc389f5326eee195f5f0c758a72410d7ecff5e2edfbe162dc9` | 3.230641027 |
| `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_STRIKE3_D7_FINAL_d7_sz3670.txt` | int base-7 BE | 3670 / 3670 | 0 | 0 | 0 | PASS | `d234f992f51a258f58b84408f372f3cb17beede88c3c9e2afe14439f0f8a3f91` | 3.230263939 |
| `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt` | coords | — / 3670 | 0 | 0 | 0 | PASS | `205476ce9aa28ec57c817c341e90015fd62c1760786dccc429df4b86d723c5c2` | 3.230263939 |
| `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670.txt` | int base-7 BE | 3670 / 3670 | 0 | 0 | 0 | PASS | `d234f992f51a258f58b84408f372f3cb17beede88c3c9e2afe14439f0f8a3f91` | 3.230263939 |
| `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670_coords.txt` | coords | 3670 / 3670 | 0 | 0 | 0 | PASS | `49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54` | 3.230263939 |
| `research/02_discovery_stages/stage22/cycle2/feeds/seed_d7_func_k72_M3646.txt` | coords | 3646 / 3646 | 0 | 0 | 0 | PASS | `654e591de068c4afc554ea09f0e71ec2c0664cc86fa81b75f62f22b7e379b7f7` | 3.227237684 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7_WLxW5555_seeded3564.txt` | coords | — / 3564 | 0 | 0 | 0 | PASS | `4f08fe4de6a5f5b7e9fd7f5459977c5ddf856571c3aaa95d5bb2f77e67d7bdcb` | 3.216767489 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7_WLxW5566_seeded3564.txt` | coords | — / 3564 | 0 | 0 | 0 | PASS | `dc46abf9cd588861a5a13fa6f10b06b736d82236deb0cfa784998c9681058754` | 3.216767489 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4b_d7_WLxW5555_supermult.txt` | coords | — / 3564 | 0 | 0 | 0 | PASS | `0158477b6d6bcc0cc48b56f8c28f3cbb096c0f3a89732feb7bd540c65b904bc6` | 3.216767489 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4b_d7_WLxW5566_supermult.txt` | coords | — / 3564 | 0 | 0 | 0 | PASS | `02f114ae7c603dbc01ef02785f4e558dec9f9450a630b8cf66afc73378ab033b` | 3.216767489 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4_d7_WLxW5555_nonprod_surge.txt` | coords | — / 3563 | 0 | 0 | 0 | PASS | `4d9a069417a4f300a4032c4d135a1b33b1eb93ccd39f623b707b39bf79bad69d` | 3.216638534 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7mask_c7_7_WL_x_W5555_78125v.txt` | coords | — / 3536 | 0 | 0 | 0 | PASS | `f7f174b1228e41b0bdfa80343fb9d0090db7246bc6b3c9dc97713e8b945aafec` | 3.213144984 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3479.txt` | coords | 3479 / 3479 | 0 | 0 | 0 | PASS | `0c4c6b887eed5cf0d3cf37365200c38abcd7fd8112b83a7fe281961dbed6dff0` | 3.205693977 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d7mask_c7_7_WL_x_W5566_112500v.txt` | coords | — / 3454 | 0 | 0 | 0 | PASS | `20f885a5ecd1384a1bf210fb430c12f92c5864b879ec7ce63fb68fc94d765e1c` | 3.202392935 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3430.txt` | coords | 3430 / 3430 | 0 | 0 | 0 | PASS | `bbd124c75a773041659e69baef4ff90192f636b07cea6827afc26508527d573f` | 3.199204612 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k3_M3430.txt` | coords | 3430 / 3430 | 0 | 0 | 0 | PASS | `ec3258b00c0016bbd7241ec7e98155ca9c6e7cdf78d77eec8a64496bc60b7379` | 3.199204612 |
| `research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d7.txt` | coords | — / 3430 | 0 | 0 | 0 | PASS | `5fdd0f11df215ac73fd79e3ade5173ddc8d373bbac70a212361255e2aef1a497` | 3.199204612 |
| `research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_d7_c7_7_W67_coh_Z7_1360000.txt` | coords | — / 3363 | 0 | 0 | 0 | PASS | `f0137e2a1607af1a913a3fa6d90491ee391c55a6f86277cfeacde6b23fc81c81` | 3.190201566 |
| `research/08_open_exploration/2026-12-19_d7-h7-chiral-quotient/checks/d7_v1122233_M3325.txt` | coords | 3325 / 3325 | 0 | 0 | 0 | PASS | `8c408c232010b12c259185949ca99793ae23f1168cdf0c0d628e9b7930470a74` | 3.185026813 |
| `research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4_d7_W57_1366000_full78125v.txt` | coords | — / 3320 | 0 | 0 | 0 | PASS | `d574828f80200136795c04618bcb563d20d7dfd8340d2770322a63a97d7f63bb` | 3.184342156 |
| `research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_d7_c7_7_W67_coh_Z7_1366000.txt` | coords | — / 3320 | 0 | 0 | 0 | PASS | `70da40b29ab40030de944d8860265dc37a6efb4c361339aa2e432dbd2fb21e4f` | 3.184342156 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k1_M3192.txt` | coords | 3192 / 3192 | 0 | 0 | 0 | PASS | `95736b49720ee517401bb8cfe1e251784695a60f59277a3bf740066c5828be98` | 3.166506704 |
| `research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d7_wave_M3164.txt` | coords | 3164 / 3164 | 0 | 0 | 0 | PASS | `ce13ed22128fd12a6f16abc35097827287c28c6d9e35c95cc95722b79f093b06` | 3.162523651 |
| `research/02_discovery_stages/stage23/cycle1/wedge_c/witness_mod7_beatty_d7_M3150.txt` | coords | 3150 / 3150 | 0 | 0 | 0 | PASS | `4f9694f6edc920dbf95271eb40d3844638c43a59ee7c35f442508f1ee633b383` | 3.160520783 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2_d7_F21_s0_deep_M3111.txt` | coords | 3111 / 3111 | 0 | 0 | 0 | PASS | `84f0e43e706484d67da3965003e0e82a09fdd3d613604bdfc0f38266e9011ea0` | 3.154900856 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_t1_d7_F21_s0_neg_M3027.txt` | coords | 3027 / 3027 | 0 | 0 | 0 | PASS | `4fa7fbe102160ca7526e745892184726151cc11c633b032445db3058a15b757f` | 3.142588296 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_d7_3700_a2k2_spec_best_M2953.txt` | coords | 2953 / 2953 | 0 | 0 | 0 | PASS | `48f3b443b1cd96d1059239fb7a5310993d559b0c4e49e9ce07ab087130c82783` | 3.131496430 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_d7_3800_a2k1_spec_best_M2944.txt` | coords | 2944 / 2944 | 0 | 0 | 0 | PASS | `38bd896a3e1aa5d8840ae348d3a3afe50b45d52484e0cbd159a569336ab63e92` | 3.130131216 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_d7_3700_a2k1_spec_best_M2926.txt` | coords | 2926 / 2926 | 0 | 0 | 0 | PASS | `7083d7e710ebd85752b304c1ba79f278b957642ca42780ecc7153f17cf24aa56` | 3.127390020 |
| `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_d7_3700_a2k1_hwcap_best_M2351.txt` | coords | 2351 / 2351 | 0 | 0 | 0 | PASS | `53f1e9124c0ab18b3119717fb77a255c8d9b35534acb81e3053f04e127e48992` | 3.031150628 |

All 19 files with an explicit declared M match their parsed M. For files with `—`, the filename has
no M declaration (e.g. the `_1360000` / `_1366000` / `_78125v` suffixes are parameter/seed labels,
not claimed M values). Summary: **38/38 pass; 0 failures; 32 distinct passing vertex sets.**

## Cross-file content equivalence (not within-file duplicates)

Grouping passing files by the sha256 of their sorted unique coordinate set gives **4 groups** of
byte-distinct files carrying the same vertex set (38 files → 32 distinct sets):

| M | canonical vertex-set sha256 (prefix) | sources |
|---:|---|---|
| 3686 | `a03c223141d149a9` | `stage12/.../seeds/seed_d7_3686.txt`, `stage22/cycle2/witness_wa_c2_d7_from3686.txt`, staged `data/seed_d7_3686.txt` |
| 3686 | `0c3b70a744d38986` | `stage22/cycle2/witness_wa_c2_d7_release_from_func.txt`, `stage23/cycle1/witness_wa_s23_d7_full_multibasin_fc0.txt` |
| 3684 | `41c2b4a90c780020` | `stage22/cycle2/witness_wa_c2_d7_func.txt`, `stage23/cycle1/witness_wa_s23_d7_func_fc1.txt` |
| 3670 | `7da9e4aed288903c` | stage5 `WIT_STRIKE3_D7_FINAL_d7_sz3670.txt`, staged `data/d7_WIT_STRIKE3_3670.txt`, staged `data/d7_WIT_STRIKE3_3670_coords.txt` |

Within-file duplicates were 0 everywhere; the equivalence above is across distinct files.
Note `witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt` (M=3686) is a different vertex set from
the other M=3686 sets above.

## Archived verified files (`witnesses/`)

`script.py` copies every passing input byte-for-byte into `witnesses/` and verifies sha256 equality
with the source (`witnesses_copied` in `output.json`). There are 38 passing source files and 37
files on disk because the two identical copies of `seed_d7_3686.txt` (staged data and stage12 seed,
same sha256) share the basename and bytes. Both integer-encoded files and the decoded coordinates
are archived, so every verified format is preserved.

## Files found but not verified as coordinate lists

`script.py` also records (in `non_coordinate_d7_named_files_skipped`) the 22 d7-named artifacts
discovered read-only that are not Z_7^7 vertex lists (orbit patterns, scan logs, prose):
`stage12/.../P_d7_k1_*.txt` (4), `P_d7_k3_*.txt` (3), `anti_d7_k2_dd2.txt`, `coset_d7_k3.txt`,
`free1_d7_k2.txt`, `free2_d7_k2.txt`, `scan_d7_k{2,3}_dd{2,3}.txt` (4),
`spec2_d7_k{2,3}_f0.txt` (2), `spec_d7_k2_f{0,1,2}.txt` (3), `socratic_step19.../d7_out.txt`,
`2026-12-20_global-band-repacking.../d7_cluster_screen.txt`.
`witness_mod7_beatty_d6_M1050.txt` matched the d7 path glob only because its directory contains
`d7`; it has 6 coordinates = d=6, not d=7, and is recorded separately in
`wrong_dimension_path_glob_matches`.

## What is NOT claimed / limitations

* Only finite lower records are reported. No asymptotic upper bound, no claim that M is optimal,
  and no change to the Θ(C_7) corridor is claimed.
* All 38 files found by `research/**/*d7*.txt` + staged `data/` passed, so there are no failure
  records from this assignment. A file would fail if any pair had all coordinate differences in
  {0,1,6} mod 7 or if duplicates/out-of-range/malformed lines were present.
* The scan was scoped to d7-named text coordinate files plus the staged data; coordinate dumps not
  containing `d7` in their path and binary/JSON-only encodings were not exhaustively hunted.

## Falsifier

Re-run `python3 -B -W error script.py` and check `summary.passed_files == 38` and
`verification_method.all_files_methods_agree == true`; any pair `(u,v)` in a passing file with
`(v_j − u_j) mod 7 ∈ {0,1,6}` for all j (reported in `conflicts_first`), any within-file duplicate,
out-of-range coordinate, or malformed line falsifies the claim for that file.
