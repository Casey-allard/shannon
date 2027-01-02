# Move 152 Phase 0 — `wick` Hardware/Solver Inventory & Track Asset Locator

**Author:** Chair 7 (`synthesizer-verifier`) · **Date:** 2027-01-02 · **Base HEAD:** `fc62357abe7016f712b1fc73e1d9484c5d3cdc8d` (`fc62357ab`, post-Move 151)
**Campaign:** `research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/`
**Certified Corridor (UNCHANGED):** `3.258840066218353` [Lean 4] `< 3.2588407547461085` [d=700 C23] `< 3.258858884021` [Ocean] `< Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` [Lean 4].

---

## 1. `wick` State, Hardware & Live Resource Envelope (`/home/callard/shannon`)

Verified live over SSH (`2027-01-02`):

| Resource | Verified Status | Operational Guidance |
| :--- | :--- | :--- |
| **Git Checkout** | `HEAD == fc62357abe7016f712b1fc73e1d9484c5d3cdc8d`, `## main...origin/main` (100% clean) | Matches `origin/main` and local checkout bit-for-bit. Do **not** `git commit`/`push` from `wick`. |
| **Conflicting `shannon` Jobs** | **NONE** (`ps -u callard \| grep -i shannon` empty) | Unrelated background services + `/mnt/nvme2tb/claude/` R4 jobs are active — **never** touch them or `/mnt/nvme2tb/`. |
| **CPU** | **32 hardware threads** (`AMD Ryzen 9 9950X 16-Core Processor`, NUMA node 0: `0–31`) | Full **AVX-512** (`avx512f/dq/bw/vl/ifma/vbmi/vbmi2/vnni/bitalg/vpopcntdq/bf16`) + `gfni` + `vpclmulqdq` + `bmi2` + `popcnt`. Always pass `CUDA_VISIBLE_DEVICES=""`. |
| **RAM (CRITICAL)** | **`59 GiB` total · `46 GiB` used · `12 GiB` available** (`8.8 GiB` free, `23 GiB` swap) | **Strict combined RAM ceiling `<= 10 GiB`** across all concurrent tracks (`<= 1–3 GiB` per track). Check `free -h` before launching large SDPs; never allocate giant dense `float64` matrices! |
| **Disk (`/home/callard/shannon/scratch`)** | **`606 GiB` available** (`/dev/nvme1n1p2`, `915G` total, `31%` used) | Always set `TMPDIR=/home/callard/shannon/scratch/move152_t<k>` and `PYTHONDONTWRITEBYTECODE=1`. |

---

## 2. `wick` Compilers, CLI Solvers & `.venv` Python Stack

### Compilers & CLI Solvers
- **`gcc` / `g++`:** `/usr/bin/gcc`, `/usr/bin/g++` — **`g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0`** (recommended flags: `-O3 -march=native -DNDEBUG` to enable AVX-512, `avx512_vpopcntdq`, and `gfni`; add `-fopenmp` only with explicit `OMP_NUM_THREADS=<cap>`).
- **CLI SAT:** `/usr/bin/cadical` installed.
- **Missing CLI binaries:** `clang`, `clang++`, `kissat`, `cryptominisat5`, `minisat`, `glucose`, `z3` (note: `kissat`, `cadical195`, `cadical153`, `glucose42`, `lingeling`, `maplechrono`, `minisat22` **are** available in-process via `pysat`!).

### Python Environment (`/home/callard/shannon/.venv/bin/python` — Python `3.12.16`)

| Category | Installed Packages (Verified) | Missing (Do Not Import) |
| :--- | :--- | :--- |
| **Core & Exact** | `numpy 2.5.5`, `scipy 1.18.1`, `sympy 1.14.0`, `mpmath 1.3.0`, stdlib `fractions` | `gmpy2`, `flint`, `networkx` |
| **LP / MILP / CP** | `highspy` (ok), `ortools 9.15.6755` (`CP-SAT`, `GLOP`, `PDLP`, `SCIP`) | `pulp` |
| **Conic / SDP** | `cvxpy 1.10.0`, `clarabel 0.11.1`, `scs 3.4.0`, `osqp 1.1.3` (`cvxpy.installed_solvers() = ['CLARABEL', 'SCS', 'SCIPY', 'HIGHS', 'GLOP', 'PDLP', 'OSQP']`) | `ecos`, `cvxopt`, `mosek` |
| **SAT** | `pysat 1.9.dev27` (`['cadical195', 'cadical153', 'glucose42', 'kissat', 'lingeling', 'maplechrono', 'minisat22']`) | `z3`, `pycryptosat` |
| **Accel / ML** | *(Use `g++ 15.2.0` C/C++ + AVX-512 instead)* | `numba`, `cython`, `torch`, `jax` |

> **Solver Hygiene Notes:**
> - **CLARABEL threading:** Always pass `max_threads=<cap>` to `cp.CLARABEL` (Rust `faer` defaults to all cores unless capped!).
> - **HiGHS threading:** Use `highspy` directly with `h.setOptionValue("threads", <cap>)` (avoids `scipy.optimize.linprog` `OptimizeWarning` under `-W error`).
> - **Dual-solver certification:** For every critical SDP claim (`Track 2`, `Track 3`), cross-check `CLARABEL` against `SCS` (and exact rational/Cholesky verification where applicable).

---

## 3. Isolated `wick` Scratch Directories & Thread / RAM Allocation

All five isolated scratch directories have been created under `/home/callard/shannon/scratch/`:

| Track | Chair | Scratch Dir (Exclusive) | Max CPUs | Soft RAM Cap | Mandatory Env Prefix |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **Track 1 (`H1`)** | `algebraic-topological` | `/home/callard/shannon/scratch/move152_t1` | **8** | `<= 2.5 GiB` | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/callard/shannon/scratch/move152_t1 PYTHONDONTWRITEBYTECODE=1` |
| **Track 2 (`H2`)** | `equality-architect` | `/home/callard/shannon/scratch/move152_t2` | **6** | `<= 3.0 GiB` | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 MKL_NUM_THREADS=6 TMPDIR=/home/callard/shannon/scratch/move152_t2 PYTHONDONTWRITEBYTECODE=1` |
| **Track 3 (`Ω-4`)** | `statphys-quantum-info` | `/home/callard/shannon/scratch/move152_t3` | **4** | `<= 1.5 GiB` | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 TMPDIR=/home/callard/shannon/scratch/move152_t3 PYTHONDONTWRITEBYTECODE=1` |
| **Track 4 (`H3`-`G_27`)** | `additive-harmonic` | `/home/callard/shannon/scratch/move152_t4` | **2** | `<= 1.0 GiB` | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TMPDIR=/home/callard/shannon/scratch/move152_t4 PYTHONDONTWRITEBYTECODE=1` |
| **Track 5 (Lower Corridor)** | `repo-archaeologist` | `/home/callard/shannon/scratch/move152_t5` | **6** | `<= 2.0 GiB` | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/callard/shannon/scratch/move152_t5 PYTHONDONTWRITEBYTECODE=1` |
| **TOTAL** | — | 5 isolated subdirs | **26 / 32** | **`<= 10.0 GiB`** | Leaves `6` CPUs & `>= 2 GiB` RAM headroom for OS/system services. |

*(For local macOS sanity checks, continue using strict single-threading `OMP_NUM_THREADS=1 ... python3 -B -W error`, dense `N <= 500`, zero multiprocessing.)*

---

## 4. Exact Track Asset Inventory (Verified Paths at `HEAD fc62357ab`)

All paths below are relative to repo root (`/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon` locally, `/home/callard/shannon` on `wick`), except explicit `wick`-only scratch blobs noted in Track 5.

### Track 1 — `H1` (`Crack 2A`: `n = 8` over $\mathbb{F}_{81}/\mathbb{F}_{2401}$ + `2,401v` $\overline{C_7}^{*4}$ `r <= 19`)
- **Step 12 $\mathbb{F}_{16}$ witness (`n=4:21, n=6:87, n=8:365`):**
  - `research/06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json`
  - `research/06_socratic_steps/socratic_step12_triad/track_a/verify_c5_star8_f16.py`
- **Move 151 `KT-H1` exact Farkas & $\mathbb{F}_7$ circulant closure:**
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h1_crack2a_lift.py`
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/data/kt_h1_results.json`
- **Prior `Crack 2A` `n=4, r=19` theorems & `H_{4,2}` blow-up:**
  - `research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/README.md` (`Thm 143.1`)
  - `research/08_open_exploration/2027-01-01_move144-q5a-noncirc-n4-minrk19-and-q2-d6-nonproduct-quotients/README.md` (`Thm 144.1`)

### Track 2 — `H2` ($D_2 \times D_2$ True-SDP $\Phi_s(G_{43} \boxtimes G_{43})$ + `G_43 ⊠ MELODY_48` + `343v` $C_7^{\boxtimes 3}$ Class B)
- **Move 151 `KT-H2` scripts & certified `G_43`, `K_42`, `Q_H`, `MELODY` data:**
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h2_gadget_pair_bd.py`
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/data/kt_h2_results.json`
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/phase2_audit_repair/REPAIR_CHAIR5_EQUALITY_ARCHITECT.md` (`Thm BD-Fin`, `Prop H2.1`, `Thm R12-Sym`)
- **`MELODY` & $C_7^{\boxtimes 3}$ (`343v`) helpers / exact references:**
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MELODY.md`
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/melody.py`
  - `research/08_open_exploration/2026-12-25_move52-binary-staircase-inflation-and-c7cube-p0loc/m52c_b3_p0loc_c7cube_wick.py`
  - `research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/results/alpha_star_c7cube_m36_rational_cert.json`
  - `scripts/calibration_suite.py` (mandatory `C_5` & `G_27` controls)

### Track 3 — `Ω-4` (`exp206/211` Zero-$t$ $\mathbb{Q}$-Certificates + `Step 16 Thm 16-B3` `DualNPA_2^{tr}`)
- **Exact-$\mathbb{Q}$ zero-$t$ 3-color certificates:**
  - `research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py`
  - `research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py`
  - `research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7cube_le_35_exact_Q_summary.json`
- **Step 16 `Thm 16-B3` (2D core-free subspace packing & 3D `DualNPA_2^{tr}` bridge):**
  - `research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/TRACK1_REPORT.md` (lines `48–112`)
  - `research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md` (lines `20–24`)
  - `research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/TRACK3_REPORT.md` (lines `18`, `85–91`, `123–130`)
  - `research/06_socratic_steps/socratic_step16_triad/verify_step16_tracks1_3.py` (line `227`)
  - `research/08_open_exploration/2026-12-23_move13-all3-doors-wick-bitwise-and-thetalin/door3_thetalin_proof/01_T1_thetalin_proof_attempt.md` (lines `41–89`, Obstruction A3 on lifting `Thm 16-B3`)
- **Critical Vetting Targets (`TRACIAL.md` & `Thm 34-T1.4`):**
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md`
  - `research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md` (lines `22–35`, `56`: `Thm 34-T1.4`, `NPA_2^{tr}(G_{27}^3) >= 356.237799 -> 7.088919 > 7`)
  - `research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track1/S35_1_SOS_SEAL_AND_WE6_RATIONAL.md` (lines `25–28`: exact-rational upgrade of `Thm 34-T1.4`)

### Track 4 — `H3` ($G_{27}$ Positive-Control Decision: Beat `< 9.0` or Prove $\Phi_\theta(G_{27}) = 9$)
- **Move 111 `Class U` foundation & Move 151 `KT-H3` halt receipt:**
  - `research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK3_S3_ASSOCIATIVE_NONPSD.md`
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/scripts/kt_h3_classu_4tensor.py`
  - `research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/data/kt_h3_results.json`
- **Exact $G_{27}$ / Schläfli 27-line & $W(E_6)$ group/orbital builders:**
  - `scripts/calibration_suite.py` (`build_g27()` at lines `49–95`)
  - `research/08_open_exploration/2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/checks/check_track3_opusa_mixed.py` (`_build_we6()` lines `632–680`, coherent algebra `verify_g27_compatibility_and_coherent_psd()` lines `690–1058`)
  - `research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track1_opusa_n1.py` (`_build_we6()` lines `47–75`)
  - `research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track1_opusa_685.py`
  - `research/06_socratic_steps/socratic_step19_blackboard/verify/v_r6_B1_anatomy.py` (lines `1–5`: explicit cubic-surface `a_i, b_j, c_{ij}` double-six labeling)

### Track 5 — Lower Corridor (`> Ocean 3.258858884021`: Ocean $\mathbb{R}^{81}$ Exact `2^{-192}`, Multi-Frame `G_710`/`G_bridge900`, `d6_M1120`, $A_{n-1}^*$, Chiral $d=7$)
- **Ocean `2^{-192}` verifier & Move 101 / Move 118 docs:**
  - `research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md`
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_mass.py` (exact `2^{-192}` integer evaluator)
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_decode.py` & `ocean_adaptive.py`
  - `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/artifacts/ocean_slots.json.xz`
  - `research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/phase1_moves/TRACK3_OCEAN_TWOPHASE_R5HULL.md`
  - `research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track3.py`
  - **`wick`-only pinned binary/JSON Ocean inputs (STRICTLY READ-ONLY — SHA-256 verified matching `ocean_mass.py`!):**
    - `/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/pairpass3/strongest.json` (`sha256: da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e`)
    - `/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/witness/schedule.json` (`sha256: feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c`)
    - `/home/callard/shannon/scratch/phase.GYOdWJKI/atoms.json` (`sha256: d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7`)
    - *(Do NOT modify anything in `phase.GYOdWJKI/`; read from it or symlink inside `/home/callard/shannon/scratch/move152_t5/`.)*
- **Multi-frame `G_710` (`3.260379`) & `G_bridge900` (`3.261308`):**
  - `research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt`
  - `research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/gbridge900_verts.txt`
  - `research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/strike1b_g710_square_forge.cpp`
  - `research/06_socratic_steps/socratic_step19_blackboard/misc/g710_ports.json`
  - `research/06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity/p1_g710_port_anatomy.py`
  - `research/06_socratic_steps/socratic_step19_blackboard/track_h/g710_verts_domred.json` & `gbridge900_verts_domred.json`
  - `research/06_socratic_steps/socratic_step19_blackboard/track_m/theta/g710_verts_theta.json` & `gbridge900_verts_theta.json`
- **High-port `d6_M1120`, all-$n$ permutohedron $A_{n-1}^*$, and chiral $d=7$ (`3,430` / `3,674`):**
  - `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json`
  - `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r12_gluing_loss.md` ($A_{n-1}^*$)
  - `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3430.json` & `decoded_coset_d7_k3_M3430.json`
  - `research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/coset_3430.txt`
  - `research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json` & `d7_h6_3x4_chiral_witness.json`
