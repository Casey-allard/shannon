# Supplement to "Combining Anthropic's proof of VP ≠ VNP with OpenAI's spectral flats"

Stefan Szeider, version 1, November 2026. The note itself (`vpvnp_note.pdf`) is a separate file of the same Zenodo record.

## Contents

- `vpvnp_numbers.py`: recomputes the derived numbers of the note and rechecks the counts, hashes and log values that the note and this README take from files. It ends with `ALL OK`.
- `combined/`: the Lean project, without build products.
  - `Nc/`, `Ov/`, `NS1/`, `Paper/` (319 files): 319 of the 323 modules of Anthropic's development (repository `anthropics/formal-math`, folder `vp-vnp`, commit `11b6c7e3c927df2658f513b6b68ea7f8929c62c5`), all except the four top-level files `Paper.lean` (a list of imports), `Statement.lean`, `Challenge.lean` and `Solution.lean`, ported to Lean 4.34.1 and Mathlib `d13f23b723b8a846827a245b89c10fc7d3f11612`. Every changed line is listed in `PORTING.md`.
  - `OAI/` (93 files): OpenAI's definitions that the bridge needs (repository `openai/math`, folder `lean`, commit `3344da59991ed94f9ba711217b29c1d760badfa6`), copied byte for byte (`NOTICE_OAI.md`).
  - Our files: `Bridge/CaseOne.lean` (the bridge `Bridge.caseOne_of_flats`), `Explicit/Thresholds.lean` (Anthropic's thresholds stated as numbers), `Combined/Main.lean` and `Combined/AllSizes.lean` (the bounds with OpenAI's flats as a hypothesis), `cluster_step/Combined/Final.lean` (the ten final theorems without hypothesis, which compile inside OpenAI's library, see below). The files `Bridge/Axioms.lean`, `Explicit/Axioms.lean`, `Combined/Axioms.lean` and `Combined/DefCone.lean` print axioms and declarations. `Combined/Deps.lean` walks the kernel terms of the four bounds of `Combined/AllSizes.lean` and lists the ported modules they use (output in `DEPS.txt`).
  - `cluster_logs/`: job scripts, results and axiom output of the two compilations of `Final.lean` (Slurm jobs 962038 and 962912, the second with all ten theorems), and Lake's full log and the progress log of job 962912 (`combined2_build.log`, `combined2_progress.log`).
  - `PORTING.md`, `porting_reasons.txt`, `port_diff.py`, `statement_diff.py`: the list of changed lines and the scripts that classify them against the original files. `CHECKS.txt` and `PROGRESS.md` are the working logs of the port.
  - `LICENSE_ANTHROPIC`, `NOTICE_ANTHROPIC`, `LICENSE_OAI`, `NOTICE_OAI.md`: licenses and notices of the two developments.
- `stage1_logs/`: result, axiom output, job script, Lake's full log (`build.log`) and progress log (`progress.log`, one line every five minutes with the module count and the memory counter) of the build of OpenAI's library (Slurm job 943519).
- `anthropic_build_logs/`: result, job script (`build.sbatch`), `OurAxioms.lean` and the two axiom outputs of our build of Anthropic's original development at the pinned commit (Slurm job 961395). This build shows that the original compiles at that commit, it is the source of the count of 323 modules, and `axioms_ours.txt` shows that its flat-case theorems use no axioms other than `propext`, `Classical.choice` and `Quot.sound` (`axioms_theirs.txt`: the same for the theorems of its `Solution.lean`).
- `MANIFEST.txt`: SHA-256, size and path of every other file.

## Requirements

- The script: [uv](https://docs.astral.sh/uv/) with Python 3.10 or later, no packages.
- The Lean builds: [elan](https://github.com/leanprover/elan), which installs the toolchain named in `combined/lean-toolchain` (Lean 4.34.1), git, and network access for the Mathlib cache.
- The full check (level 2 below): a machine with many cores, about 256 GB of memory and about 150 GB of disk.

## Running the script

```
uv run vpvnp_numbers.py
```

It prints one line per check (place in the note or README, printed value, computed value, `ok` or `FAIL`) and ends with `ALL OK`, or with exit code 1 if a check fails. The script does not read the note. The printed values are copied into it by hand and were compared with the PDF by reading. It includes three negative controls (planted errors that must be detected), one of which passes a wrong printed crossover through the same comparison as the real check and requires it to fail. It ran in under one second on an Apple M5 on November 28, 2026.

With a clone of Anthropic's repository at the pinned commit, the script also recounts the 323 modules of the original and the 43 changed lines in 17 files by a line-by-line comparison:

```
git clone --filter=blob:none --no-checkout https://github.com/anthropics/formal-math.git
git -C formal-math sparse-checkout set vp-vnp
git -C formal-math checkout 11b6c7e3c927df2658f513b6b68ea7f8929c62c5
uv run vpvnp_numbers.py --original formal-math/vp-vnp
```

We ran this comparison on November 28, 2026 against a clone at the pinned commit with no local changes. It found 43 changed lines in 17 files, 72,705 lines in the original versions of the 319 files and 323 modules in the original, of which the four top-level files named above are not ported, and the run ended with `ALL OK`.

Counting rules: changed lines are counted on the larger side of each difference hunk, with a hunk shared by two declarations counted for each in `PORTING.md`, modules are counted as compiled `.olean` files (18,768 and 323) or as Lake "Built" lines (324), and line counts include comments and blank lines.

## Building the Lean project

Level 1, the bounds with OpenAI's flats as a hypothesis. In `combined/`:

```
lake exe cache get
lake build
lake env lean Combined/Axioms.lean
```

The default target `Combined` builds the 93 OpenAI files, the ported modules, the bridge and the theorems of `Combined/Main.lean` and `Combined/AllSizes.lean`, in which the hypothesis `hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d` stands for OpenAI's theorem on spectral flats. The last command prints the axioms. The local build was not timed as a single run. The time of about 20 minutes in the header of `cluster_step/Combined/Final.lean` is therefore an estimate, not a measurement. The dependency walk runs with `lake env lean Combined/Deps.lean`.

Level 2, the final theorems without hypothesis, inside OpenAI's library:

1. Clone and build OpenAI's library at the pinned commit. In job 943519 (node b501, 64 CPUs and 256 GB allocated) the build step took 57,818 seconds and the job 16 hours 15 minutes of wall time. The last 170 modules took about 10 of the 16 hours and the last 70 about 7.5 hours (`stage1_logs/progress.log`), so the time does not scale with the number of cores. After the build, 18,768 compiled modules of OpenAI's library were present and the tree took 141 GB of disk. The job's cgroup memory counter, file cache included, peaked at 228 GB of the 256 GB allocated. Resident memory was not measured. Each of these figures is a single measurement (`stage1_logs/result.txt`, `stage1_logs/build.sbatch`). The tree built by job 943519 is at commit 3344da59991ed94f9ba711217b29c1d760badfa6 with no local changes (checked on the cluster on 2026-11-28 with `git rev-parse HEAD` and `git status --porcelain`); the job's own log does not record the commit. The warnings at the start of `stage1_logs/build.log` concern package checkouts under `.lake/packages`, not this tree.
   ```
   git clone https://github.com/openai/math.git openai-math
   git -C openai-math checkout 3344da59991ed94f9ba711217b29c1d760badfa6
   cd openai-math/lean
   lake exe cache get
   lake build +OAI.Hierarchy.PrimeFlats +OAI.Hierarchy.PaperBounds
   ```
2. Copy from `combined/` into `openai-math/lean/`, at the same relative paths: `Nc/`, `Ov/`, `NS1/`, `Paper/`, `Explicit/Thresholds.lean`, `Bridge/CaseOne.lean`, `Combined/Main.lean`, `Combined/AllSizes.lean`, and `cluster_step/Combined/Final.lean` as `Combined/Final.lean`. Do not copy `OAI/`: its files are identical to the ones in the clone.
3. Append the `lean_lib` entries printed in the header of `cluster_step/Combined/Final.lean` (libraries `Ov`, `NS1`, `Nc`, `Paper`, `Explicit`, `Bridge`, `Combined`) to `openai-math/lean/lakefile.lean`.
4. Build and print the statements and axioms:
   ```
   lake build +Combined.Final
   lake env lean Combined/Final.lean
   ```
   In job 962912 the build took 810 seconds on 32 CPUs, compiled 324 modules and rebuilt no module of OpenAI's library or of the packages. The second command prints nine of the ten statements with their axioms (all but `flats_every_field`). The job printed all ten with a file that imports `Combined.Final` (`CombinedCheck.lean`, written by `cluster_logs/combined2.sbatch`), and its output is `cluster_logs/combined2_axioms.txt`: the ten statements and, for each, the axioms `propext`, `Classical.choice` and `Quot.sound`. The counts in `cluster_logs/combined2_result.txt` (324 built, 0 rebuilt, 0 `sorry` warnings) were computed by the job script from Lake's log `cluster_logs/combined2_build.log`, and the numbers script recomputes them from that log. The figures of step 1 come from `stage1_logs/result.txt` (times, disk, memory, module count) and `stage1_logs/progress.log` (the last modules), and Lake's log of that build is `stage1_logs/build.log`. The job logged the SHA-256 of seven of the compiled files (`cluster_logs/combined2_result.txt`), and the script compares them with the files of this supplement.

Messages that are expected:

- `combined/CHECKS.txt` step 4b ends `NOT OK` because `port_diff.py` flags the one changed line of `Nc.Approximates`, by design.
- Anthropic's original build prints 5 `sorry` warnings from `Challenge.lean`, as its README says (`anthropic_build_logs/result.txt`).
- The local build of level 1 prints about 1,400 warnings, mostly deprecations. In `cluster_logs/combined2_build.log` 1,428 lines start with `warning:`, 1,327 of them about deprecations.

## What is checked by a machine

- In one Lean environment (level 2): the ten theorems of `cluster_step/Combined/Final.lean`, among them `Combined.perm_all_every_field` (Theorem 1 of the note), `Combined.hc_all_every_field`, `Combined.perm_approx_all_every_field`, `Combined.hc_approx_all_every_field` and `Combined.flat_every_field`, each with no axioms other than `propext`, `Classical.choice` and `Quot.sound`, and without `sorry`.
- The docstring of `hc_approx_all_every_field` in `Final.lean` is labeled A3 and should read A4. It is a comment only and was left unchanged because the build job logged the SHA-256 of the file.
- By the script: the arithmetic of Section 3 of the note in exact integers and fractions, the module, line and file counts of Section 4 against the files and the tables of `PORTING.md`, the values quoted from the job logs, the identity of seven of the files compiled in job 962912 (our five, `Nc/Rate/Defs.lean` and `Nc/Flag/Cases.lean`) with the files here, and the presence of each of the m² variables in the m × m permanent for m = 1 to 6. A passing run is evidence that the values typed into the script agree with these files, not a proof of anything else.
- By `Combined/Deps.lean` (output `DEPS.txt`, whose counts the script rechecks): a walk through the types and proof terms of the four bounds of `Combined/AllSizes.lean` (`perm_all`, `hc_all`, `perm_approx_all`, `hc_approx_all`), which take OpenAI's flats as a hypothesis. They use 64 of the 319 ported modules and no module of the contracting case (Appendices F to K of Anthropic's paper), whereas the same walk finds all 197 modules of the contracting case in the proof of Anthropic's main theorem `Paper.thm_allfields`.
  - A module of the contracting case is one of the 20 modules under `Paper/` whose header names a section of Appendices F to K, or one of the 177 ported modules that are in the import closure of those 20 and not in the import closure of the 15 modules under `Paper/` of Appendices A to E. A module imported by both sides counts as not contracting.
  - The walk computes the closure of a theorem with the rules of `#print axioms` (the type of every constant, the value of every definition, theorem and opaque constant, and the constructors of every inductive type). A module counts as used if one of its constants is in the closure.
  - Two controls: the same walk finds all 197 modules of the contracting case in the proof of `Paper.thm_allfields`, and for each theorem the axioms that the walk collects are the axioms that `#print axioms` prints (both in `DEPS.txt`).
  - The result extends to the four final bounds of `Final.lean`. Each of them applies one of the four bounds to `flats_every_field`, whose proof is an application of OpenAI's theorems `OAI.Hierarchy.prime_flats` and `OAI.Hierarchy.UnboundedPrimeFieldFlats.all_dimensions`. OpenAI's library was compiled in job 943519 in a tree that, as job 962912 found, contains none of Anthropic's modules, and job 962912 rebuilt no module of that library (`cluster_logs/combined2_result.txt`), so no module of OpenAI's library imports a module of Anthropic's.
  - `DEPS.txt` was produced on November 28, 2026 with `lake env lean Combined/Deps.lean` in the project of level 1 (Lean 4.34.1, the toolchain of `combined/`) on an Apple M5. The file has no header.
  - Limits: the assignment of modules to the contracting case is ours, from the file headers and Table 1 of the paper. The walk was run in the project of level 1, not on the final theorems in OpenAI's library, and it says nothing about OpenAI's proof of the flats or about the printed proofs of the papers.

## What is not

- That the Lean definitions in the statements (`Nc.Computes`, `Nc.IsStep`, `Nc.genPerm`, `Nc.genHC`, `Nc.Approximates`, `Paper.Flat`) match their description in words in the note, the five `Nc` definitions in Section 1 and `Paper.Flat` in Section 2. Referee models read the five `Nc` definitions against the text of Anthropic's paper, and one compared Theorem E.11 and Definition 1.3 with the pages of its PDF (Disclosure of the note). The ported `Nc.Approximates` differs from Anthropic's original in one line, in the coefficient notation (`PORTING.md`).
- The theorems quantify over fields in the lowest universe (`K : Type`).
- Mathlib was taken from its precompiled cache and not rebuilt by us.
- No second kernel (lean4checker, Comparator, nanoda) was run on the result.
- The logs in `cluster_logs/`, `stage1_logs/` and `anthropic_build_logs/` are records of our runs. Level 2 repeats them.
- The count of m² gates in Section 3 of the note is elementary and not proved in Lean. The weaker count of m gates is proved in Lean (`Combined.card_vars_le` with `Combined.le_card_vars_genPerm`).
- We did not read the proofs of the two developments. It is stated on page 11 of Anthropic's paper: "The proofs in this paper were found and written by AI. No human mathematician has checked the proofs." OpenAI's paper contains no statement on how its proofs were found or checked.

## License

- The note and this README: CC BY 4.0.
- `vpvnp_numbers.py`: MIT License (see its header). `combined/port_diff.py` and `combined/statement_diff.py` are under the MIT License like `vpvnp_numbers.py`.
- Our Lean files (`Bridge/`, `Explicit/`, `Combined/`, `cluster_step/`, `Bridge.lean`) have Apache-2.0 headers, the license of the two developments they build on.
- The files ported from Anthropic's development keep their Apache-2.0 headers. `LICENSE_ANTHROPIC` and `NOTICE_ANTHROPIC` are copies of `vp-vnp/LICENSE` and `vp-vnp/NOTICE`.
- OpenAI's 93 files in `combined/OAI/` are unchanged copies under Apache-2.0, and `LICENSE_OAI` is a copy of `lean/LICENSE` of the pinned commit.
