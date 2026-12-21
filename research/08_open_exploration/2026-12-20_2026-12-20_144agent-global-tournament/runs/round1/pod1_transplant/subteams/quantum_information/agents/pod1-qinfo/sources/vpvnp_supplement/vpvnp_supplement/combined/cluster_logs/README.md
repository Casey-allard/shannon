# Cluster step of 2026-11-27

Slurm job 962038 (node b501, 32 CPUs, 20 min): `Combined.Final` compiled inside a copy of the tree built by job
943519 (OpenAI `lean/` at commit 3344da5, Lean 4.34.1). 323 modules of ours built, 0 modules of OpenAI's library or
of packages rebuilt, no network access, no `sorry` warning. Files: `combined_result.txt`, `combined_axioms.txt`
(statements as elaborated and axioms), `combined.sbatch`.

The file compiled in the job is `cluster_step/Combined/Final.lean` as of commit daa413e (sha256 1ede28b8...). After
the job, only a comment in its header was corrected: the `lean_lib` entry for `Combined` needs the roots
`Combined.Main` and `Combined.Final` (the job used that entry; with `Combined.Final` alone Lake does not build
`Combined.Main`). The Lean code of the file is unchanged.

# Second cluster step, 2026-11-27

Slurm job 962912 (node b501, 21 min): the current `cluster_step/Combined/Final.lean` with `Combined/AllSizes.lean`,
compiled in a copy of the same tree. 324 modules of ours built, 0 others rebuilt. Ten theorems, all with axioms
propext, Classical.choice, Quot.sound; the four new ones (`perm_all_every_field`, `hc_all_every_field`,
`perm_approx_all_every_field`, `hc_approx_all_every_field`) state the bound for every m >= 2 without a threshold
and without a flat hypothesis. Files: `combined2_result.txt`, `combined2_axioms.txt`, `combined2.sbatch`.
