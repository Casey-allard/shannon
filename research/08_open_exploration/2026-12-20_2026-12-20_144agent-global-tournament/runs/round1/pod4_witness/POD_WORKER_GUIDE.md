# Pod 4 worker guide (Round 1)

You are one of exactly 23 workers (`p4-w01` … `p4-w23`) in Pod 4 (`pod4_witness`);
the pod lead is `pod4-witness`. **Do not spawn any subagents** and do not call
`subagent`, `subagent_fork`, or `workflow`.

## Mandatory first actions (use the `read` tool, before any other work)
1. `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md`
2. `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (all Buckets 1–28, whole file)
3. `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/POD_WORKER_GUIDE.md` (this file)
4. For the artifact schema also read `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/templates/SUBMISSION_TEMPLATE.json` and `checks/README.md`.

Do not rely on the assignment message as a substitute for those files. Search
prior art in `research/` (read-only) before proposing anything.

## Isolation and write scope
- Round 1 is isolated: **do NOT read other pods' directories** (`pod1_transplant`,
  `pod2_vrana`, `pod3_globald`, `pod5_lean`, `pod6_redteam`) or their outputs.
- Write only inside `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-wNN/`
  (your own directory; `NN` = your worker number). Read-only access is allowed to
  existing repository files, the campaign brief/map/checks/templates, and
  `../data/` and `../common/` inside the pod.
- Do NOT run `git commit`, `git push`, `git switch`, `git restore`. Never modify
  protected paths (`ShannonC7/`, `papers/`, `RESULTS.md`, read-only campaigns,
  historical stages). Never edit `memory/WORKING_STATE.md`, `HANDOFF.md`,
  `PLAN.md`, or the master obstruction map.
- No cross-pod reads before the root's hard sync.

## Environment
- Repository root = your current working directory (contains `research/`, `ShannonC7/`).
  If `pwd` differs, locate the directory containing
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`.
- Always `export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`.
- Run Python as `python3 -B -W error script.py`. Never leave `__pycache__`, `.pyc`
  or compiled binaries behind. Use CPU only (no remote GPU; remote CPU only if
  genuinely needed and allowed, with `CUDA_VISIBLE_DEVICES=""`).
- Local Python 3.15 has `numpy 2.5.4` and `scipy 1.18.1` (no `ortools`).

## Record data staged by the lead in `../data/` (read-only)
All coordinates are elements of Z_7^d; one vector per line, whitespace-separated;
lines starting with `#` are comments. Independence in C_7^{⊠d}: for every two
distinct u,v there is a coordinate j with (u_j − v_j) mod 7 ∈ {2,3,4,5};
equivalently no pair has every coordinate in {u_j−1,u_j,u_j+1} mod 7.

- `seed_d4_108.txt` (d=4, M=108), `seed_d5_367.txt` (d=5, M=367),
  `seed_d6_1109.txt` (d=6, M=1109), `seed_d7_3686.txt` (d=7, M=3686)
- `d7_WIT_STRIKE3_3670_coords.txt` (d=7, M=3670, decoded big-endian base-7 from
  `d7_WIT_STRIKE3_3670.txt`)
- `d8_stage21_12143.txt` (d=8, M=12143, materialized by the lead from the Stage21C1
  catalyst lift; provenance script `../p4-lead/materialize_d8_12143.py`)
- `d8_venn_12119.txt` (d=8, M=12119, extracted from repo JSON)
- `d8_WIT_STRIKE3_12111_coords.txt` (d=8, M=12111, decoded big-endian base-7 from
  `d8_WIT_STRIKE3_12111.txt`)
- `d8_quotient_10633.txt` (M=10633), `d8_chiral_10290.txt` (M=10290),
  `d8_top5404_9996.txt` (M=9996), `d8_func_9009.txt` (M=9009),
  `d8_func_probe_8060.txt` (M=8060)
- `../common/README_DATA.md` repeats provenance. See `../ROSTER.json` for all
  assignments (stay in your lane).

## Exact verification requirement
**Never accept a prose M value without running your own standalone exact
zero-conflict verifier on explicit coordinates.** For M up to ~12143, a fast
exact method is coordinate bitmasks over Python big ints: for each coordinate j
and value a build bitmask B[j][a] of vertices with that coordinate value; for a
vertex u the mask `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])` (minus self)
must be 0. The lead's reference verifier is `../p4-lead/verify_independent_set.py`
but your own dir must contain a **standalone** verifier script (copy or write your
own; do not import from outside your dir). Report sha256 of the exact input file,
parsed/unique counts, duplicate count, out-of-range count, conflicting-pair count,
M, rate M^(1/d), and pass/fail.

## Evidence contract (mandatory; write artifacts early and continuously)
Your directory must contain (unique to you):
- `script.py` — one runnable standalone script (stdlib + numpy/scipy only) that
  recomputes your entire result deterministically and prints JSON to stdout.
- `output.json` — the exact JSON output captured from running `script.py`
  (`python3 -B -W error script.py > captured_output.txt` and a JSON artifact).
- `submission.json` — following `templates/SUBMISSION_TEMPLATE.json`:
  `agent`: `p4-wNN`, `pod`: `pod4_witness`, `subteam`: short area, `claim`,
  `status` from the allowed vocabulary (`computer-assisted (exact arithmetic)`,
  `numerical`, `proved (written proof)`, `refuted`, `conjecture`, `killed`),
  `is_candidate`: false, `gate_passed`: false, `scripts`, `outputs`, `files`,
  `falsifier`, `closed_bucket_check`.
- `README.md` — what is exactly verified/proved, what is only numerical, what
  failed or was killed, exact commands and file provenance.
- Any witness coordinates you rely on (copy into your dir or generate
  deterministically in `script.py`); any loose ends noted honestly.
Never claim an asymptotic upper bound from a finite witness. Only report verified
lower records and exact structural facts.

## Timing / return
Hard-sync target: **2026-12-20 21:43 EST**. Write artifacts early and keep the
final computation bounded and reproducible. Return a concise final answer with
the key exact numbers, pass/fail statuses, and exact paths (no transcript).
