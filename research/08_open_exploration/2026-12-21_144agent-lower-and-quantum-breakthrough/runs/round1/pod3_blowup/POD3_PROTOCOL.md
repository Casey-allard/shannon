# Pod 3 protocol — composition, blow-up and asymptotic lift engine

Timeline: tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`.

**Round-1 isolation.** Pod 3 may read ONLY: the campaign protocol files
(`COMMON_BRIEF.md`, `TARGETS.md`, `WITNESS_FORMAT.md`, `seeds/`, `templates/`,
`checks/README.md`), the full master obstruction map, public repository sources
outside the 2026-12-21 campaign, and files inside `runs/round1/pod3_blowup/`.
Do NOT read or write `runs/round1/pod1_lower_records`, `pod2_torus_highd`,
`pod4_quantum_alpha`, `pod5_lean`, `pod6_verifier` or the old
`2026-12-20_2026-12-20_144agent-global-tournament/` as current evidence. The
old tournament is read-only external history only; do not copy changing files
as evidence.

**Write scope.** Each worker writes ONLY under
`runs/round1/pod3_blowup/agents/<agent-name>/`. The lead writes
`ROSTER.json`, `POD_REPORT.md/json`, `POD3_PROTOCOL.md`, `common/`, `refs/`.

**Environment (every invocation).**
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No package installs, no OR-Tools, no GPU, no git, no `__pycache__`/`.pyc`,
no compiled binaries. Put temporary files under `/tmp`, not in the repo.

**Exact baseline.** `B = 32588407547461085 / 10^16` (the audited d=700
checkpoint `3.2588407547461085`). A discrete witness of size `M` in dimension
`d` beats it iff the exact integer inequality `M * 10^(16*d) > 32588407547461085^d`
holds. Never use floats for a record claim. For product lifts the exact size is
the product of factor sizes and the exact dimension is the sum of dimensions.

**Witness JSON.** Follow `WITNESS_FORMAT.md` exactly. Discrete `Z7^d` witness:
kind `discrete_z7`, integer points in `[0,6]^d`, claimed_M == len(points) ==
distinct count. Rational torus witness: kind `continuous_torus`, every
coordinate a rational string `"p"` or `"p/q"` (no floats), `0 <= x < 7/2`,
pairwise cyclic L-infinity >= 1. File name
`<agent>-<kind>-d<D>-M<M>-v1.json` under the agent directory; include sha256 in
`submission.json`/README.

**Compact generators.** If a lift is too large to materialise as a JSON point
list (say > 200,000 points), store a compact deterministic generator
(parameters, factor witness ids/hashes, expansion formula, ordered encoding of
coordinates) plus a runnable verifier that streams points/hashes and verifies
independence by an exact block lemma or full exact check. Label explicitly
`"representation": "compact_generator"`, never pretend it is a materialised
witness. For products of independent sets the block lemma is exact: a pair of
concatenations is independent iff some factor pair differs by cyclic distance
>= 2 in some coordinate; if every factor set is independent, every two distinct
product words are independent.

**Required files per worker.**
1. `README.md` — what was done, exact commands, results, limitations.
2. `submission.json` — fields from `templates/submission_template.json` plus
   `"pod": "pod3_blowup"`, `"agent"`, `"claim"`, `"status"` (one of the allowed
   statuses; use `computer-assisted (exact arithmetic)` for exact witnesses,
   `killed`/`refuted` for falsifiers), `"scripts"`, `"outputs"`, `"files"`,
   `"falsifier"`, `"closed_bucket_check"`, and `"witnesses"` (list of
   `{path, sha256, d, M, kind, beats_baseline, representation}`), plus
   `"kill_records"` if any.
3. Runnable deterministic script(s) and captured exact output JSON/log in the
   agent directory.
4. Every valid lift: explicit witness JSON or compact generator + verifier.
   Every rejected family: exact kill/falsifier record (what failed, at which
   explicit pair, exact distance/conflict).

**Seed files.** `seeds/d4_M108.txt`, `d5_M367.txt`, `d6_M1118.txt`,
`d7_M3686.txt`, `d8_M12143.txt`; parsers must ignore blank and `#` comment
lines. d6 has one comment line, d8 has two.

**Two exact checks expected for every materialised discrete witness.** (i)
big-integer bitmask/box parity method (e.g. mark the 3^d closed neighborhood of
each point in a Python int or exact structure); (ii) independent direct
cyclic-coordinate Chebyshev loop. Continuous torus: exact `fractions.Fraction`
cyclic distance.

**Reporting.** Reply with: status, exact absolute/relative paths, witness ids
and sha256, exact dimension/size, exact relation to baseline and vartheta,
what was killed, blockers, and any lesson for Round-2 lifting of new Pod 1/2
records.
