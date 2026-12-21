# Pod 5 (Lean 4 formalizer & lemma library) — Round-1 orchestration

Timeline: `tree=c5f2cc0dd3e255de`, tasks `pod5-lean`, shared task `task-5`.
Pod lead: `pod5-lean`. Workers: `p5-w01` .. `p5-w23` (exactly 23 workers + lead = 24).
Round-1 start 2026-12-20 17:43 EST; hard sync 21:43 EST.

## Scope and safety

- All writes go ONLY under
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/`.
- Each worker writes only inside `workers/<worker-name>/` (plus the lead-owned
  `staging/` build tree and pod-root aggregates are reserved for the lead).
- `ShannonC7/`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`,
  `papers/`, `RESULTS.md`, `memory/`, and all other pods are STRICTLY READ-ONLY.
  Pod 5 does not read other pods before the root's hard-sync signal.
- No `git commit`, `git push`, `git switch`, `git restore`.
- Always `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`; Python with `-B -W error`.
- No `__pycache__`; repository-root `scratch/` must stay empty.
- Workers must NOT spawn any agents.
- No `sorry`, `admit`, custom `axiom`, `native_decide`, `partial`, `unsafe`, or
  metaprogramming tricks in delivered Lean modules. Kernel axioms must stay within
  `{propext, Classical.choice, Quot.sound}`; include `#print axioms <main>` in the
  compile log.

## Staging build

`staging/` is a copy of `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`
and read-only `ShannonC7/*.lean` sources. Lake clones Mathlib v4.32.2 there and
`lake exe cache get` fills the olean cache. The lead owns all `lake build` /
`lake exe cache get` invocations; workers only run `lake env lean` once the
Mathlib cache is ready (marker: `staging/.lake/packages/mathlib/.lake/build/lib/lean/Mathlib.olean`).
If that marker is absent when your draft is ready, finish the non-Lean
deliverables, message the lead, and pause; the lead will message you when ready.

Compile one worker module and capture the exact log:

```bash
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
{
  echo "$ lake env lean $P/workers/p5-wNN/MyModule.lean"
  lake env lean "$P/workers/p5-wNN/MyModule.lean"
  echo "exit_code=$?"
} > "$P/workers/p5-wNN/MyModule.lean.compile.log" 2>&1
```

For Mathlib-only or `ShannonC7.Defs`-importing files this is sufficient.
`ShannonC7.Defs` will be built by the lead before workers compile; do not edit
anything in `staging/`.

## Required worker deliverables

Every `workers/<name>/` directory contains:

1. `submission.json` — machine-readable, template fields:
   agent, pod=`pod5_lean`, subteam (assignment family), claim, status (exact
   repository vocabulary: `proved (Lean)`, `proved (written proof)`,
   `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`,
   `killed`), is_candidate=false, gate_passed=false, scripts, outputs, files,
   falsifier, closed_bucket_check.
2. One `.lean` file (compilable) and its exact compile log
   `<filename>.compile.log` with command line, output, `exit_code=0`, and
   `#print axioms` evidence.
3. `README.md` — what is proved in Lean, what is only documented/inventory,
   what (if anything) failed or was killed.
4. Inventory workers additionally write `inventory.json` in the schema below.

Inventory schema (`inventory.json`):

```json
{
  "worker": "p5-wNN",
  "modules": [
    {
      "module": "ShannonC7.X",
      "path": "ShannonC7/X.lean",
      "lines": 123,
      "declaration_counts": {"def": 1, "theorem": 2, "structure": 0},
      "key_definitions": [
        {"name": "ShannonC7.foo", "kind": "def", "signature": "foo : ...",
         "summary": "short description"}
      ],
      "key_theorems": [
        {"name": "ShannonC7.bar", "kind": "theorem", "statement": "...",
         "summary": "short description"}
      ],
      "reusable_for": ["candidate reduction ...", "..."],
      "notes": "duplicates / caveats / heavy compile cost"
    }
  ],
  "cross_module_notes": "..."
}
```

For giant data/lower-bound modules do not enumerate all 20k declarations:
record the module's role, public entry theorems (from `ShannonC7/Main.lean` and
module headers), counts via `grep -cE '^(theorem|lemma|def|structure|abbrev)'`,
and the data/table definitions that a future formalization would reuse.

## Verification vocabulary

- A claim is `proved (Lean)` only when the `.lean` file compiles and the log
  shows `exit_code=0` with only allowed axioms for the named theorem.
- Exact numeric identities verified by Lean `decide`/`norm_num` over `ℕ`/`ℚ`
  may be labelled `proved (Lean)` (pure kernel computation is allowed; no
  `native_decide`).
- Inventory entries are `proved (Lean)` only if citing an existing compiled
  theorem name; otherwise the inventory summary is documentation, not a new
  proof.
