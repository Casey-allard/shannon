# {{TITLE}}

| Field | Value |
| :--- | :--- |
| Status | active (set it to closed in `research/campaigns.json` when done) |
| Started | {{DATE}} |
| Question | {{QUESTION}} |
| Builds on | Prior campaigns and files found with `scripts/archive_search.py` (give paths) |
| Assumption it breaks | Which family of the diagnostic map (`memory/WORKING_STATE.md` §2) this avoids, and why earlier attempts there failed |

## Folder layout

Keep everything for this campaign inside this folder (`CONTRIBUTING.md`, "One campaign, one folder"):

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: question, plan, log, claims, closing summary | yes |
| `checks/` | Standalone verifiers, one per claim (see `checks/README.md`) | yes |
| `data/` | Small curated inputs/results the campaign reasons over | yes |
| `runs/` | Agent/compute output. Commit a short `SUMMARY.md` plus pointers, not the exhaust | summary yes; raw output no |
| `artifacts/` | Genuine certificate/witness blobs that must be preserved | only via `git add -f` or a negation |

Repo guardrails (2026-12-22): `.gitignore` already excludes **new** `*.npz`, `*.npy`,
`*.stdout`, `*.stderr`, `*.err`, `*.out`, `*.log`, and `.gitattributes` marks binaries,
so solver scratch and run-exhaust do not bloat the repo. Put big intermediates in
`scratch/` (the gitignored TMPDIR) or outside git, and commit the result and a pointer
to it, not the raw exhaust. See `scripts/repo_layout_check.py` for the repo-wide view.

## Plan

## Log

Dated entries, newest last. Record negative results too.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

What changed in the corridor or in the diagnostic map, and what the next campaign should try.
