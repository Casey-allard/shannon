# GitHub Audit — `Casey-allard/shannon` at `origin/main` (`bb2c058`)

**Task:** task-4 (github-auditor). **Audit time:** 2026-12-16, ~14:45–15:30 ET.
**Baseline:** local `main` = `6b8fddc` (2026-12-14 20:14:31 ET); `origin/main` = `bb2c058` (2026-12-16 14:20:50 ET); `git ls-remote origin refs/heads/main` confirms `bb2c0583495cc95abd3dc270462d2bb3309b81dc`. Working tree clean, 0 untracked.
**Conventions:** `path:line` = file content at `origin/main` (some of these docs do not exist in the local pre-pull tree). "API" = GitHub REST via authenticated `gh` on the date above; UTC timestamps from the API are shown as ET (UTC−5) unless marked Z. No git state was changed; this file is the only write.

## Bottom line

1. The GitHub side is real, public and live: 1 branch (`main`), 373 commits, 1 tag, 1 release, 3 merged PRs, 0 issues, 1 star. Single author; no CI, no license.
2. `origin/main` is a **clean fast-forward** from local: `6b8fddc` is the merge-base, 69 commits ahead, 0 behind, 0 merges in the range. With the current clean tree, a fast-forward would not conflict.
3. The range is overwhelmingly raw Step 16–20 research material: 1222 of 1229 changed files and 791,412 of 791,918 added lines are under `research/`. Only 5 existing docs changed, plus 2 new entry docs (`CLAUDE.md`, `docs/HANDOFF_CLAUDE_STEP19.md`).
4. The docs' entry points are **partly stale**: `CLAUDE.md`, the HANDOFF, README and RESEARCH_CHRONICLE all stop at Step 18; Step 19–20 state is only in `memory/WORKING_STATE.md` (esp. lines 335–380) and `docs/OPEN_PROBLEMS.md` §8. The HANDOFF is still titled "Step 19 / Stage 42".
5. The main coherence defect is **not** broken links (351 relative links tested, 0 broken) but the stale frontier narrative and tooling that depends on `/home/callard/shannon` paths plus an index and venv that are not in the repo.
6. One briefing number needs correction: 1224 is the number of **added** files; `git diff --shortstat` says **1229 files changed** (+791,918 / −26; 1224 A + 5 M). GitHub's compare API confirms 69 commits but caps its file list at 300 and returns null totals.
7. The release/tag is a Nov-28 archive snapshot 364 commits behind; GitHub Pages is stale (built Dec 8) and its API status is `errored`; PRs #1–#3 are historical (Dec 10, pre-range), self-merged, and contain superseded lower bounds.
8. Do not conflate the Lean lower bound `3.258840066218353` with the audited computational C23 checkpoint `3.2588407547461085` (a 16-dp truncation of `3.258840754746108517194270523056`). Only the former is kernel-checked; the latter is a Tier-II computation.

## 1. Repo identity, branches, tags, release, GitHub Pages

**API snapshot** (`GET /repos/Casey-allard/shannon`, 2026-12-16):

- full_name `Casey-allard/shannon`; public; fork=false; archived=false; default_branch=`main`; created 2026-11-27T17:05:57Z; pushed_at 2026-12-16T19:20:51Z (14:20:51 ET).
- description "Lean formalization of a proof for the Shannon 7-cycle problem"; homepage `https://casey-allard.github.io/shannon/`; language Lean; topics []; license **null**; 1 star, 1 watcher, 0 forks; has_issues true, has_wiki false, has_discussions false, has_pages true.
- size 600,290 KB (~600 MB). Local clone: `.git` 597 MB, checkout 1.3 GB total; 9,031 tracked files at origin/main (7,807 at 6b8fddc); 107 tracked files > 1 MB.
- 373 commits total (`git rev-list --count origin/main`; GitHub commits API Link last page = 373; first `cffd250` 2026-11-27T17:05:58Z). Local `6b8fddc` is #304; 69 commits follow it.
- contributors: Casey-allard 372 + web-flow 1 (the three merge commits). All 69 commits in the range have author `Casey <caseyallard@hotmail.com>`.
- languages (API): Lean 53.1 MB, Python 50.7 MB, C++ 4.67 MB, CUDA 1.67 MB, Shell 0.23 MB, TeX 0.20 MB. This is a Lean + Python research checkout, not a Lean-only artifact.
- No `.github/` directory (no CI/workflows), no `.gitattributes`/LFS, no requirements.txt/pyproject.toml/environment.yml anywhere in the tree.

**Branches.** The branches API returns exactly one: `main` at `bb2c058…`, `protected: false` (the protection endpoint returns 404 "Branch not protected"). The PR head branches (`research/c7-…`) are gone from the branch list after merge. There are 3 merge commits in all of history (`git rev-list --merges --count origin/main` = 3), all from Dec 10; **none** in the 69-commit range.

**Tags and release.** One tag: `snapshot-2026-11-28` → commit `65f0e8a` (9th commit; 2026-11-27 17:15:09 ET, "Milestone M1 (LowerFrontier): certify pure-kernel d=620 C7 lower bound 3.258835618853760"), **364 commits behind** `origin/main`; the ref object is a commit, so it is a lightweight tag. One release: `snapshot-2026-11-28`, name "Source snapshot 2026-11-28 (archive only)", published 2026-11-28T21:27:56Z, prerelease=false, **0 assets**. Its body says "This is not a versioned release. It is a source snapshot of `main` at `65f0e8a…` … it is not marked as the latest release." API `/releases/latest` nevertheless returns it because it is the only release. Treat it as an archive artifact from day 2, not current documentation.

**GitHub Pages.** `GET /repos/.../pages` → `status: "errored"`, `build_type: legacy`, source main /, https_enforced true, url `https://casey-allard.github.io/shannon/`. The site answers HTTP 200 today but `last-modified: Tue, 08 Dec 2026 05:00:17 GMT` (title "Shannon Capacity of the 7-Cycle … in Lean 4 | shannon") — it predates all 69 new commits. Do not use it for current status; the repository `homepage` field points at it.

## 2. Pull requests #1–#3 and the (absent) issue tracker

All three PRs are by `Casey-allard`, target `main`, are closed, and are `merged: true` with a two-parent merge commit in `main`'s ancestry. There are **no reviews, no review comments and no issue comments** (`pulls/{n}/reviews` and `issues/{n}/comments` return `[]`; the PR objects report comments=0, review_comments=0), and no branch protection. They were self-merged within seconds to minutes of opening.

| # | Title | Head branch | Created → merged (ET, Dec 10) | Head → merge SHA | Commits | Files | +/− |
|---|---|---|---|---|---:|---:|---|
| 1 | Certify the new 700-coordinate C7 lower bound and advance the exact-capacity lab | research/c7-stage26-successor-20261210 | 12:40:10 → 12:40:19 | d2d3938 → 19acfa5 | 26 | 234 | +30,337 / −7 |
| 2 | Certify a stronger C7 lower bound and collective geometry results | research/c7-cycle4-20261210 | 13:05:14 → 13:05:29 | 4fa855a → 1dc30e7 | 1 | 54 | +5,860 / −11 |
| 3 | Improve the unrestricted C7 lower bound and certify observer packing results | research/c7-cycle5-20261210 | 13:48:38 → 13:57:31 | 454310c → 2a748f6 | 2 | 71 | +5,757 / −12 |

Merge topology (verified in git): `19acfa5` parents = `09bb3ac d2d3938`; `1dc30e7` = `19acfa5 4fa855a`; `2a748f6` = `1dc30e7 454310c`. All three are ancestors of `origin/main` and predate local HEAD by four days. The three merge commits are the only merges in the repository.

**What the PR bodies claimed (all historical).** #1's first line puts the lower bound at **3.258840750512030026069398059684**; #2 at **3.258840750715091243438808121824**; #3 at **3.258840750758974434095161047464**, "approximately 4.39 × 10⁻¹¹" above the preceding endpoint, with the unrestricted upper endpoint still Lovász. The current tip quotes **3.258840754746108517194270523056** (README:15; README:101): all three PR numbers are superseded by later Stage 26 cycles. PR #1 also reports a Lean bridge at 3.258840750499006377651695167198 and a one-role endpoint 3.258840750499041103495688991451; PR #2 says "A complete physical Lean bridge for the new endpoint remains a formalization milestone"; PR #3 says earlier endpoints now have a complete physical proof. Treat the bodies as provenance reading, not current state.

**Issues.** `search/issues?q=repo:Casey-allard/shannon is:issue` → `total_count: 0`; `open_issues_count: 0`. GitHub issue numbering is consumed by PRs #1–3 only. There is no bug tracker and no public discussion; "open problems" means `docs/OPEN_PROBLEMS.md`, not GitHub Issues. There is no CI, so "merged" carries no CI evidence.

## 3. Divergence: local `6b8fddc` → `origin/main` `bb2c058`

### 3.1 Fast-forward check (all positive)

- merge-base = `6b8fddcaacd5efca3036b684926764df111438f3` = local HEAD → `git merge-base --is-ancestor 6b8fddc origin/main` is true.
- `git rev-list --count 6b8fddc..origin/main` = **69**; `origin/main..6b8fddc` = **0**; `--merges` in range = **0**; the 69 form a linear chain.
- `git status --short` = empty; 0 untracked; `git status --ignored --short` = empty. No local modifications and no colliding untracked paths.
- A fast-forward (`git merge --ff-only origin/main`) is therefore safe at the filesystem level. (Not run, per instructions.) There is nothing local-only to preserve.
- `git ls-remote origin refs/heads/main` returns `bb2c058…`; the fetched ref is current. `git rev-parse --is-shallow-repository` = false: full history present.

### 3.2 Diff totals — one correction to the briefing

`git diff --shortstat 6b8fddc origin/main`: **1229 files changed, 791918 insertions(+), 26 deletions(-)**. `--name-status` = **1224 A + 5 M**, 0 D; `--diff-filter=A --shortstat` = 1224 files, 791,584 insertions.

**So "1224 files changed" is the added-file count; the correct sentence is "1229 files changed (1224 added, 5 modified), +791,918 / −26".** GitHub's compare API confirms the 69/0 counts (`status: ahead`, ahead_by 69, behind_by 0, total_commits 69), but its `files` array is capped at 300 and `additions` / `deletions` / `changed_files` come back `null` for a diff this big; use local git for totals.

### 3.3 Where the diff is

| top-level | files | added | deleted |
|---|---:|---:|---:|
| research/ | 1222 | 791,412 | 0 |
| docs/ | 4 | 279 | 18 |
| CLAUDE.md (new) | 1 | 54 | 0 |
| memory/ | 1 | 166 | 7 |
| README.md | 1 | 7 | 1 |
| **total** | **1229** | **791,918** | **26** |

New research directories (all under `research/`, none before local HEAD): `socratic_step16_triad` 49 files / +237,738; `socratic_step17_theta_tr_c7` 9 / +1,792; `socratic_step18_c7_head_to_head` 31 / +10,717; `socratic_step19_blackboard` 1,123 / +539,955; `socratic_step20_theorists` 10 / +1,210. New docs: `CLAUDE.md` and `docs/HANDOFF_CLAUDE_STEP19.md`. No deletes, no renames, no new top-level directory.

Volume is artifact-dominated: CNF 11 files / 395,922 added lines; JSON 162 / 239,611; TXT 259 / 71,004; Python 388 / 40,711; Markdown 126 / 28,528 (md = 3.6% of inserted lines). The top 10 files alone account for 615,502 lines = **77.7%** of all insertions; the largest is `research/06_socratic_steps/socratic_step19_blackboard/r6_spectrum/cnf/shadow_n3_C5cube.cnf` at 199,844 lines, then two JSON certificates at 117,177 and 102,915 lines. Raw line counts are not a measure of progress.

### 3.4 Timeline and cadence

- Window: 2026-12-14 22:06:54 ET (`2bbf36b`, Step 16) → 2026-12-16 14:20:50 ET (`bb2c058`) = 40 h 14 min for 69 commits.
- By ET day: Dec 14 = 2, Dec 15 = 42, Dec 16 = 25. Busy hours: Dec 15 17:00–17:59 (10 commits); Dec 16 01:00 (7); Dec 16 02:00 (6); Dec 15 21:00 (6); Dec 15 16:00 and 19:00 (5 each). One quiet gap: 02:32 → 09:25 ET on Dec 16 (6 h 53 min).
- Local HEAD (20:14 Dec 14) → first new commit `2bbf36b` (22:06 Dec 14): 1 h 52 min.
- Handoff commit `452a38b` is 00:37 Dec 15; 65 commits follow it. 56 commit subjects contain "Step 19"; the last 6 contain "Step 20" (`bcb7966` → `bb2c058`, 10:44–14:20 Dec 16).
- All 69 commits are single-author, linear, and message-attributed to steps/rounds. API `pushed_at` 19:20:51Z is one second after the last commit's author date → the tip is exactly what was last pushed.
- The chronology is a session log (many incremental "rN" commits), not a curated release hierarchy; expect overlapping and dead-end claims across adjacent commits.

## 4. Changed docs and the (now ambiguous) canonical reading order

### 4.1 What changed (line counts 6b8fddc → origin/main)

| file | status | +/− | lines |
|---|---|---:|---:|
| CLAUDE.md | new | +54 | 0 → 54 |
| docs/HANDOFF_CLAUDE_STEP19.md | new | +118 | 0 → 118 |
| memory/WORKING_STATE.md | M | +166 / −7 | 221 → 380 |
| docs/BREAKTHROUGHS.md | M | +98 / −0 | 127 → 225 |
| docs/OPEN_PROBLEMS.md | M | +47 / −13 | 130 → 164 |
| docs/RESEARCH_CHRONICLE.md | M | +16 / −5 | 192 → 203 |
| README.md | M | +7 / −1 | 238 → 244 |

Unchanged: `RESULTS.md` (154 lines), `AGENTS.md` (28), `docs/LEAN_VERIFICATION.md`.

- **CLAUDE.md** (new, 54 lines): `# Claude Session Entry Guide (/home/callard/shannon)`; §1 mandatory first reads (HANDOFF then WORKING_STATE; do not dump README/CHRONICLE); §2 corridor; §3 constitution (copied AGENTS rules + "never work in a silo", added at 99184ec); index command; repo_health pointer. Still carries `/home/callard/...` paths.
- **HANDOFF_CLAUDE_STEP19.md** (new, 118 lines): "Master Handoff Briefing … (Step 19 / Stage 42)", "Prepared: Dec 15, 2026 (immediately following Socratic Step 18, commit a34f5e2)" (:4-5); §1 corridor (:14-29); §2 rules (:33-55); §3 Past (:59-79); §4 Present (:83-92); §5 Future (:95-118). A Step-18-era document covering Steps 1–18 only.
- **WORKING_STATE** 221→380: appends the long "Current Active Thread" log through 12-16 (§4 from :56, entries :58-333), then `## 2026-12-16 (end of session) — WHERE WE LEFT OFF` (:335-366) and a later "lead's full read" block (:368-380). Step 20 appears at :352-361; the "left off at" Q-Ψ line is :361.
- **BREAKTHROUGHS** 127→225: adds §6 "Socratic Step 19 Discoveries" (:131-193) and §7 "rounds 8 onward … r8–r14" (:196-225). §6.1–6.5 = Galois obstruction R7/R8/R8′, gadgets R9–R12, BD, C9; §7 has the self-correction table ("Read this first … Most items below restate earlier work … None of them moves Θ(C₇)": :202) and explicit corrections (:190 etc.). No Step 20 section.
- **OPEN_PROBLEMS** 130→164: adds "Step 19 update" (:136-147) and §8 (:149-164; Step 20 reduction at :163), and updates the open frontier in §2. **Section number 7 is duplicated** (:88 and :136).
- **RESEARCH_CHRONICLE** 192→203: adds only "Post-Stage-41 Socratic Discovery Addendum (Steps 1–18 …)" (:188-203), ending with "Exact Handoff Heading Into Step 19 / Stage 42" (:200-203). No Step 19/20 record.
- **README** 238→244: adds only the top "ACTIVE Post-Stage-41 … (Steps 1–18, Dec 14–15, 2026 …)" block (:17-22) and a `CLAUDE.md` link; the "Quick Reading Guide" (:210-215) and architecture tree (:184-208) were not updated. No Step 20 text.

### 4.2 Three competing reading orders exist

1. **CLAUDE.md** (:8-16, added in 452a38b): mandatory first reads = `docs/HANDOFF_CLAUDE_STEP19.md` → `memory/WORKING_STATE.md`; follow AGENTS.md; do not read README/CHRONICLE/archive wholesale; use the FTS5 index.
2. **README.md** (:210-215, unchanged from local): "New to this repository? Read `docs/BREAKTHROUGHS.md` and `docs/OPEN_PROBLEMS.md`." (then CHRONICLE for prior attempts, LEAN_VERIFICATION for Lean).
3. **AGENTS.md** (:4-8, unchanged): `memory/WORKING_STATE.md` is the primary live state anchor; query the index. It never mentions CLAUDE.md or the handoff.

### 4.3 Where the current state actually is

Everything new is post-Step-18. There is **no Step 20 handoff** — only `research/06_socratic_steps/socratic_step20_theorists/` (10 files: `00_BRIEF.md`, 01/02 syntheses, Branch A brief+synth, 5 seat files; "Step 20 — …": `00_BRIEF.md:1`; `04_SYNTHESIS_BRANCH_A.md:1`). Current-frontier statements that supersede HANDOFF §5 ("Only two primary unrestricted avenues …": HANDOFF:97) are:

- `docs/OPEN_PROBLEMS.md:149-164` (§8; Step 20 reduction at :163), plus :30-37;
- `memory/WORKING_STATE.md:335-380` (end-of-session and later read), with Step 20 at :352-361;
- `docs/BREAKTHROUGHS.md:196-225` for Step 19 only.

**Reading order I would actually use for ingestion** (not an official text): CLAUDE.md:1-54 → HANDOFF:9-29 (corridor + thresholds, remembering it is Step-18-era) → WORKING_STATE:1-56 and :335-380 (real current state) → OPEN_PROBLEMS:149-164 and :17-37 → BREAKTHROUGHS:131-225 (as claims; see §7) → `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md` → then the rest of HANDOFF as a historical map. Do not follow README's Quick Reading Guide alone: it points at docs that stop at Step 18 and predates the new CLAUDE.md gate.

## 5. Coherence checks

### 5.1 Relative links: clean

I resolved every Markdown `[…](…)` link in the 7 entry docs (CLAUDE.md, README.md, HANDOFF_CLAUDE_STEP19.md, WORKING_STATE.md, OPEN_PROBLEMS.md, BREAKTHROUGHS.md, RESEARCH_CHRONICLE.md) against the origin/main tree with `git cat-file -e` (fragments stripped). Result: **351 relative links checked, 0 broken; 0 external links** in these files (they link only inside the repo). Fragment anchors and backticked path mentions were not checked. This is the one coherence check that comes out fully clean.

### 5.2 Stale labels / conflicts / known-wrong text

| issue | evidence (origin/main) | note |
|---|---|---|
| HANDOFF title says "Step 19 / Stage 42" after Steps 19–20 have run | HANDOFF:1,4-5; WORKING_STATE:335; research/06_socratic_steps/socratic_step20_theorists/ | No Stage 42 directory exists under research/; "Stage 42" is only an alias (HANDOFF:1, README:22, CHRONICLE:200). No Step 20 handoff. |
| README "ACTIVE" block stops at Steps 1–18 | README:17-22 | 65 commits and Steps 19–20 landed after it; README has 1 mention of "Step 19" (a link label) and 0 of "Step 20". |
| README / CHRONICLE frozen at Step 18 | CHRONICLE:188-203; README:17-22 | Both last modified in 452a38b (Dec 15 00:37), before Steps 19–20. |
| OPEN_PROBLEMS has two `## 7.` sections | OPEN_PROBLEMS:88 and :136 | "§7" references are ambiguous; §8 (:149) is fine. |
| Known-wrong claim remains live in r7 source | BREAKTHROUGHS:190: the "27-vertex piece of C₉^⊠4" skeleton claim is REFUTED and "the r7 §18 text is wrong and still unmarked in that read-only file" | Do not quote `r7_tight_fill.md` §18 on C₉ without this correction. |
| README architecture block is stale | README:195 says docs/archive "(10 files)" — actual 11; README:202 says "33 … campaign archives" — research/ has 60 top-level entries; tree omits CLAUDE.md and HANDOFF_CLAUDE_STEP19.md | Counts from `git ls-tree origin/main`. |
| AGENTS doesn't know the new guide; index count differs | AGENTS:6 "4,145-file"; CLAUDE:13 and HANDOFF:36 "4,300+ file"; candidate count local 4,244 vs origin/main 4,756 | DB not shipped (§6), so neither count is auditable; both are snapshots. |
| Corridor written as a closed interval | README:179 “`[3.2588407547461085, 3.317667207395]`” vs strict `<` at README:15, CLAUDE:28 | Notation slip only; the left endpoint is strict. |
| No GitHub issue content | API: search/issues is:issue total_count 0 | The issue tracker is not a source of open-problem state; docs/OPEN_PROBLEMS.md is. |

### 5.3 Number hygiene (same number, different precision — not a contradiction)

| form | where (origin/main) | reading |
|---|---|---|
| `3.258840754746108517194270523056` | README:15, README:101, OPEN_PROBLEMS:95, CHRONICLE:150 | 30-digit decimal of the d=700 C23 lower checkpoint (full certificate is a 360-digit cardinality) |
| `3.2588407547461085` | CLAUDE:27-28, HANDOFF:17-18, README:17, etc. | truncation of the same number to 16 dp |
| `3.2588407547` | 12 lines over README/OPEN_PROBLEMS/etc. (e.g. README:24, OPEN_PROBLEMS:114, WORKING_STATE:336) | 10-dp truncated summary form |
| `3.258840066218353` | CLAUDE:25-26, HANDOFF:15-16, README:129 | **different object**: pure-kernel Lean lower bound; do not interchange |
| `3.3176672073940954` / `3.317667207394095` / `3.3176672074` | CLAUDE:26; README:15; README:17 | vartheta; truncations of 7cos(π/7)/(1+cos(π/7)) |

- The strings are consistent truncations; they are **not** interchangeable for exact checks — use the 30-digit value (or the integer root bracket) and state which bound is meant.
- `500,650,591` = `258,639,591` side pairs + `242,011,000` terminal pairs (README:101; CLAUDE:27; HANDOFF:17); arithmetic closes exactly.
- 74 `.lean` files and exactly **20,010** `theorem`/`lemma` declaration lines were counted at origin/main, agreeing with README:3, README:196 and CLAUDE:25. This audit did not re-run Lean, so `0 sorry`/axiom claims remain claims to verify.
- **Tier warning:** README:136 separates "Tier I — Pure-Kernel Lean 4" from "Tier II — Exact-Integer Frontier". The headline `3.2588407547461085` is Tier II; the Lean Tier I floor is `3.258840066218353`.
- `[Proved — lead-reviewed]` (BREAKTHROUGHS:135) means "written and re-derived line by line by the lead, seconds-scale numerical checks … **not yet** had an independent zero-shared-code audit". Do not promote those to certified/Lean status.
- README:123 claims Tier I results use only `{propext, Classical.choice, Quot.sound}`; re-run `scripts/verify_axioms.sh` before relying on it (not verified here).

## 6. What is not on GitHub

`.gitignore` at origin/main (:1-13) excludes `.lake/`, `build/`, `__pycache__/`, `*.pyc`, `*.so`, `*.o`, `*.qgraph`, `/shannon/`, `scratch/*` (with a `!.gitkeep` rule; the directory is absent from origin/main), `memory/ARCHIVE_INDEX.sqlite*`, and `.agents/state/`.

Verified absent at origin/main: `memory/ARCHIVE_INDEX.sqlite` (`memory/` contains only WORKING_STATE.md), `.venv/`, `.lake/`, `.agents/state/`, scratch files. Also not in the repo: `/mnt/nvme2tb` (5 entry docs mention it), the nested Dec 9 `/shannon/` clone (AGENTS:28), Python dependency manifests (no requirements.txt / pyproject.toml / environment.yml), and any CI (`.github/` absent) or git-lfs attributes. The single release has 0 assets (GitHub auto source tarball only).

Consequences:

- `memory/ARCHIVE_INDEX.sqlite` is the FTS5 index CLAUDE.md (:13-16), AGENTS.md (:6-8), HANDOFF (:36-39) tell you to query first. It is **not shipped**; a fresh clone cannot run `archive_search.py` until it is rebuilt via `scripts/archive_index.py` (archive_search calls `archive_index.ensure_synced`). `archive_index.py:31` sets `REPO_ROOT = Path("/home/callard/shannon").resolve()`, and `archive_search.py:17` / `repo_health.py:18` do the same. On this macOS checkout `/home/callard` does not exist (verified), so those scripts must be pointed at the real root (symlink or patch) before use.
- Documented commands are Linux-path-specific: `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python ...` (CLAUDE:15,49,53; AGENTS:7,23; HANDOFF:38,52,55; WORKING_STATE:3). There is no `.venv` in the repo or this checkout. 1,080 tracked `.md` files mention `/home/callard`; the entry docs have 4 mentions each (AGENTS, CLAUDE, HANDOFF) and WORKING_STATE 1. Do not paste these commands unmodified.
- `/mnt/nvme2tb/` and the nested `/shannon/` clone are cited as data sources but cannot be inspected from this clone; some claims about the ~150-stage forensic audit cite them (README:105).
- The release snapshot is not a code deliverable: 0 assets, no history, and 364 fewer commits than main. Only the live `main` is current.
- No license (`license: null`): by default no reuse permission is granted. If this is meant to be citable/reusable, a license is a missing piece (not a research blocker).
- After ingestion the index rebuild will cover the origin/main tree (~4,756 candidate files in indexed extensions vs 4,244 at local HEAD), so the "4,145"/"4,300+" counts will again be stale.

## 7. What a newcomer should not trust without checking

1. **"ACTIVE" / "current" labels in README, HANDOFF, CHRONICLE are Step-18-era.** They were last written at 452a38b (Dec 15 00:37). Steps 19–20 (65 later commits) changed the frontier definition (OPEN_PROBLEMS:163; WORKING_STATE:352-361) without updating them. Read WORKING_STATE:335-380 and OPEN_PROBLEMS:149-164 for the real endpoint.
2. **The handoff's battle plan (HANDOFF §5, :95-118)** describes "only two primary unrestricted avenues" after Step 18; Step 20's reduction (OPEN_PROBLEMS:163) narrows it differently: "a new asymptotic-spectrum point below ϑ on C₇, or an n-uniform level-≥2 SDP analysis beating the LP rate". Don't treat HANDOFF's list as the last word.
3. **PR #1–#3 numbers are superseded.** PR #3's bound 3.258840750758… is ~4×10⁻⁹ below the actual 3.258840754746…. PR bodies are historical claims; there are no reviews. Use README:15 / CLAUDE:27-28 for the corridor.
4. **GitHub Pages is not current.** Last-Modified Dec 8 2026 05:00 UTC, API `status: errored`, predates the whole 69-commit range. The repository `homepage` points at it — don't quote it.
5. **The release is a Nov 28 source snapshot** (tag 65f0e8a, 9th of 373 commits, 364 behind). Its own body says "not a versioned release … not marked as latest", even though `/releases/latest` returns it because it is the only release.
6. **Tier I Lean ≠ Tier II computation.** `3.258840066218353` is the kernel-checked floor; `3.2588407547461085` is the independently audited d=700 C23 checkpoint (README:136; CLAUDE:25-28). "Proved — lead-reviewed" is not an independent audit (BREAKTHROUGHS:135). `0 sorry`, the axiom set and the 20,010-theorem counts were reproduced only as counts here, not re-verified in Lean.
7. **Known-wrong text is still in the tree.** BREAKTHROUGHS:190 says the C₉ 27-vertex skeleton claim in `r7_tight_fill.md` §18 is refuted and still unmarked there. Read the correction, not the source file alone.
8. **Counts in the README architecture block are stale** (docs/archive 10→11 actual, research 33→60, tree missing CLAUDE.md/HANDOFF). The "4,145" vs "4,300+" index count differs across docs; the DB is not on GitHub, so neither can be checked.
9. **"100% independently audited" / "zero-shared-code" are in-repo self-descriptions.** There is no GitHub CI, no PR review, no issue thread, no branch protection; all 3 PRs were self-merged in 9 s / 15 s / 8 m 53 s. Audit evidence must be read in the research directories.
10. **Step 19's own text says most findings are old.** BREAKTHROUGHS:202 ("Most items below restate earlier work … None of them moves Θ(C₇)") and WORKING_STATE:371-379. Don't cite Step 19 as novelty without the novelty column/duplication table (`review/LEAD_READ_NOTES.md`, `REVIEW_MASTER.md`).
11. **The large part of the repo is not prose.** 77.7% of added lines are CNF/JSON; the repo is ~600 MB with 107 files > 1 MB. Do not judge content by line counts; most large files are machine data (e.g. `shadow_n3_C5cube.cnf`, 199,844 lines).
12. **No license → no assumed reuse rights; no dependency manifest; PR head branches were deleted** (only main plus merge commits preserve them).

## 8. Practical implications for ingestion

- The remote is a true descendant: ingest = fast-forward only. Precondition `git status --short` empty (true now); after FF expect HEAD `bb2c058…`, `git rev-list --count origin/main` = 373, `git diff --stat 6b8fddc..origin/main` = 1229 files. No local commits exist, so no reset/rebase is needed.
- Before trusting docs, expect the second-generation entry points to be out of date; follow the order in §4.3 and treat README/HANDOFF/CHRONICLE as historical maps.
- Expect three immediate environment gaps after FF: (i) root path `/home/callard/shannon` (symlink `/home/callard/shannon` → this working dir, or patch the script constants); (ii) no `memory/ARCHIVE_INDEX.sqlite` (rebuild with local Python; exact steps in task-3's INGESTION_AUDIT); (iii) no `.venv` / dependency manifest → a fresh environment is needed for runnable checks.
- Verify after FF: `git rev-parse HEAD`, `git status --short`, `git rev-list --count origin/main`; do not trust GitHub compare for diff totals (300-file cap).
- If external publication is intended later: add a LICENSE; fix README/HANDOFF/CHRONICLE frontier labels and the duplicated §7; point README's Quick Reading Guide at CLAUDE.md/HANDOFF. These are doc-only edits outside this audit's scope.

## Appendix — evidence commands (all read-only)

```bash
git rev-parse HEAD; git rev-parse origin/main; git ls-remote origin refs/heads/main
git rev-list --count 6b8fddc..origin/main; git rev-list --count origin/main..6b8fddc
git merge-base --is-ancestor 6b8fddc origin/main && echo FF-safe
git diff --shortstat 6b8fddc origin/main
git diff --name-status 6b8fddc origin/main | cut -f1 | sort | uniq -c
gh api repos/Casey-allard/shannon
gh api 'repos/Casey-allard/shannon/pulls?state=all&per_page=100'
gh api -X GET search/issues -f q='repo:Casey-allard/shannon is:issue'
gh api repos/Casey-allard/shannon/releases; gh api repos/Casey-allard/shannon/pages
```

API reads on 2026-12-16: repo, branches, branch protection, tags, git/refs/tags, releases, releases/latest, pulls (all), pulls/1..3 (incl. files, reviews, comments), search/issues, pages, commits (Link page count), topics, languages, contributors. Link check script: regex over the 7 entry docs → strip #fragment → `git cat-file -e origin/main:<target>`.
