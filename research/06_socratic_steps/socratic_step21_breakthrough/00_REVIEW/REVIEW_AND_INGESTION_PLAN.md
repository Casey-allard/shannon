# Shannon Θ(C₇) — project review, full-ingestion plan, and post-Step-20 attack plan

**Prepared:** 2026-12-16 (America/New_York) · **Reviewed:** the local checkout at `~/Library/Mobile Documents/com~apple~CloudDocs/shannon` and GitHub **Casey-allard/shannon**.
**Truth snapshot:** local `main` = `6b8fddc` (2026-12-14 20:14:31 ET) · GitHub `origin/main` = `bb2c058` (2026-12-16 14:20:50 ET), 373 commits; local tree clean; fast-forward-only possible.

> **Read this first.** The local checkout is **69 commits behind GitHub**, and its state documents stop at Socratic Step 15. Everything in §§3 and 6 is stated at `origin/main` = `bb2c058`; nothing in the stale local tree should be treated as current.

**Evidence files in this folder** (all written by this review and all read-only w.r.t. source):
[`STATE_SYNTHESIS.md`](STATE_SYNTHESIS.md) · [`INGESTION_AUDIT.md`](INGESTION_AUDIT.md) · [`GITHUB_AUDIT.md`](GITHUB_AUDIT.md) · [`ATTACK_PLAN.md`](ATTACK_PLAN.md) · provisional Q-Ψ pilot: [`qpsi_pilot_provisional.py`](qpsi_pilot_provisional.py), [`qpsi_pilot_provisional_results.json`](qpsi_pilot_provisional_results.json).

---

## 0. Bottom line

1. **Do not ingest the local tree first.** It is a clean, strict ancestor of `origin/main`: 69 commits, 1,229 changed files, +791,918 / −26 lines behind. It stops at Step 15; GitHub main is at the end of Step 20 (Steps 16–20 are absent locally). `git fetch origin && git pull --ff-only` is safe.
2. **The mathematical corridor has not moved.** Certified: `3.258840066218353 ≤ Θ(C₇) ≤ ϑ = 3.3176672073940954` (Lean), and independently audited `3.258840754746108517194270523056 < Θ(C₇)` (d = 700 C23; 500,650,591 pairs, 0 conflicts). Both Θ < ϑ and Θ = ϑ remain open. Steps 16–20 added exact finite closures, barrier theorems and a sharper diagnosis — no new endpoint.
3. **After Step 20, a proof of Θ < ϑ has exactly two shapes** (the "two faces of one object"): **(I)** a genuinely new point of the asymptotic spectrum with f(C₇) < ϑ, or **(II)** an n-uniform level-≥2 SDP analysis beating the LP/ϑ rate. Every known spectral point has f(C₇) ≥ ϑ. All the older doors D1–D6 collapse into these two faces. The one cheap question left open is **Q-Ψ** (a symmetrised Delsarte type-LP with orthogonal-array strength; seconds-scale).
4. **This Mac checkout cannot run the tooling as documented.** The FTS5 index is gitignored and absent, four `REPO_ROOT` constants hard-code `/home/callard/shannon` (nonexistent here), `.venv` is absent (index/search need only stdlib; `calibration_suite.py --selftest` also needs cvxpy + a solver), and the `.agents/hooks.json` commands are dead. After sync: 4-line path patch → rebuild index (measured **14.7 s**, 4,756 files → 82,017 chunks → 264 MB) → smoke queries.
5. **Recommended ingest sequence:** ff-sync → 4-line path patch → rebuild index → read only the **55.6 KB Tier-0 state layer** (≈14k tokens) → write a one-page `INGESTION_LEDGER.md` against the acceptance checks in §4.5 → then attack.
6. **Recommended attack order:** **(1) certify the Q-Ψ grid** — a provisional pilot by this review says the symmetrised Delsarte type-LP is *strength-blind* for d ≤ 12 (optimum exactly ϑ^d at every feasible strength T); treat that as provisional pending an in-repo rerun with dual certificates; **(2) Face II** — build the S₃≀D₇-invariant level-3 symmetric SDP on C₇³/C₇⁴ against the G₂₇ and C₅ controls; **(3) the unrun primal test** α(U_lowe_K6–8) (a verified 368-set breaks C23); side arm: char-7 affine D1 at n = 3. **Do not** run the ≥10-day [13,8]₇ DFS as a next move.
7. **Read the corrections, not the old labels.** README, RESEARCH_CHRONICLE, HANDOFF and CLAUDE were last written around Step 18. Current frontier lives in `memory/WORKING_STATE.md:335–380` and `docs/OPEN_PROBLEMS.md:149–164`. Step 19 corrected numbers (e.g. ϑ(G₇₁₀), α(C₇⁴) ≤ 112, the "Lean floor") that top-level docs still repeat; see §5.

---

## 1. What was reviewed

- **Local:** `git status/log/remote`, tree inventory (7,807 tracked files), state docs, scripts, an actual attempt to run the index, health and calibration tooling. HEAD, ancestry, cleanliness checked.
- **GitHub:** repo API metadata, branches, tags, release, GitHub Pages, all PRs #1–3, issues, compare; totals re-distilled from local git (the compare API caps its file list at 300).
- **Content at `origin/main` (read via `git show origin/main:<path>` — no checkout):** CLAUDE.md; docs/HANDOFF_CLAUDE_STEP19.md; docs/OPEN_PROBLEMS.md; docs/BREAKTHROUGHS.md; memory/WORKING_STATE.md; all five Step-20 synthesis/brief files; Step 16–18 syntheses; the `LEAD_READ_NOTES.md` duplication audit; the linear-thread state; Track M report; plus spot checks of the citations behind the corrections below.
- **Delegated audits** (shared task board; deliverables above): current-state synthesis, ingestion audit, GitHub audit, attack plan. The lead spot-checked the numerical corrections and reran the Q-Ψ pilot.
- **Numeric spot checks:** ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.317667207394096 (agrees with the quoted 3.3176672073940954 to truncation); the 30-digit C23 value and thresholds copied correctly; the 500,650,591 pair total = 258,639,591 + 242,011,000.

No source file was modified. The only writes are this folder's new files (untracked).

---

## 2. Local vs GitHub: the gap is the first finding

| quantity | local HEAD `6b8fddc` | `origin/main` `bb2c058` | Δ |
|---|---:|---:|---:|
| commit time (ET) | 2026-12-14 20:14:31 | 2026-12-16 14:20:50 | +42 h 06 min |
| commits | 304 | 373 | **+69** |
| tracked files | 7,807 | 9,031 | +1,224 |
| tree (blob bytes) | 753.3 MB | 1,199.0 MB | +445.8 MB (+59.2%) |
| index-eligible files | 4,244 | 4,756 | +512 |
| docs state reaches | **Step 15** | **Step 20** | Steps 16–20 |

- **Fast-forward is provably safe:** merge-base = local HEAD, 0 commits behind, 0 merges in range, `git status --porcelain` empty (before this review's notes), no untracked collisions. Do not merge/reset; use `--ff-only`.
- **Diff:** 1,229 changed paths = 1,224 added + 5 modified, 0 deleted; **+791,918 / −26** lines. 1,222 of the paths and 791,412 added lines are under `research/`.
- **Five new research directories:** `socratic_step16_triad` (49 files), `step17_theta_tr_c7` (9), `step18_c7_head_to_head` (31), `step19_blackboard` (1,123), `step20_theorists` (10).
- **New/changed docs:** new `CLAUDE.md` (54 lines) and `docs/HANDOFF_CLAUDE_STEP19.md` (118); `WORKING_STATE.md` 221→380 lines; `BREAKTHROUGHS.md` 127→225; `OPEN_PROBLEMS.md` 130→164; `RESEARCH_CHRONICLE.md` 192→203; `README.md` +7/−1.
- **Volume is artifact-dominated:** the top 10 files are 77.7% of all inserted lines (CNF/JSON certificates); Markdown is only 3.6% of added lines. Do not use line counts as a progress measure.
- **GitHub facts:** one branch `main`; 3 PRs (#1–3, all Dec 10, all self-merged within seconds to minutes, **0 reviews/comments**, numbers superseded); **0 issues** (the issue tracker is not a state source); one tag/release `snapshot-2026-11-28` → `65f0e8a`, 364 commits behind; GitHub Pages stale (Dec 8; API status "errored"); **no CI**, **no license**, no dependency manifest; branch protection off.
- **Timeline:** Dec 14 22:06 → Dec 16 14:20 ET for the 69 commits (2 / 42 / 25 per ET day); 65 commits landed after the Step-18 handoff commit. Never quote a doc without its commit; the remote is live.

---

## 3. What we have at origin/main (bb2c058) — and what we still need

### 3.1 Certified ground truth

- **Definition:** Θ(C₇) = limₙ α(C₇^⊠n)^(1/n) = limₙ M_max((ℝ/3.5ℤ)^n)^(1/n).
- **Pure-kernel Lean 4** (`ShannonC7/Main.lean`, 74 files, 20,010 theorems/lemmas, 0 sorry as stated): **3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954**.
- **Best independently audited lower bound:** **3.258840754746108517194270523056 < Θ(C₇)** — d = 700 "C23" physical checkpoint; 500,650,591 pairs verified 0 conflicts; **not** Lean-formalized.
- **Qualifier:** README also records a stronger Lean-kernel-checked bound `3.258840750512030…` (`ShannonC7.mixed700_appended_lower`) outside the 74-file core. Quote 3.258840066 as the *self-contained pure-kernel baseline*, not unconditionally "the best Lean bound". We did not rerun Lean.
- **Both branches open.** Corridor width 0.058827 (1.77% of ϑ).
- **Finite-power thresholds that would strictly beat C23:** d = 5 → ≥ 368; d = 6 → ≥ 1,198; d = 7 → ≥ 3,904; d = 8 → ≥ 12,721; d = 10 → ≥ 135,093. Any all-d family with limit > 3.2588407547461085 is the real target.

### 3.2 What Steps 16–20 actually added (with novelty caveat)

| Step | Lasting content (short) |
|---|---|
| **16** | Exact **α(Z4_H150_152_4D) = 26** (52/52 orbits, three solvers); division-free SLP **2 ∈ I₆(M_Gmin)** (15-vertex G_min, 16,802 nodes); nonlinear/tracial Core-Sum Thm 16-B1. |
| **17** | All-n theorems 17.1–17.4: operator Core-Sum, **Chebotarev support floor 5ⁿ**, projection-sum trace inequality, **Grassmannian overdetermination 0.7033ⁿ**; Kill 17-1. |
| **18** | Exact continuous-torus lattice theory; 5/5-axis jamming; lattice records d=4: 105, **d=6: 1,092**; **Thm 2C-1** (void-W = vertex Lasserre at the same degree — closes a Stage-29 MacroSOS hope); refuted the 3.259317 ceiling (numbers later corrected — §5). |
| **19** | Galois obstruction (R7/R8/R8′; only C₃, C₅, C₉ are Galois-silent); Lemma P + Hypothesis AR; weighted-pentagon sandwich (Thm D2); **Θ_lin(C₇) = 7^{1−1/δ}**, δ = lim D_±(ℤ₇^r)/r (the plus-minus weighted Davenport constant; exact r = 1,2,3,4,6,8; Conjecture L: Θ_lin = 7^{3/5}); the lead's own **duplication audit**. |
| **20** | Reductions only (no new theorem deciding Θ): all known spectral points have f(C₇) ≥ ϑ; D1→D3 except possible prime rank-rise; D2 → Lasserre at the same degree; only non-convex **marginal realizability (MR)** can separate; **Q-Ψ**; corrected W32.3 window; gluing-loss accounting (≥96% of the record's gap is lost inside the 5-D intermediate's own ϑ). |

**Novelty caveat (important):** the Step-19 lead read-through (`review/LEAD_READ_NOTES.md:339–378`) found that most Step-19 rounds-7/8 and r8–r14 "findings" restate `upper_attack_v6`, `c7_frontier_v2` or Stages 26–30 (the Galois obstruction alone was re-derived ~8 times). Steps 16–18 and Step 20 were **not** covered by that audit. Before calling anything new: query `archive_search.py` and `git log`.

### 3.3 What is permanently sealed (compressed map; details in STATE_SYNTHESIS §3)

- **SDP/SOS hierarchies at fixed degree:** all ⊗-closed copositive/PSD cones, ϑ′/ϑ⁺, 3-point THETA+SA₃+CLQ+MET → ϑ all n, NPA, fixed-level Las₂⁺/signed, Parrilo K₁/K₂, Abelian/SU(2) phase erasure, Chebyshev fixed-matrix SOS, fixed-degree void-W (Thm 2C-1), all fixed-degree void exclusion = Lasserre at the same level.
- **Rank/tensor:** Haemers & fractional Haemers (≥3.5, all fields), projective rank, all-⊠ partition rank / slice rank, all 9 3-tensor functionals, submodular valuations, oblique idempotents, border minrank = 2ⁿ (Thm A2), PSD principal-minor and diagonal-sign-invariant seminorms, permanents/immanants.
- **Local/entropy/low-support:** N₊^o(n), fixed-r torus/OA, single-marginal DNN, polymatroids, Bethe/TRW/JD+/Guerra/Viennot, box cohomology, Chebotarev <5ⁿ support floor, Kill 17-1.
- **Fourier/arithmetic:** phase-blind inverse theorems, char-2 collapses (C̄₇^{*6} ≤ 87, *8 ≤ 365), π-adic quadrature, a.u. Galois/valuation/norm arguments (S42), ±3 concentration/parity/orientation, one-±3.
- **Periodic/lattice/single-frame primals:** NonPerronBarrier, H₆/baseR5 capped 3.259317 (compressed), double-Bohr covering radius kills, continuous-torus lattice ceiling ~3.21, jamming.
- **Step 19 late:** finite certificates impossible (R7/R8), routing/gluing (AR ⟺ Θ<ϑ), parity/orientation nulls, weighted-pentagon bounds all within known families.
- **Step 20:** no separate D1–D6 doors remain: D1→D3 except a prime with a rank *rise*, D2 = Lasserre at every degree, D4 = regularity, all known spectral points ≥ ϑ.

### 3.4 What we still need — the exact open objects

1. **The central decision:** prove Θ(C₇) < ϑ(C₇), or prove Θ(C₇) = ϑ(C₇).
2. **The two faces (post-Step 20).**
   - **Face I — new asymptotic-spectrum point.** A normalised, monotone, ⊔-additive, ⊠-multiplicative f with f(C₇) < ϑ. Then Θ < ϑ by Zuiddam; conversely Θ < ϑ gives such f. Constraints: xy ≥ 7, y ≤ χ̄_f(C̄₇)=7/3, y ≤ f(C₅); a strict window point has xy > 7 and cannot be a mixture of known points. **Every known point has f(C₇) ≥ ϑ** (ϑ itself, Haar/Fractional Haemers & projective rank at 3.5, χ̄_f at (3.5,7/3), Vrana's family). The only concrete probe in the record is the char-7 oblique-idempotent capacity Ψ^(7) (the only way D1 is not D3).
   - **Face II — n-uniform level-≥2 SDP.** A sound, ⊠-submultiplicative certificate not assembled from smaller certificates. Σ-7: anything assembled from smaller pieces is either anchored (→ the gluing/AR statement) or loss-free (→ Face I). Fixed-level Las₂ is retired; the natural target is **level 3** (Las₃⁺(C₇²)=10, Las₃⁺(C₇³) ≤ 34.19), in the S_n≀D₇ commutant, with the G₂₇ control (level 2 is stuck ≥7.31; must reach ≤7). The binary-code SDP analogue has resisted for decades — a risk, not a seal.
3. **Q-Ψ (the one cheap question).** Does the D₇≀S_d-symmetrised Delsarte type-LP for C₇^d keep value ϑ^d·e^{−o(d)} when the spectrum is forced to vanish on all frequency types of Hamming weight ≤ τd? *Yes* → the growing-strength nonlinear OA blueprint is LP-consistent (and the strength constraint is not a contradiction lever). *No (exponential drop)* → near-ϑ sets must have bounded strength; **MR becomes a live Branch-B lever**.
4. **Also open (not yet collapsed):** the full **Las₂⁺ limit** in [3.2721, ϑ] (lower end conditional on the uncomputed Stage-41 A41-1 residual bound); Galois-twisted F_c parity balance; (H×)/β-H; regularity of α(C₇ⁿ)/Θⁿ; entanglement-assisted Θ*(C₇); C₉ compressions/gadget pairs; the **weighted-pentagon/fixed-type** capacity question (Thm D2: letter route and G₇₁₀/G₇₁₂ route ⟺ Θ_w(C₅;p) = ϑ_w(C₅;p) for non-uniform p); the **linear/Davenport** question (Conjecture L; [13,8]₇; T4-DenseV; ≥10-day raw DFS — explicitly not a next move).
5. **Continuity needs:** a rebuilt index, a synced tree, a ledger; and a docs reconciliation pass (§5).

---

## 4. Recommended full-ingestion procedure

### 4.1 Principle

Ingest in three layers — **instrument → state → verified claim** — and keep a written ledger. Do not read the archive "fully" in the literal sense: use the index, targeted `git show` ranges and the novelty ledger. 55.6 KB of Tier-0 state (≈14k tokens) suffices to know where the project is; everything else is on-demand.

### 4.2 Phase 0 — pin and sync (first 5 minutes)

```bash
cd "$HOME/Library/Mobile Documents/com~apple~CloudDocs/shannon"
git fetch origin
git status --porcelain --branch     # expect main...origin/main [behind 69]; review notes untracked
git merge-base --is-ancestor HEAD origin/main && echo FF-OK
git pull --ff-only origin main
test "$(git rev-parse HEAD)" = "bb2c0583495cc95abd3dc270462d2bb3309b81dc" && echo SYNCED
git ls-tree -r --name-only HEAD | wc -l   # expect 9031
```

Record the new `HEAD` (it may move: this repo was being pushed while being reviewed). If the ancestry check fails, stop and re-measure — do not merge or reset. Rule: **cite commit SHAs, and re-fetch before any push.**

### 4.3 Phase 1 — repair the instruments (≈1 hour incl. reading the audit)

1. **Path patch (4 lines).** These constants all point at `/home/callard/shannon` and break every tool:
   - `scripts/archive_index.py:31` → `REPO_ROOT = Path(__file__).resolve().parents[1]`
   - `scripts/archive_search.py:17` → same
   - `scripts/repo_health.py:18` → same
   - `.agents/hooks/_hook_utils.py:15` → `parents[2]` (it lives in `.agents/hooks/`; wrong depth silently injects 355 B and no error)
   Do **not** mass-sed the 3,342 files containing the old path (almost all prose). Commit the 4-line patch separately so the tree is clean. The hook interpreter commands in `.agents/hooks.json` also point at `.venv`; optional.
2. **Build the FTS5 index** (stdlib only; host python3 3.15 + sqlite 3.54 FTS5 is enough):
   ```bash
   PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --rebuild
   PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --stats
   PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --ensure
   ```
   Measured: **4,756 files → 82,017 chunks → 264.26 MB in 14.73 s** (APFS; the iCloud volume is untimed), 73 stages; kinds code 3,147 / doc 1,487 / lean 119 / tex 3. `--ensure` = 0.135 s; a first `archive_search.py` with no DB auto-builds in 13.3 s. The index is gitignored — do not copy it around; rebuilding is cheaper.
3. **Smoke-test the search** (expected top hits observed in the /tmp rehearsal):
   - `archive_search.py 'W32.3 complement sacrifice window'` → `docs/BREAKTHROUGHS.md#L68-L71`
   - `archive_search.py 'linear capacity Davenport constant'` → `.../L1_linear_state.md#L14-L28`
   - `archive_search.py c7_upper_lovasz --lean` → `ShannonC7/LovaszC7.lean#L426-L433`
   - `archive_search.py archive_index --code` → `scripts/repo_health.py`
   - `archive_search.py '"Q-Ψ"' --raw` → `.../04_SYNTHESIS_BRANCH_A.md#L26-L35`
   Caveats: default tokenizer is ASCII-only (`Q-Ψ` needs `--raw`); search deliberately skips `WORKING_STATE.md`/`AGENTS.md`; it is diagnostic recall, not an oracle.
4. **Environment for numerical checks.** No `.venv` exists. The audit found host python has numpy 2.5.4 but **not** scipy/sympy/cvxpy/clarabel/scs/ortools; `calibration_suite.py --selftest` fails at `import cvxpy`. Create a venv with `uv` and the list in `scripts/setup_env.sh` (numpy scipy sympy mpmath ortools highspy python-sat cvxpy clarabel scs pytest), or run on the Linux host. `setup_env.sh` itself is Linux/apt-only — do not run it on macOS. `repo_health.py` reports overall OK without these, so a pass does not mean the numeric stack exists.
5. Optionally run `scripts/repo_health.py` (after patch) and inspect its JSON; `--fix` self-heals index/pycache.

### 4.4 Phase 2 — read the Tier-0 state layer (55.6 KB, ≈14k tokens)

Read in this order (line numbers at origin/main):

| # | file | lines | what for |
|---|---|---|---:|
| 1 | `AGENTS.md` + `CLAUDE.md` | 28 + 54 | rules and corridor (note: its reading order predates Step 19–20) |
| 2 | `memory/WORKING_STATE.md` — **335–380 first**, then 1–55 | 46 + 55 | "where we left off", discoveries with novelty status, Q-Ψ; ground truth + diagnostic map |
| 3 | `docs/OPEN_PROBLEMS.md` §8 | 149–164 | post-Step-19/20 open frontier |
| 4 | `docs/BREAKTHROUGHS.md` §6–7 | 131–225 | Step 19 claims and the correction table |
| 5 | `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md` | 73 | the one-page ledger of closed routes + D1–D6 |
| 6 | `research/06_socratic_steps/socratic_step20_theorists/04_SYNTHESIS_BRANCH_A.md` | 40 | MR, Q-Ψ, gluing-loss |
| 7 | `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md` §duplication audit | 339–379 | what is actually new |

Then selectively (Tier 1, only when needed): Step-20 syntheses 01/02/03; HANDOFF §1–2 and §4–5 (it is a pre-Step-19 briefing); `review/REVIEW_MASTER.md` (coverage caveats); `STEP19_BLACKBOARD_SYNTHESIS.md`; Step 16/17/18 syntheses; `L1_linear_state.md`; `docs/LEAN_VERIFICATION.md`.

**Do not read wholesale** (explicitly forbidden by CLAUDE.md:13, and measured): README.md 78 KB; RESEARCH_CHRONICLE.md 56 KB; docs/archive 1.10 MB; the review folder 1.52 MB; stage26 PLAN.md 174 KB; `ShannonC7/AlphaC7Quad.lean` 22 MB; old stage reports. Use `archive_search.py` → its reported line range → `sed -n 'x,yp'` (or `git show origin/main:path | sed -n`).

### 4.5 Phase 3 — write the ledger, pass the acceptance checks

Produce a one-page `INGESTION_LEDGER.md` (or append to `docs/notes/review_2026-12-16/`) with: date/operator/host; HEAD before/after; `git status`; env probe; patch list (committed?); index stats (files, chunks, db bytes, seconds); the smoke queries and top hits; the exact file ranges actually read and the running byte count; PASS/FAIL on the checklist; residual blockers.

**Ingest is done when all of these pass** (all values below were observed in the /tmp rehearsal):
- HEAD = origin/main = `bb2c058…`, 9,031 tree files; only review notes/committed patch dirty.
- FTS5 available via host python3; `import fcntl` works.
- `--stats`: `healthy: true`, schema 4, files 4756, chunks 82017, kinds {code 3147, doc 1487, lean 119, tex 3}, db_bytes ≈ 264,257,536.
- `PRAGMA quick_check` = ok; chunks_fts = chunks; 73 stages; zero indexed paths from `.agents/`/`.venv/`; counts equal the independent eligible count.
- `--ensure` = up_to_date (+0/−0); a missing DB auto-heals in ~13 s.
- All five smoke queries return the expected top hit (one `--lean`, one `--code`, one non-ASCII `--raw`).
- `repo_health.py`: overall OK, archive healthy, sync up_to_date, syntax_errors [], pycache [] (deps may still be missing — see 4).
- index/state files stay gitignored; ledger committed or explicitly accepted as untracked.
- **Comprehension check:** you can state the corridor (both tiers), name the last five steps, name the two faces, state Q-Ψ verbatim, list the top four seals, and point to the three corrections you would otherwise get wrong (§5).

### 4.6 Phase 4 — targeted prior-art and verification loop

- Before proposing **any** mechanism: `archive_search.py` with the candidate phrasing **and** its mathematical primitives; then `--code` / `--lean` / `--raw`; then `git log --oneline --grep`; then the duplication audit. Prior hits are diagnostic (which assumption failed before), never a ban.
- Calibrate any new functional/claim against the quartet (W32.3 window; C₅ gate G1 incl. keyed-flat C₅⁴; G₂₇ ≤7; G0/A38-3 nulls) and use dual-solver / zero-shared-code verification.
- For fast numeric work use a temp venv; do not install into the repo unless needed; do not touch `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, or closed stage/step directories.
- Keep a "novelty column" in every new note (new / author-claimed new / restatement) — the record's most expensive failure mode has been re-derivation.

### 4.7 What the git state will look like

After sync the untracked review folder remains; when you commit the ledger, either commit in the same commit as the path patch or accept the dirty entries in `repo_health`. Do not run `git add -A` in a repo where the archive has 4,000+ historical research files.

---

## 5. What to distrust — the record's known contradictions

| issue | where | correct reading |
|---|---|---|
| **Step-18 G₇₁₀/G_bridge900 numbers never propagated** | OPEN_PROBLEMS:34,44; WORKING_STATE:294,333; README:19; HANDOFF:79,91,108 | Step 19 certificates: **ϑ(G₇₁₀) ∈ [368.510472, 368.511006]**, ϑ(G₇₁₂) ∈ [368.889936,368.890434], **ϑ(G_bridge900) ≤ 368.910743**; the Step-18 "primal" 368.5398/368.9432 were SCS overshoots. The qualitative refutation of 3.259317 survives. |
| **HANDOFF is titled Step 19 but was written after Step 18** | HANDOFF:1–5 | Pre-Step-19 briefing; its "Future" §5 is superseded by Step 19 and Step 20. |
| **README / CHRONICLE / CLAUDE reading labels** | README:17–22; CHRONICLE:188–203 | Last written around Step 18 (commit 452a38b); 65 later commits. Step 20 state is only in WORKING_STATE:335–380 and OPEN_PROBLEMS:149–164. |
| **OPEN_PROBLEMS has two §7 headings** | :88 and :136 | §8 at 149 is the current block; "§7" is ambiguous. |
| **"Las₂ sealed" vs "Las₂⁺ limit open"** | HANDOFF:65; WORKING_STATE:27 vs OPEN_PROBLEMS:152 | fixed-level values are retired; the full limit is only known to lie in [3.2721, ϑ], and 3.2721 is conditional on the uncomputed A41-1 residual bound. |
| **α(C₇⁴) ≤ 112 is Tier II, unreplayed** | OPEN_PROBLEMS:62 | Timeless safe statement: Lean 108 ≤ α(C₇⁴) ≤ 114. Also "α(C₇⁵) = 367" is wrong: 367 is a lower bound. |
| **d=6 "1,118" vs Lean 1,109** | HANDOFF:25 vs BREAKTHROUGHS:33 | 1,118 is a Stage-25 Tier-II record; 1,109 the Lean floor. |
| **"Lean lower" is understated** | CLAUDE:25–26, HANDOFF:15–16 vs README:101 | 3.258840066 = pure-kernel baseline; a stronger Lean-kernel-checked 3.258840750512… exists outside the core. Quote with the qualifier. |
| **index counts stale** | CLAUDE:13 "4,300+"; WORKING_STATE:3 "4,145" | At origin/main the eligible set is **4,756** (rebuilt exactly). Rebuild before quoting. |
| **Superseded Step 20 round-1 window** | 01_SYNTHESIS_R1 vs 02_SYNTHESIS_R2 | Use R2: the (2.1099, 2.148] window belongs to the OR-power fractional-Haemers rate, not a spectral point's f(C̄₇); char-0 D1 is strictly harder than D3, not contained in it. |
| **R29-1 inclusion / "known list"** | 04:19; seat_psiN:150 | The claim that R29-1 is implied by a limit-ϑ 3-point relaxation is flagged as unverified; "all known spectral points ≥ϑ" is only about the known list. |
| **Known-wrong text still live** | BREAKTHROUGHS:190 (on r7_tight_fill §18 C₉) | Read the correction; do not quote that §18 skeleton claim. |

Also: the recorded contract varies in precision (3.2588407547461085 / …108517194270523056 etc.) — these are consistent truncations of **different objects** from the Lean floor; do not interchange. 351 relative links across the 7 entry docs resolve; links are not the problem. There is **no LICENSE**, no CI, no dependency manifest, no GitHub issue tracker.

---

## 6. Recommended attack plan (from the results)

### 6.1 The decision frame in one paragraph

After Step 20 (R1/R2 synthesis, Σ-7) every route to Θ < ϑ must be one of: **(I)** a new spectral point f ∈ Δ(𝒢) with f(C₇) < ϑ; **(II)** an n-uniform non-product level-≥2 SDP analysis that beats the LP rate. There is no third face. Every known spectral point has f(C₇) ≥ ϑ (put the constraints xy ≥ 7, y ≤ 7/3, y ≤ f(C₅) around any candidate: x < ϑ forces y ∈ (7/ϑ, 7/3], i.e. a strict complement surplus). The 5-point/2-point/Hamming-Delsarte world is the LP limit. So: **spend analytic effort on Face II; read Face I through its only concrete probe (char-7 D1); do not run a free-standing "spectral point search".**

### 6.2 Rank 1 — Q-Ψ: certify or close the LP-strength test

**Question (seat_psiN; its `B_d` is the D₇≀S_d association-scheme symmetry):** does the B_d-symmetrised Delsarte type-LP (O(d³) variables) keep value ϑ^d·e^{−o(d)} when ν is forced to vanish on all types of Hamming weight ≤ τd for some τ > 0?

**What this review observed (PROVISIONAL — not committed, not dual-certified).** A pilot was run and rerun by us: `qpsi_pilot_provisional.py` / `…results.json`, scipy-HiGHS, types t = (n₀,n₁,n₂,n₃), Krawtchouk eigen λ_i(0)=2 (i≥1), λ_0(j)=1, λ_i(j)=2cos(2πij/7), all degrees 0..d. It passes the normalisation checks (Σ_m K_m(t) = 7^d δ_{t,0}; K_{m=0}(t)=1; brute character sums d≤2; orbit-weighted symmetry). Result:

- tmax(d) = largest T with status-0 optimum: **0,1,1,2,3,3,4,4,5,6,6,7 for d = 1..12**.
- At **every** status-0 cell, **V = ϑ^d within 1.6e-13 relative** (values: 3.317667207…, 11.006915699…, 36.517283269…, 121.152193205…, 401.942658501…, … 1,778,254.193767…).
- The next T is **infeasible** for d≤10 (status 2); at d=11 T=7 and d=12 T=8,9 are HiGHS status 4 (numerical, unresolved), then infeasible. Do not read status 2 or 4 as a "drop": the boundary is the Rao wall (T_max ≈ 0.6d).
- Caveat: the boundary cells d11 T6 and d12 T6,7 were recovered by row scaling (not dual certificates); an unscaled run left them status 4. This is a pilot, not a result you may quote as theorem.
- The pilot's meaning: the symmetrised Delsarte LP appears **strength-blind** — the OA-strength constraint does not lower the value in the tested range. Q-Ψ would then answer "yes": growing-strength nonlinear OAs stay LP-consistent as a Branch-A blueprint, and there is **no Delsarte-level contradiction lever**. It also shows the MR gap concretely: at d=2,T=1 the LP value is 11.0069 > α=10 — feasible fractional pairs unrealisable by a 10-set (the actual 10-set has weight-1 Delsarte masses 2.02/0.26/0.12, i.e. is not strength 1).

**To do next (cheap, ≤ one sitting):** (i) rerun the grid in-repo, with row scaling and **dual certificates** for the optimal cells; (ii) run the sharper "primal OA" variant (force the low-weight difference counts to be uniform, not only the spectrum); (iii) prior-art gate: Rao 1947, Delsarte 1973, Bierbrauer–Gopalakrishnan–Stinson 1998 (OA/code LP duality), Levenshtein; repo: stage16 `build_orbit_system`, c7_new_math cycle30, gen21 W2-1; (iv) if it is truly strength-blind, close LP-strength (Q-Ψ) and record it as such.

**Acceptance:** either a dual-certified (d,τ) with V/ϑ^d ≤ e^{−cd}, c>0 → switch all effort to MR; or V/ϑ^d ≥ 0.999 at all feasible cells, boundary = Rao wall → close Q-Ψ and go to Face II. Write the criteria down before the run.

### 6.3 Rank 2 — Face II: an n-uniform level-3 symmetric SDP (the only constructive analytic target)

- **First build (1–3 days):** use the existing Stage 22/41 symmetry pipeline to compute the **S₃≀D₇-invariant level-3 SDP on C₇³** (C₇² calibration): confirm Las₃⁺(C₇³) ≤ 34.19 and its symmetry-reduced dual; then add a **non-product ansatz** (dual polynomial of degree 3 in joint types with a free n-dependent parameter, e.g. a Christoffel–Darboux-type kernel); measure whether L₃(n)^{1/n} remains below ϑ and whether the dual is non-product (not a tensor power).
- **Controls (mandatory):** C₅ gate G1 (must not over-kill C₅ powers, √5), **G₂₇ positive control (must reach ≤7; level 2 is stuck ≥7.31)**, W32.3 window for any resulting Φ, G0 null. Dual-solver cross-check (CLARABEL vs HiGHS/SCS ≥1e-9).
- **Success:** a symmetric level-3+ dual family with L₃(n)^{1/n} ≤ ϑ−ε all n (or an n-uniform ansatz not collapsing) AND G₂₇ ≤7. **Kill:** symmetric values rise to ϑ, no non-product ansatz survives G₂₇ → record and return to char-7 D1 / non-convex MR. A single n below ϑ^n proves nothing (supermultiplicativity).

### 6.4 Rank 3 — the unrun primal test: α(U_lowe_K6–8) (minutes–2 h)

The Step-19 Track-M unions have **certified ϑ ∈ [370.29, 370.35] (K6), [373.35, 373.38] (K7), [376.19, 377.97] (K8)** vs 368.511 for G₇₁₀, and all K≤5 have α=367 OPT. The report explicitly says the K≥6 α runs were stopped for thread budget and never rerun. Data are on origin/main: `research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_lowe_K{6,7,8}.txt` (1,946 / 2,266 / 2,583 vertices), null `U_rand_K6`, witnesses.

**First test:** build the induced graph (x~y iff all 5 cyclic coordinate distances ≤1); verify a known 367-set is independent; run seeded local search from the 367-set and I_tandon/X_tandon targeting 368; if no hit, CP-SAT decision α ≥ 368. **Success:** one verified 368-set → α(C₇⁵) ≥ 368, rate 3.2600, corridor moves for the first time since C23; then push larger sets/powers. **Kill:** CP-SAT proves α=367 at K6 (or a valid bound ≤367); a heuristic plateau is not a kill. **Null control:** U_rand_K6 (ϑ≈368.0) — a "gain" only over null is not a gain. Do not chase lower finite trophies.

### 6.5 Side arm — char-7 affine D1 at n=3 (the only concrete Face-I probe)

After Step 20, D1 = D3 (tracial) unless some prime gives a rank *rise*. char 7 is the natural suspect (ζ₇≡1 at the ramified prime); char 2 goes the wrong way. Test at n=3 whether a minrank/fractional-Haemers upper bound over F₇ is < the char-0 value (n=2 is equal in every characteristic — do not repeat). Window: μ^(7)(C̄₇) ∈ (ϑ̄, 7/Θ] = (2.1099, 2.1480]. A rise at n=3 is the only positive signal; a negative at n=3 is weak evidence only. Controls: G₂₇ (minrank 7 all fields), G1, F₁₁ char-0 control.

### 6.6 Explicitly not a next move

- The ≥10-day [13,8]₇ DFS (D6/Conjecture L) — answers only Θ_lin and has no known lifting mechanism; only revisit with a new pruning reduction.
- New frame unions beyond the K=6–8 α test; dense 6D lattice search; higher powers over G₇₁₀/G_bridge900; tracial capacity; random "spectral point" search.
- Any fixed-level Las₂ / fixed-degree void-SOS / tensor-product certificate family / restrict-then-apply-Lovász.
- Any Galois/integrality/type-Delsarte argument without checking the duplication ledger.

### 6.7 Operating rules the record earned the hard way

1. **Novelty first:** index query + git log + LEAD_READ_NOTES; tag every claim [Proved]/[Numerical]/[Step-claim]; keep a novelty column. The single largest waste in the record is re-derivation.
2. **Pre-register** the success AND kill condition before running; report infeasible/unresolved separately from "drop"; never invent "arbitrary limits".
3. **Calibrate before claiming:** W32.3, G1, G₂₇, G0; dual solvers; zero-shared-code audits; report what was actually run.
4. **Small, decisive tests first:** Q-Ψ is seconds; K6 α is minutes–hours; the full level-3 build is days. Only commit to the next phase on a positive read.
5. **Record** each real finding in `memory/WORKING_STATE.md` (with novelty status), commit, push main. The state anchor is the deliverable for the next session.

---

## 7. Suggested sequence for the next working block

1. **Sync** (`git pull --ff-only`), patch paths, rebuild index, run the smoke tests (≈30 min).
2. **Read Tier 0** (≈56 KB), fill `INGESTION_LEDGER.md`, pass the checks in §4.5.
3. **Certify the Q-Ψ grid in-repo** with dual certificates, test the primal-OA LP variant; prior-art gate. This decides whether the strength/MR lever is alive.
4. **In parallel, run the cheap α(U_lowe_K6–8) probe** and the char-7 D1 n=3 probe (both independent of Q-Ψ).
5. **Start the Face II level-3 symmetric SDP build** as the primary analytic project, with the G₂₇/C₅ controls on every claim.
6. Reconcile the doc debt as a small separate commit: the §5 table (corrected G₇₁₀ numbers, Step 20 pointer, duplicated §7, stale README counts). Do not silently rewrite history; add pointers and a short "corrections" note.

---

## Sources (main anchors at `origin/main` = bb2c058)

- State anchor: `memory/WORKING_STATE.md:335–380` (end-of-session record, Q-Ψ), `:1–55` (corridor, map).
- Frontier: `docs/OPEN_PROBLEMS.md:149–164`; `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md`, `01_SYNTHESIS_R1.md`–`04_SYNTHESIS_BRANCH_A.md`, `seat_psiN.md:100–167`.
- Corrections: `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md:24–26`, `review/REVIEW_MASTER.md:34–48`, `review/LEAD_READ_NOTES.md:339–378`.
- Step 16–18: `research/06_socratic_steps/socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md`, `…step17_theta_tr_c7/STEP17_REPORT.md`, `…step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md`.
- Linear: `research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md`.
- Track M: `research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md`; frames in `track_m/frames/`.
- Rules: `AGENTS.md`, `CLAUDE.md`.
- Full citations for every claim above are in the four companion evidence files (STATE_SYNTHESIS has 154 validated path:line citations).