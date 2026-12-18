# Socratic Step 21 — Massive Synthesis & Closure (2026-12-16)

Started 2026-12-16 ~15:15 ET. Lead: root agent. Truth anchor: `origin/main` = `bb2c0583495cc95abd3dc270462d2bb3309b81dc`; wick checkout `/home/callard/shannon` is clean at that commit.

## Why this campaign

Step 20 (theorist-only) reduced a proof of Θ(C₇) < ϑ to two faces — (I) a new point of the asymptotic spectrum with f(C₇) < ϑ, or (II) an n-uniform level-≥2 SDP analysis beating the LP rate — and left one cheap LP question, Q-Ψ. The review immediately before this campaign found the Mac checkout 69 commits stale, synced understanding to GitHub `bb2c058`, and confirmed the frontier. This campaign:
(1) CLOSES the cheap outstanding tests (Q-Ψ certification + primal-OA variant; α(U_lowe_K6–8); char-7 D1 at n=3);
(2) SEARCHES for a genuinely new mechanism by cross-pollinating different parts of the record;
(3) SYNTHESIZES into a ranked list of proof/construction attempts and a campaign report.

It is not another lower-bound-inching campaign and not a re-run of a sealed family.

## Ground truth (unchanged)
- `3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954` (Lean). Audited C23 lower: `3.258840754746108517194270523056` (d=700). Both Θ<ϑ and Θ=ϑ are open.
- Step 20 reduction: AFTER Step 20 a proof of Θ<ϑ must give either (I) a new asymptotic-spectrum point with f(C₇)<ϑ (constraints xy ≥ 7, y ≤ 7/3, y ≤ f(C₅)), or (II) an n-uniform, non-product level-≥2 SDP analysis that beats the LP rate.
- Every known spectral point has f(C₇) ≥ ϑ. Fixed-level Las₂ / fixed-degree void-SOS / all standard SDP hierarchies are sealed.
- Only non-convex marginal realizability (MR) is a named separate lever. Q-Ψ: does the B_d-symmetrised Delsarte type-LP keep value ϑ^d e^{−o(d)} when the spectrum vanishes on all frequency types of Hamming weight ≤ τd?
- Provisional Q-Ψ pilot (2026-12-16, /tmp on Mac; NOT certified): type-LP is strength-blind for d≤12 — every feasible T has optimum exactly ϑ^d (<1.6e-13 rel), boundary at Rao wall, tmax(d)=0,1,1,2,3,3,4,4,5,6,6,7. Pilot files: Mac `docs/notes/review_2026-12-16/qpsi_pilot_provisional*`.
- Do not read: README.md (78 KB), RESEARCH_CHRONICLE.md, docs/archive, old stage reports wholesale. Use archive_search / targeted line ranges.

## Must-read before working (2–5 min)
- Mac `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/notes/review_2026-12-16/REVIEW_AND_INGESTION_PLAN.md` (§3 state, §5 corrections, §6 attack plan) and `STATE_SYNTHESIS.md`, `ATTACK_PLAN.md`.
- wick `/home/callard/shannon/memory/WORKING_STATE.md:335–380`; `docs/OPEN_PROBLEMS.md:149–164`; `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md`, `02_SYNTHESIS_R2.md`, `04_SYNTHESIS_BRANCH_A.md`; `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:339–378`.
- Prior-art: `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<terms>"` (flags --code --lean --raw), and `git log --oneline --grep`.

## Rules of engagement
- Work on wick: `ssh wick`. Repo `/home/callard/shannon` (clean at bb2c058; `.venv` present: python 3.12 + numpy/scipy/sympy/cvxpy/highspy/ortools).
- Write ONLY inside your own seat directory `/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/<seat>/` (create it). Do NOT modify existing source files; do NOT commit/push — the lead integrates.
- GPU is busy with an unrelated UOR job (100% util): CPU ONLY. Use `CUDA_VISIBLE_DEVICES=""`. Respect other seats: limit yourself to <=8 threads unless you check load first.
- No arbitrary wall-clock caps; but write a useful result within this session. Emit flush=True progress for any long job.
- Tag claims [Proved]/[Numerical]/[Idea]/[Refuted]; pre-register success and kill criteria; report negative results exactly.
- Every "new" claim must name the nearest prior result (archive_search / LEAD_READ_NOTES). Duplication has been the record’s biggest waste.
- End with a 15–30 line summary to the lead: what you established, exact numbers, files, next step or kill.

## Seats (do not edit other seats’ dirs)
- `qpsi_cert/` — Q-Ψ certification + primal-OA LP variant.
- `multiframe_alpha/` — α(U_lowe_K6–8) primal probe.
- `char7_d1/` — char-7 D1 at n=3 (only Face-I probe).
- `face2_level3/` — n-uniform level-3 symmetric SDP design/first test.
- `construct_synth/` — Branch A mechanism synthesis (OA/keyed codes/weighted pentagon).
- `spectral_synth/` — Face I new-spectral-point mechanism synthesis.
- `lit_scout/` — literature/novelty scout.

Lead will add `synthesis/` and `redteam/` after the first round.