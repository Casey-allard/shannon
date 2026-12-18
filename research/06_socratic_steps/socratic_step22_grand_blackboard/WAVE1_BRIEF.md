# Step 22 — Wave 1: the first Grand Blackboard (chair brief)

**Date:** 2026-12-16 ~16:20 ET · **Anchor:** origin/main = `110162c` · **Campaign dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/`
**Read first:** `DISPATCH_PLAN.md` (full charter), `EXTERNAL_FRONTIER_AUDIT.md`, `PROBLEM_ANATOMY_PHYSICS.md`, `../socratic_step21_breakthrough/STEP21_SYNTHESIS.md`.
**The goal:** decide the exact value of Θ(C₇). Every hypothesis is judged by whether it can lead to Θ(C₇) < ϑ or Θ(C₇) = ϑ. Corridor: `3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited] < Θ(C₇) ≤ ϑ = 3.3176672073940954`. Both branches open.

## What is already closed (do not redo)
Read `../socratic_step21_breakthrough/STEP21_SYNTHESIS.md` §0–3 and `../socratic_step21_breakthrough/STATE_SYNTHESIS.md` §3. Highlights: Q-ψ type-LP is strength-blind (d≤12); char-7 D1 n=3 negative; keyed-coset OA census negative; fixed-level Las₂ / void-SOS / standard SDP hierarchies / rank / submodular / Galois / 2-point Fourier are sealed. The cycle-16 OpenAI imports were partly closed — see `research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md` and its scoreboard. Do not redo them.

## Rules (non-negotiable)
1. **Read before write.** Use `archive_search.py` + the ledger before calling anything new. Prior hits are diagnostic, never a ban.
2. **Every hypothesis card names the hidden assumption it breaks and the nearest prior result.**
3. **Tags:** [Proved] / [Numerical] / [Idea] / [Refuted]. Never upgrade a tag without evidence.
4. **Calibrate before claiming:** W32.3 window; C5 gate G1 (linear + keyed-flat C5⁴); G27 positive control (≤7, not 9); G0/A38-3 nulls.
5. **Round 1 is independent.** Do NOT read other Wave-1 seat directories until the lead opens Round 2 (prevents anchoring).
6. **Write only inside your seat directory** (`wave1/<your seat>/`), never modify existing files, **no commits**.
7. **CPU only on wick; no 4090** (reserved for UOR). Work via `ssh wick`, repo `/home/callard/shannon`, `.venv/bin/python`; ≤8 threads; big temp files on /mnt/nvme2tb.
8. **No arbitrary limits, no quit language.** A branch closes by proof/counterexample only. Record running jobs; do not silently kill.
9. **Honest negative results are first-class.** If your first test kills the mechanism, say so — that is a successful seat.

## Mandatory deliverables (in `wave1/<seat>/`)
- `README.md` (≤250 lines): 1–2 **Hypothesis Cards** (template below), first-test result and numbers, calibration status, novelty vs prior, verdict.
- scripts + result JSON used for the first test.
- final message to lead: ≤30 lines (what you established, exact numbers, files, next step or kill).

### Hypothesis card template
```
H22-<seat>-<n> <short name>        State: raised|tested|survived|refuted|promoted
Claim (exact, one sentence):
Type: new spectral point | n-uniform bound | construction | structural lemma | exact computation
Assumption broken:
Nearest prior (path:line or citation):
Why not sealed:
Path to Θ(C₇) (3 lines):
First test: <exact; success & kill criteria>
Calibration: W32.3 / G1 / G27 / G0
Result / evidence:
```

## The attack board (Step 21 survivors; see DISPATCH_PLAN §5)
A weighted-pentagon fixed-type gap · B strength-blind OA blueprint (+ idempotence CS, exact-size cuts) · C Face II level-3 (moving-subspace/honeycomb, G27 control) · D tracial n=4 · E mixed Lovász–Motzkin · F char-7 7-integrality · G α(U_lowe_K6) · H external imports (I1–I8) · I physics-native H1–H7 · J wildcards.
**Assumption ledger, kill ledger, hypothesis ledger and blackboard are in this directory.** Add your cards to YOUR README; the lead merges the ledgers.

## Escalation
If you find something decisive (a value drop, a certified 368-set, a new spectral point, a counterexample), message the lead immediately (`send_message` to `lead`) with the exact claim + file pointer.
