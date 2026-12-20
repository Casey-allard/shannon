# 2026 12 20 144agent global tournament

| Field | Value |
| :--- | :--- |
| Status | active (Round 1 running) |
| Started | 2026-12-20 |
| Question | Can six isolated 24-agent pods, filtered by the Buckets 1-28 map and executable Species 1/2 gates, produce a verified all-d mechanism or exhaustive new obstruction for Theta(C7)? |
| Builds on | `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28), the exp111 high-d record codes, and the Vrana five-axiom formulation in map §5 |
| Assumption it breaks | It forbids all five auto-rejected families and asks each pod to name the specific closed assumption it breaks; no candidate enters the pool without a runnable 60-second gate |

## Plan

Round 1 (hours 0–4, isolated divergence): 144 teammates in six 24-agent pods.
The shared protocol, word-for-word global rules, artifact contract, and isolation
constraints are in `COMMON_BRIEF.md`. The executable gate is
`checks/verify_candidate.py`; templates are in `templates/`.

- Pod 1: six four-agent cross-domain transplant sub-teams.
- Pod 2: five-axiom Vrana dual-corner search (Species 2).
- Pod 3: global-in-d optimal-face dichotomy (Species 1), d=4..7.
- Pod 4: d=6,7,8 extremal witness and counterexample lab.
- Pod 5: scratch-only Lean 4 staging and formalization.
- Pod 6: adversarial gate harness, duplicate audit, `SYNC_01.md`.

Round-1 start: 2026-12-20 17:43 EST. Hard-sync target: 2026-12-20 21:43 EST.
At the barrier the root freezes pod writes, Pod 6 audits every candidate, and
dead teams are reallocated to surviving partials or a fresh Pod-1 transplant.

## Log

Dated entries, newest last. Record negative results too.

- **2026-12-20 17:43 EST** — Campaign created. Baseline protocol, Bucket 1–28
  JSON, candidate templates, and the 60-second Species 1/2 gate are in place.
  Gate self-test: `8/8 PASS` (`python3 -B checks/verify_candidate.py --selftest`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

What changed in the corridor or in the diagnostic map, and what the next campaign should try.
