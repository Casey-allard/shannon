# PICKUP — start a new session on Θ(C₇)

## 1. Premise check — do this first, before anything else

```bash
cd <repo>
git status --short --branch      # expect: main...origin/main, clean
git log --oneline -4
python3 -B scripts/research_index.py --check   # expect: research_index: OK
python3 -B research/08_open_exploration/2026-12-18_m3-global-certificate/checks/lock_target.py | tail -8
```

The last command should print support 87 and `m_num=2218112, m_den=77998197`. If any of this disagrees, the repository wins: say what differs before doing anything else. Do not trust this note over the files.

Then read, in order: `AGENTS.md`, `CLAUDE.md`, `HANDOFF.md`, `PLAN.md`, `memory/WORKING_STATE.md` (all short). The generated campaign index is `research/README.md`; use `scripts/archive_search.py` for prior art instead of dumping giant archives.

## 2. Off limits

- Never modify `ShannonC7/`, `papers/`, `RESULTS.md`, or any campaign marked `read-only` in `research/campaigns.json`; never change campaign folder names/paths.
- Do not append session diaries to `README.md`, `HANDOFF.md`, or `memory/WORKING_STATE.md`. Work goes in campaign READMEs; only state changes and strategy changes go in those three.
- Do not quote finite-level relaxations as Θ bounds: `sqrt(VSC(C7²))`, VSC(C7³)^{1/3}, or `m3(3/5)` are not Θ(C7) bounds.

## 3. Where we left off (2026-12-18)

The corridor is unchanged: `3.2588407547461085 < Θ(C7) ≤ θ(C7) = 3.3176672073940954`; both branches open. The theta split-closure candidate is closed as finite-level-only (n=2,3 gaps shrink 46×; VSC not submultiplicative). The active finite campaign is the m3(3/5) global certificate: exact m*=2218112/77998197, DNN lower .0273842934, Lasserre-2 SCS .0275168605 (closes 12.58% of gap; n=3 not CLARABEL-confirmed). All other campaigns are closed. The new strategy is `PLAN.md`; the full session handoff is `HANDOFF.md`.

## 4. The next task — id W-01 (do only this, then STOP and report)

**Weighted-C5 type-adaptive test, step 1.** Read the exact weighted-pentagon definitions and constants in `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md` (S1) and the cited Step-19 reduction. Then create a new campaign under `research/08_open_exploration/` via `scripts/research_index.py --new` and:

1. Restate precisely the weighted objects $C(C_5,P)$, $\lambda(C_5,P)$, and the blow-up $C_5[q]$ with $q=(359,19,8,8,348)$; verify $\alpha_w=367$, $\alpha_w^2=134753$, $\vartheta_w\approx367.58856$ from the record.
2. State the exact type-refined relaxation/bound to be computed — do not reuse HTS, θ*, minrank*, or the ordinary Delsarte type-LP (they are θ_w-tight).
3. Compute the smallest $n=2$ type-refined test and the uniform-C5 calibration (must give $5^{n/2}$ exactly); record the dual certificate and residual.
4. Report whether this smallest test gives a gap below $\lambda(C_5,P)$ or only equality/above.

**Done-criterion:** a campaign README with definitions, exact constants, the $n=2$ computation, and a clear numerical/verdict entry; whatever the result, it is recorded.
**Cancel condition:** if the proposed bound is shown to be dominated by a known θ_w-tight relaxation, or the uniform-C5 calibration fails, record that logical kill and stop.
**STOP and report when done; do not start the next task (Track M) in the same turn without the owner's go-ahead.**

After W-01, the prepared alternatives are: Track M (mixed Lovász–Motzkin proportional-rank kernel), Track T (sub-partition-rank tensor invariant, definition-first), the all-n C1/SP/G2 architecture, and optional Track H (PSD sign-rank). Full rationale, calibrations, and stop conditions are in `PLAN.md` §1–§5.

## 5. Orders already carried out (do not repeat)

On 2026-12-18: old 78KB root README moved to `docs/archive/README_2026-12-18.md`; old 43KB `memory/WORKING_STATE.md` moved to `memory/archive/WORKING_STATE_2026-12-18.md`; new short README/state/HANDOFF/PLAN/DECISIONS were written; campaign statuses were cleaned (only `2026-12-18_m3-global-certificate` active); the strategy reviews were completed (see `PLAN.md` §3). Do not redo these moves or repeat the review.

## 6. Standing rules still in force

- Prior-art search before any mechanism: `python3 -B scripts/archive_search.py "<terms>"` (or use wick's path); use names and underlying primitives.
- Calibration Compass: C5 must not drop below √5; W32.3 window for any multiplicative spectral point; G27 ≤7<9; exact-code vs ghost/null controls.
- A finite numerical bound is not a theorem. Use two independent solvers or exact rational certificates; label numeric values; report residuals.
- No arbitrary compute/time caps and no quit talk. Use logical falsifiers (symmetry break, C5 over-kill, reduction to known closed object).
- Heavy SDP/SAT/CP work goes to wick (/home/callard/shannon, .venv); local is for small symbolic work. Do not leave compiled binaries or scratch files before committing.
- Every claim in a campaign README gets a status: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, or conjecture.
- At the end of a task, update the campaign README and (if state changed) one concise line in `memory/WORKING_STATE.md`; never grow the state sheet into a diary.

## 7. What is running

Nothing. No local or wick solver job is active at this close (old completed jobs in the DSH job list are harmless).

## 8. Manifest

```text
MANIFEST
- branch: main                                  check: git branch --show-current
- tree clean: yes                                check: git status --short   (prints nothing)
- docs commit: 99cd7537                          check: git log --oneline --grep='Session close: compact research docs' -1
- research index: OK                             check: python3 -B scripts/research_index.py --check
- active campaigns: exactly 1                    check: python3 -c "import json; print([c['name'] for c in json.load(open('research/campaigns.json'))['campaigns'] if c['status']=='active'])"
- target m*: 2218112/77998197                   check: python3 -B research/08_open_exploration/2026-12-18_m3-global-certificate/checks/lock_target.py
- old README archived: docs/archive/README_2026-12-18.md  check: test -f docs/archive/README_2026-12-18.md
- old state archived: memory/archive/WORKING_STATE_2026-12-18.md  check: test -f memory/archive/WORKING_STATE_2026-12-18.md
- next task: W-01 (weighted C5)                 check: grep -n '^## 4\. The next task' PICKUP.md
- no jobs running: yes                           check: ssh -o BatchMode=yes wick 'pgrep -af "[l]asserre2|[v]sc_"' (no output)
```
