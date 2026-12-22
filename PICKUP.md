# PICKUP — start a new session on Θ(C₇)

> **Currency (2026-12-22 repo-organization pass).** This file is navigation and
> durable rules only. It deliberately does **not** restate volatile state, so it
> cannot drift out of date the way a session snapshot does. The live sources of
> truth are:
>
> - **Current state, frontier, corridor numbers:** [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)
> - **Active/closed campaigns and the index:** [`research/campaigns.json`](research/campaigns.json) → [`research/README.md`](research/README.md)
> - **Strategy and the next-task portfolio:** [`PLAN.md`](PLAN.md)
>
> If this file ever disagrees with those, the repository wins. The previous
> 2026-12-18 handoff is archived verbatim at
> [`docs/archive/PICKUP_2026-12-18.md`](docs/archive/PICKUP_2026-12-18.md).

## 1. Premise check — do this first, before anything else

```bash
cd <repo>
git status --short --branch        # expect: main...origin/main, clean
git log --oneline -4
python3 -B scripts/research_index.py --check         # expect: research_index: OK  (correctness gate)
python3 -B scripts/repo_layout_check.py | tail -15   # informational bloat/naming report
```

If `research_index.py --check` disagrees, the repository wins: say what differs
before doing anything else. Do not trust this note over the files.

Then read, in order: `AGENTS.md`, `CLAUDE.md`, `memory/WORKING_STATE.md`,
[`PLAN.md`](PLAN.md), [`HANDOFF.md`](HANDOFF.md) (all short). Use
`scripts/archive_search.py` for prior art instead of dumping giant archives.

## 2. Off limits

- Never modify `ShannonC7/`, `papers/`, `RESULTS.md`, or any campaign marked `read-only` in `research/campaigns.json`; never change campaign folder names/paths.
- Do not append session diaries to `README.md`, `HANDOFF.md`, or `memory/WORKING_STATE.md`. Work goes in campaign READMEs; only state changes and strategy changes go in those three.
- Do not quote finite-level relaxations as Θ bounds: `sqrt(VSC(C7²))`, VSC(C7³)^{1/3}, or `m3(3/5)` are not Θ(C7) bounds.

## 3. Where we left off / what is the next task

Read [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) (current frontier) and
[`PLAN.md`](PLAN.md) (prioritized portfolio), and list active campaigns with:

```bash
python3 -c "import json; [print(c['name']) for c in json.load(open('research/campaigns.json'))['campaigns'] if c['status']=='active']"
```

Pick the next task from those sources. **Do not assume a stale "next task" from an
older handoff** — earlier PICKUP versions named specific tasks that have since
closed. The 2026-12-18 reset and its "orders already carried out" list are in
[`docs/archive/PICKUP_2026-12-18.md`](docs/archive/PICKUP_2026-12-18.md).

## 4. Standing rules still in force

- Prior-art search before any mechanism: `python3 -B scripts/archive_search.py "<terms>"`; use names and underlying primitives.
- Calibration Compass: C5 must not drop below √5; W32.3 window for any multiplicative spectral point; G27 ≤7<9; exact-code vs ghost/null controls.
- A finite numerical bound is not a theorem. Use two independent solvers or exact rational certificates; label numeric values; report residuals.
- No arbitrary compute/time caps and no quit talk. Use logical falsifiers (symmetry break, C5 over-kill, reduction to a known closed object).
- Heavy SDP/SAT/CP work goes to wick (/home/callard/shannon, .venv); local is for small symbolic work. Do not leave compiled binaries or scratch files before committing.
- Every claim in a campaign README gets a status: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, or conjecture.
- At the end of a task, update the campaign README and (if state changed) one concise line in `memory/WORKING_STATE.md`; never grow the state sheet into a diary.
- New campaigns start with `python3 -B scripts/research_index.py --new <phase> <slug> "<question>"` and follow the `_template/` "Folder layout"; commit summaries and pointers, not run-exhaust (see `CONTRIBUTING.md`).

## 5. Manifest (non-volatile checks)

```text
MANIFEST
- branch: main                          check: git branch --show-current
- tree clean: yes                       check: git status --short   (prints nothing)
- research index: OK                    check: python3 -B scripts/research_index.py --check
- layout report runs                    check: python3 -B scripts/repo_layout_check.py >/dev/null
- active campaigns: read from registry  check: python3 -c "import json; print(sum(c['status']=='active' for c in json.load(open('research/campaigns.json'))['campaigns']))"
```