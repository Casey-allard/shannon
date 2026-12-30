# Operating the Shannon C₇ investigation

[Reusable goal](GOAL_PROMPT.txt) · [Mathematical handoff](FRESH_START.md) · [Standing objective](RESEARCH_GOAL.md) · [Workflow](SHANNON_WORKFLOW.md)

This is a capability inventory from 2026-12-30 UTC. Check live availability, access, resource ownership and instructions in each window. A tool listed here may be absent or unauthenticated elsewhere. No new jobs, accounts, spending, external publication or GPU permissions are implied.

## Startup and recovery

1. Use the Shannon checkout. Verify the remote, fetch, inspect divergence and preserve other writers as in [Fresh start](FRESH_START.md#recover-the-project-without-replaying-it). Check the active goal if the client exposes goal tools. Avoid duplicate goals or coordinators. Previous temporary paths, process handles and agents are session-specific.
2. Read [rules](../AGENTS.md), [goal](RESEARCH_GOAL.md), [workflow](SHANNON_WORKFLOW.md), [state](../memory/WORKING_STATE.md) and [board](RESEARCH_BOARD.md). Run `python3 -B scripts/shannon_turn.py` to verify the upstream SHA and locate **Current decision**. That campaign owns the queue. Other records marked active in the registry need not have live jobs. If main advanced, use its instructions and proofs. Older numerical checkpoints in skill files do not supersede current evidence.
3. The [hook configuration](../.agents/hooks.json) describes session-start index repair and state injection, compaction recovery and post-edit indexing. Some clients do not run these hooks. Manually run `python3 -B scripts/archive_index.py --ensure` for a missing or stale index, inspect `.agents/state/hook_errors.log` if present and rerun the turn command after compaction. [setup_env.sh](../scripts/setup_env.sh) installs dependencies and fetches caches. It is for environment setup, not routine startup.
4. Use `python3 -B scripts/shannon_turn.py --journal` filtered to relevant evidence, then read the linked proof and its strongest counterexample. Trace revisions via `git log --oneline origin/main -- <path>` and `git show <sha>:<path>`. Before an idea run `python3 -B scripts/shannon_turn.py --prior "candidate" "underlying primitives"`. Inspect both sets of hits. Search `scripts/archive_search.py` with `--lean`, `--code`, `--all` or `--raw` as needed. Preserve the hidden premise that failed.
5. Inspect the actual process or session for each pending assignment. An observation timeout is inconclusive. Poll the same handle or verify the PID, start time, working directory and outputs before retrying. A response interruption does not establish that external jobs stopped. Recover from the last verified step and avoid resubmitting answered briefs.

## History and search coverage

At handoff the [registry](../research/campaigns.json) has 233 campaigns across eight phases. The [obstruction matrix](OBSTRUCTION_MATRIX.json) has 179 failure records and six seam records, four open. Regenerate counts from main. Use [campaign evidence](CAMPAIGN_EVIDENCE.md) to navigate and [the atlas](MATHEMATICAL_ATLAS.md) and [playbook](SYNTHESIS_PLAYBOOK.md) to connect domains.

| Phases | What to recover |
| --- | --- |
| 01–02 | Spectral conservation, upper-bound barriers, first-principles discovery stages 7–23 |
| 03–04 | Charter probes and specialized attacks including their counterexamples |
| 05–06 | Exact-capacity stages 26–41, Socratic reviews and failed inference steps |
| 07–08 | Mechanism campaigns, later moves, open exploration, checked constructions and live journal |

Follow the active decision for S1. Revisit S3 global spectral bounds, S4 quotient packing and S6 mixed kernels or weighted pentagon when warranted. S2 and S5 are recorded closures with specific hypotheses. Check their exact scope before extrapolating. Search indexed source passages instead of reading giant chronological archives into context.

Casey wants first-principles synthesis. Revisit wave phase and harmonics, higher-dimensional rotations, complementary occupancy, geometric packing, neighbor inference, entropy, statistical mechanics, networking and algorithms when a concrete mechanism connects them to zero-error distinguishability. Carry both the mathematical analogy and the precise point where it can fail. Report what changed for the rate or the first missing implication.

## Coordinator and independent workers

- **Codex** owns the decision, integration and Git operations. Discover the current agent roster and model list, then give each worker a distinct, self-contained problem with revision, allowed files, question and return criteria. The observed client had four concurrent slots including the lead. Recheck in the new window. For economy use a fresh context and an available low-cost model for focused extraction or replay. Here `gpt-6-luna` and `gpt-6.2-sol` were options. Reserve stronger reasoning for substantial proof disputes. Use the client's fresh-context option when choosing a model explicitly.
- **Parallel roles** can include a construction specialist, a converse specialist and a referee who tries the first disputed inequality on known controls. A blind solver gets `python3 -B scripts/shannon_turn.py --blind` after upstream verification. A strategic reviewer receives the indexed context. A numerical verifier should independently implement the key calculation. Reuse a worker for the same unresolved question and send each side the other's strongest witness. Verify final claims yourself. Keep writes disjoint and avoid launching simultaneous coordinators.
- **Gemini through agy** can propose a construction, derive independently, challenge a premise, synthesize all campaigns, audit a proof or check a different field for a missing tool. Use [GEMINI.md](../GEMINI.md) and the [assignment workflow](SHANNON_WORKFLOW.md). Check `agy --version`, `agy models`, `agy agents`, `agy usage` and `agy --help` as needed. The Mac had agy 1.6.6 with Gemini Neon, Carbon, Hydrogen, Helium and orchestrator options. Neon Low served focused briefs. Choose higher effort for hard reviews when available within the authorized quota. A listing alone does not certify access or price.
- The [research skill](../.agents/skills/shannon-c7-research/SKILL.md) covers prior art and calibration. The [swarm skill](../.agents/skills/shannon-c7-swarm/SKILL.md) describes an explicitly requested multi-agent Stage campaign, cross-family adversarial review and two independent audits. Routine delegation does not launch the full swarm. Use the [Lean skill](../.agents/skills/shannon-c7-lean/SKILL.md) for authorized formal work. Follow the current repository protections.

### Rebuild Gemini's strategic input on the Mac

[shannon_context.py](../scripts/shannon_context.py) reads one committed revision, defaulting to the locally fetched origin/main. It prints the objective, phase and campaign summaries, every obstruction with failed premise and escape condition, all seam statements and the live decision. It does not send anything. It excludes uncommitted edits and does not include every proof. Append the relevant proof passages and a new question explicitly.

Set `brief` to the absolute path of the fresh campaign brief and `evidence` to the checked proof or a prepared excerpt. Include the question, expected outcome, source SHA and instructions for inline read-only review without tools. Run from the repository root after checking existing owners. Use a separate blind prompt when independence requires withholding the strategic context.

```sh
review_dir=$(mktemp -d)
python3 -B scripts/shannon_context.py > "$review_dir/index.txt" &&
  cat "$brief" "$review_dir/index.txt" "$evidence" > "$review_dir/input.txt" &&
  printf '\nEND REVIEW INPUT\n' >> "$review_dir/input.txt"
wc -c "$review_dir/input.txt"
```

Check the input and its revision, then launch once in a fresh empty working directory. Record the brief ID, directory and process handle outside Git while pending.

```sh
mkdir "$review_dir/work" &&
  (cd "$review_dir/work" && agy --mode plan --model gemini-4-neon-low \
    -p "$(cat "$review_dir/input.txt")") > "$review_dir/answer.txt" 2> "$review_dir/errors.txt"
```

Use an absolute temporary path. Check the exit status, errors, coverage and answer. The full packet can exceed Linux's per-argument limit. Use the Mac coordinator or split the evidence into explicitly tracked parts and reconcile coverage if the CLI cannot accept one argument. Inspect `agy conversations --help` for a known owned session. Never resume an unrelated conversation. Keep raw output private and out of Git. Store the verified mathematical conclusion, limits, corrections and next decision in the campaign.

## Platforms and compute

| Surface | Capability and limits verified at handoff |
| --- | --- |
| Mac iCloud checkout | macOS on Apple silicon, 16 GiB, 8 logical CPUs. Coordinate, search, run small checks. Use one thread, no multiprocessing and dense float64 dimension ≤500. Python 3.15, CVXPY with CLARABEL, SCS, SciPy, HiGHS and OSQP. Rust/Cargo, Clang++, GitHub CLI, Codex, agy, OpenCode, Docker CLI, elan, Lake and Lean were on PATH. |
| Wick via SSH | Ubuntu 26.04 x86-64, Ryzen 9 9950X with 16 physical cores and 32 hardware threads, AVX2, AVX-512 and vector popcount. 59 GiB reported RAM. Snapshot showed 17 GiB available and 606 GiB free on the checkout filesystem. Recheck both before sizing a job. |
| Wick solvers and builds | Project Python 3.12 in `.venv`. CVXPY listed CLARABEL, SCS, SciPy, HiGHS, GLOP, PDLP and OSQP. SymPy, NumPy, SciPy, OR-Tools and PySAT import specifications were present. GCC/G++, Rust/Cargo, tmux, screen, Docker CLI and gh were found. Lean 4.32.2 under `~/.elan/bin` matches [lean-toolchain](../lean-toolchain). |
| Wick GPU | RTX 4090 with 24,564 MiB, CUDA compiler 13.1 at `/usr/local/cuda/bin/nvcc`. No GPU compute process was listed at inspection. Availability changes. Keep CUDA hidden unless explicitly authorized for Shannon. Leave R4 and other workloads alone even if a snapshot looks idle. |
| GitHub and client tools | GitHub main is authoritative. Git and gh provide CLI access. Rediscover available connectors and permissions each window. Web and paper search, PDF reading, browser, computation, Wolfram, LexLean, Prism, cloud or RunPod integrations may be exposed. Verify actual capabilities before relying on them. No external provisioning, uploads, publication or spending follows from this inventory. |

### Inspect Wick without starting work

```sh
ssh wick 'cd /home/callard/shannon && git status -sb && git rev-parse HEAD
  nproc; uptime; free -h; df -h . scratch
  nvidia-smi --query-gpu=index,name,memory.used,memory.total,utilization.gpu --format=csv
  nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv
  for d in /proc/[0-9]*/cwd; do
    case "$(readlink "$d")" in /home/callard/shannon|/home/callard/shannon/*)
      p=${d%/cwd}; ps -p ${p##*/} -o pid,ppid,comm,etime,pcpu,rss;;
    esac
  done'
```

The inspection shell may appear. Also check known process handles and session IDs because workers can change directories. Do not publish process arguments or other users' data. No Shannon research worker was found at handoff.

On Wick use `cd /home/callard/shannon`, `export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch` and `.venv/bin/python -u -B`. Inspect actual head and resource ownership first. Use the Mac thread settings from [Fresh start](FRESH_START.md) for lightweight checks. Place heavy eligible SAT/SDP work on Wick. Follow the [live compute rule](../memory/WORKING_STATE.md) for discrete searches with packed ternary planes, shifts, XOR, popcount and byte arithmetic. Check modular overflow semantics against a scalar reference. Keep scratch clean and do not touch `/mnt/nvme2tb/`.

Before a long run state the mathematical decision each outcome changes, the inputs and revision, the resource owner, a positive control and observable milestones. Capture a PID or session, working directory, output locations and recovery instructions. Check progress before retrying. Never treat elapsed time or a solver's reported status as a proof.

## Verification and delivery

Apply W32.3, pentagon, nonlinear keyed pentagon and Haemers controls. For numerics check independent solvers and residuals, then obtain exact witnesses or certified margins for consequential claims. Honor [protected paths](../AGENTS.md). Lean, Lake, [axiom checks](../scripts/verify_axioms.sh) and [end-to-end verification](../verify/run_e2e.sh) are available for approved formalization. Presence of a toolchain is not a completed proof.

Update the active decision and numbered evidence together for mathematical results. Maintain compact state when warranted. Run the research index, atlas, calibration and health checks, inspect explicit staged paths, commit and push to main, verify the remote hash and fast-forward only clean idle checkouts per [sync procedure](SHANNON_WORKFLOW.md#sync-and-verify). Report the exact interval, the strongest surviving objection and the next decision. Keep the objective active until the exact asymptotic value is verified.
