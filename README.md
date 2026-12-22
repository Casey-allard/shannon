# Shannon capacity of the 7-cycle

Research repository for the exact value of

$$\Theta(C_7)=\lim_{n\to\infty}\alpha(C_7^{\boxtimes n})^{1/n}.$$

The certified bounds are

$$3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954,$$

with the Lean-certified floor $3.258840066218353$. Both $\Theta(C_7)<\vartheta(C_7)$ and $\Theta(C_7)=\vartheta(C_7)$ remain open.

**New agent: start with [`PICKUP.md`](PICKUP.md)** — premise check, read order, and standing rules. For the full state and strategy see [`HANDOFF.md`](HANDOFF.md) and [`PLAN.md`](PLAN.md). [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) is the short live state sheet; the generated campaign index is [`research/README.md`](research/README.md).

## What is here

| Path | Contents |
| :--- | :--- |
| [`PICKUP.md`](PICKUP.md) | Starting prompt for the next session: premise check, read order, off-limits, standing rules |
| [`HANDOFF.md`](HANDOFF.md) | Navigation and durable traps; live state lives in `memory/WORKING_STATE.md` |
| [`PLAN.md`](PLAN.md) | Strategy and prioritized research plan for the next session |
| [`DECISIONS.md`](DECISIONS.md) | Durable decisions from the 2026-12-18 cleanup/strategy reset |
| [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) | Compact state: bounds, current frontier, pointers |
| [`research/README.md`](research/README.md) | Index of every campaign, generated from `research/campaigns.json` |
| [`research/08_open_exploration/`](research/08_open_exploration/) | Newest work, 2026-12-18 onward |
| [`docs/DISCOVERY_GUIDE.md`](docs/DISCOVERY_GUIDE.md) | Prior long-form guide to methods and pitfalls (2026-12-17) |
| [`docs/HANDOFF_CLAUDE_STEP19.md`](docs/HANDOFF_CLAUDE_STEP19.md) | Historical briefing through Stages 41 / Socratic Step 18 |
| [`docs/archive/README_2026-12-18.md`](docs/archive/README_2026-12-18.md) | Previous root README, archived verbatim |
| [`memory/archive/WORKING_STATE_2026-12-18.md`](memory/archive/WORKING_STATE_2026-12-18.md) | Full pre-cleanup working-state log, archived verbatim |
| [`ShannonC7/`](ShannonC7/) | Read-only pure-kernel Lean 4 library: 74 files, 20,010 theorems, 0 `sorry` |
| `papers/`, `external/`, `verify/`, `search/` | Papers, external certificates, audit harness, original search code |

Search the archive without reading it whole:

```
python3 -B scripts/archive_search.py "<concepts>"
python3 -B scripts/research_index.py --check    # validate the campaign index
```

On wick (the 32-CPU remote used for heavy computation), the repository is `/home/callard/shannon` and its Python is `/home/callard/shannon/.venv/bin/python`. The local iCloud checkout is not the machine for large SDPs.

## Current state at a glance (snapshot 2026-12-18 — for live state see [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md))

- **Closed / no live all-n mechanism yet**: constant-degree positivity/quantum relaxations, rank and partition-rank bounds, local/marginal entropy, unsigned-Fourier, finite-state periodic codes, and the theta split-closure candidate (it gives only shrinking finite-level gaps).
- **Last session (2026-12-18)**: exact root-identity identity and negative separator test; variable-split closure on $C_7^2$ and $C_7^3$ (`10.936722 < theta^2`, `36.512219 < theta^3`) with no all-n implication; first symmetry-reduced Lasserre-2 bound for $m_3(3/5)$: `0.02751686` vs target `0.02843799`.
- **Live lead**: the conditional $C_1$ architecture (`C1≥0` at global minimizers for all $n$, plus SP and G2) implies $\Theta<\vartheta$. All premises are open. Its finite bottleneck is certifying the global minimizer of $m_3(3/5)$ (current Lasserre-2 lower bound still far short).
- **Current strategic reset**: see [`PLAN.md`](PLAN.md) for the new multi-track attack portfolio; do not rerun a closed family without explaining which hypothesis is broken.
