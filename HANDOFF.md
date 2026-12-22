# HANDOFF — navigation and durable traps for Θ(C₇)

> **Currency (2026-12-22 repo-organization pass).** This file no longer carries
> volatile session state, so it cannot drift out of date. Live sources of truth:
>
> - **Ground truth, corridor, current frontier:** [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)
> - **Campaigns, statuses, index:** [`research/campaigns.json`](research/campaigns.json) → [`research/README.md`](research/README.md)
> - **Strategy / next actions:** [`PLAN.md`](PLAN.md)
>
> The full 2026-12-18 session handoff (what changed, exact numbers, next actions
> as of that date) is archived verbatim at
> [`docs/archive/HANDOFF_2026-12-18.md`](docs/archive/HANDOFF_2026-12-18.md);
> older briefings are in `docs/archive/` and `memory/archive/`.

## 0. First action: verify, don't trust the summary

```bash
cd '<repo>'
git status --short --branch
git log --oneline -5
python3 -B scripts/research_index.py --check
```

Expected: branch `main`, clean, index OK. If it disagrees, the repository wins;
note the difference before working.

## 1. Exact things to not get wrong

- **$m_3(3/5)$ is not a $\Theta$ bound.** It is a finite quadratic minimization used in the C1 proof architecture. The only corridor is the one recorded in `memory/WORKING_STATE.md`.
- **$\sqrt{\mathrm{VSC}(C_7^2)}$ and the cube root of VSC(C7³) are not capacity bounds.** VSC is not submultiplicative; C5 is the counterexample.
- **Any level-2 value is a numerical relaxation value** unless you produce a rigorous dual certificate. An SCS residual near 1e-5 is not a proof, and a second solver has not always confirmed one.
- **Local KKT points are not global minimizers.** C1<0 local KKT points exist above the product line; they are not violations of the global-minimizer inequality. Check global optimality before drawing a conclusion.
- **F6 window is $(u_1,0.6]$**, not including $u_1$: at $u_1$ the plane lattice is a global minimizer with C1<0. $1/\varphi$ is a structural pin just outside; do not treat it as a capacity exponent.
- **Corridor change requires an all-n bound**; finite $n$ computations never suffice unless multiplicatively controlled. Do not quote a finite-level drop as evidence that $\Theta<\vartheta$.
- **Check the closed-families list before restarting anything.** `memory/WORKING_STATE.md` (§"Closed families") and `PLAN.md` record what is closed and why; do not rerun a closed family without explaining which hypothesis is broken.

## 2. Where the detail lives

- Live short state + frontier: [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)
- Current strategy / next actions: [`PLAN.md`](PLAN.md)
- Campaign index: [`research/README.md`](research/README.md) (generated from `research/campaigns.json`)
- Durable decisions: [`DECISIONS.md`](DECISIONS.md)
- Historical handoffs/briefings: `docs/archive/`, `docs/HANDOFF_CLAUDE_STEP19.md`, `memory/archive/`
- Search everything: `python3 -B scripts/archive_search.py "<concepts>"`

## 3. Reference: how to read the state quickly

```bash
# active campaigns
python3 -c "import json; [print(c['name']) for c in json.load(open('research/campaigns.json'))['campaigns'] if c['status']=='active']"
# certified corridor and current frontier
sed -n '1,20p' memory/WORKING_STATE.md
# repo bloat/naming report (non-blocking)
python3 -B scripts/repo_layout_check.py | tail -15
```