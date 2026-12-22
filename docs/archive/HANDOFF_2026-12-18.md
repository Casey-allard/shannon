# HANDOFF — 2026-12-18 session close

> **Post-wave-2 reset (2026-12-18).** W-01 closed the type-refined fractional-Haemers
> relaxation (uniform-C5 calibration failure). The 24-field pan-mathematics synthesis
> was an audit-first negative screen (99 agents, no all-n mechanism), and its F04-C1
> "finite decider" was withdrawn in wave 2 (inertia supermultiplicative; restored
> bracket `10<=nu_2(C7^2)<=12`). Both are archived. The active next-session **design**
> is the invention-first blackboard in
> `research/08_open_exploration/2026-12-18_invention-first-blackboard/` (generate
> without prior-art gates, develop leads across rounds, only then adversarial/prior-art
> checks). The Track W text below is historical context.

> **Session 1 update (2026-12-18).** The invention-first blackboard session 1 ran
> Rounds 0–4 (3 persistent inventors + calculator + librarian + examiner). New small
> results: proximity–Fourier transform, A-I3 refuted, n=2 threshold theorem,
> `p_i<=2/3`, `q=(16,16)` for all 980 max n=2 10-codes, `q=(73,70,81)` and P/q
> variation over 1,016 33-code orbits, nonuniform umbrella `U(C10)=1`, `U({(0,2)})=1/4`.
> Prior-art check found the umbrella body, 980/33-code censuses and row profile are
> prior; `W7=TH(C7^c)`. No lead promoted; no corridor movement. See
> `research/08_open_exploration/2026-12-18_invention-first-blackboard/session1/round4/BOARD_DECISION.md`.

**This is the current handoff.** It supersedes the older `docs/HANDOFF_CLAUDE_STEP19.md` as a working brief (that file remains the historical technical briefing through Stage 41 / Socratic Step 18). The current strategy is [`PLAN.md`](PLAN.md); the one-page state is [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md); the generated campaign index is [`research/README.md`](research/README.md).

## 0. First action: verify, don't trust the summary

```bash
cd '<repo>'
git status --short --branch
git log --oneline -5
python3 -B scripts/research_index.py --check
```

Expected at close: branch `main`, clean, top commit is the session-close commit, index OK. If it disagrees, the repository wins; note the difference before working.

## 1. Ground truth (unchanged this session)

- Goal: $\Theta(C_7)=\lim_n\alpha(C_7^{\boxtimes n})^{1/n}=\lim_n M_{\max}((\mathbb R/3.5\mathbb Z)^n)^{1/n}$.
- Certified corridor: $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$; Lean-certified floor $3.258840066218353$.
- **Both branches are open:** $\Theta(C_7)<\vartheta(C_7)$ and $\Theta(C_7)=\vartheta(C_7)$.
- Calibration: do not over-kill $C_5$ ($\Theta(C_5)=\sqrt5$); the W32.3 window; $\Theta(G_{27})\le7<9=\vartheta(G_{27})$; exact code/null controls. Commands and details: `scripts/calibration_suite.py`, `docs/DISCOVERY_GUIDE.md` §2.
- The latest session produced **no corridor movement**.

## 2. What changed on 2026-12-18

1. **Root identity for C1** (commit `8c9b8a45`; campaign `research/08_open_exploration/2026-12-18_root-identity/`). For $G_p(t)=p^\top(I+tsA)^{\otimes3}p/m=E_q[t^a]$, $D_o=G''(1)-G'(1)^2=-\sum_j(1-t_j)^{-2}$, hence $C_1=R+\sum_j(1-t_j)^{-2}$. A wedge lemma extends the real-root sufficiency criterion, but covers only ~5% of the pool, all positive; no below-line separator. **No proof route.**
2. **Theta variable-split closure** (campaign `2026-12-18_split-closure/`; commits `e70f4958`, `f330a278`).
   - $\mathrm{VSC}(C_7^2)=10.936722073<\vartheta^2=11.006915699$, $\mathrm{VSC}(C_7^3)=36.512219220<\vartheta^3=36.517283269$ (SCS; n=3 not CLARABEL-confirmed).
   - It is the variable-split closure, a sub-relaxation of the full first split closure; hence $t_1(2)\le10.936722$. It is above $\alpha_2=10$.
   - Single split alone does not cut; the intersection over all 49 vertex splits does.
   - **No all-n bound.** VSC is not submultiplicative: $\mathrm{VSC}(C_5)=2<\sqrt5$ but $\mathrm{VSC}(C_5^2)=5>2^2$. Never quote the roots as $\Theta$ bounds.
   - The relative gap $(\vartheta^n-\mathrm{VSC})/\vartheta^n$ fell from 0.6377% at n=2 to 0.01387% at n=3 (factor 46). Candidate W-1 is closed as a finite-level curiosity absent a product theorem.
3. **First higher (Lasserre-2) moment bound for $m_3(3/5)$** (campaign `2026-12-18_m3-global-certificate/`, commits `8cdc40c8` through `4a8fd408`).
   - Exact target locked: $p^*$ support 87, $m^*=2218112/77998197=0.028437990688425785$, $W_{SS}p^*=m^*1$ exactly, off-support min slack $1833619/1949954925=0.00094033917$, $C_1(p^*)=+0.3959177$ (exact).
   - Symmetry: $|\operatorname{Aut}(C_7^3)|=16464$; degree 0..4 monomial orbit counts 1,1,20,564,38276 → 38,862 invariant moment variables. Degree≤2 moment basis dim 59,340. Under translations, Hermitian blocks: one of size 174 and 342 of size 173; under Aut only 20 representative blocks (174 + 19×173).
   - Level-0 DNN lower bound: $0.0273842934$. **Level-2 SCS bound: 0.027516860536** (dual 0.027516785655; gap $7.49\times10^{-8}$; 400 iterations; 33.8 s on wick; res_pri 1.51e-5, res_dual 1.09e-5). It closes **12.58%** of the DNN→m* gap; 0.00092113 remains.
   - n=1 calibration: exact $m_1(3/5)=31/101=0.3069306931$ but Lasserre-2 gives 0.3026910546 (SCS and direct Clarabel agree after fixing the triangle-order convention). The first higher level is not exact even at n=1; don't expect equality.
   - Extra valid cuts $L(x_i^2)\le L(x_i)$, $L(x_ix_j)\ge0$ gave 0.0275162337 (change 6.3e-7, no gain).
   - A direct n=3 Clarabel cross-check used 54 GB and was killed after >3 min; the n=3 bound is **SCS-only, numerical**. CVXPY block construction took 55 GB; use the direct sparse SCS data path (`checks/lasserre2_scs.py`).
   - Current tree: `gap-close` active. Next possible: inspect dual, check order-3 size, branch-and-bound/copositive non-SOS cuts, or finish a certified Lasserre-2 dual.
4. **Documentation cleanup**: old 78KB root README is archived at `docs/archive/README_2026-12-18.md`; old 43KB append-only WORKING_STATE at `memory/archive/WORKING_STATE_2026-12-18.md`. The root README and live state are now short. Never append session diaries to the main README again: write campaign READMEs, and update `HANDOFF.md`/`PLAN.md` only when state/strategy changes.
5. Finished campaigns were closed in the registry; only `2026-12-18_m3-global-certificate` is `active` as of this close.

## 3. Exact things to not get wrong

- **$m_3(3/5)$ is not a $\Theta$ bound.** It is a finite quadratic minimization used in the C1 proof architecture. The only corridor is the one above.
- **$\sqrt{\mathrm{VSC}(C_7^2)}$ and cube root of VSC(C7³) are not capacity bounds.** VSC is not submultiplicative; C5 is the counterexample.
- **Any level-2 value is a numerical relaxation value** unless you produce a rigorous dual certificate. SCS residual 1e-5 is not a proof; CLARABEL n=3 did not confirm.
- **$C_1<0$ local KKT points exist** at supports S62/S65 above the product line (e.g. $m=0.0287362$, C1=-.002049). They are not global minimizers. The global-minimizer C1 inequality is open and fits all data. At p*, C1 is exactly positive.
- **SPC** (below-product strict KKT C1>0) survived at s=3/5 after deeper search (S57 m−T=−6.316e−5, C1=+0.06968; S59 C1=.0774, Θ=.00056). A counterexample below the line would kill that proof route only.
- **F6 window is $(u_1,0.6]$**, not including $u_1$: at $u_1$ the plane lattice is a global minimizer with C1<0. $1/\varphi$ is a structural pin just outside; do not treat it as a capacity exponent.
- **Corridor change requires an all-n bound**; finite $n$ computations never suffice unless multiplicatively controlled. Do not quote a finite-level drop as evidence that $\Theta<\vartheta$.
- **Never restart** theta split closure at n=4 without a product theorem; full fixed-level Lasserre; fixed-order type-LP; uniform O_p; partition rank; entropy-only Shearer; zero-support rank. See `PLAN.md` §3 for the rejected-list reasons.

## 4. Where the detail lives

- Current strategy: [`PLAN.md`](PLAN.md).
- Live short state: [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md).
- Campaign index: [`research/README.md`](research/README.md) — generated from `research/campaigns.json`; newest in `research/08_open_exploration/`.
- This session's main campaigns: `research/08_open_exploration/2026-12-18_root-identity/`, `.../2026-12-18_split-closure/`, `.../2026-12-18_m3-global-certificate/`; earlier same-day campaigns are indexed there.
- Pre-cleanup history: `memory/archive/WORKING_STATE_2026-12-18.md`; older history `memory/WORKING_STATE_HISTORY.md`; search with `scripts/archive_search.py` (use the wick path for large searches; local script path is literal).
- Old guides: `docs/DISCOVERY_GUIDE.md` (historical note added), `docs/HANDOFF_CLAUDE_STEP19.md` (historical). Old root README in `docs/archive/README_2026-12-18.md`.
- Code for level-2: `research/08_open_exploration/2026-12-18_m3-global-certificate/checks/` — `lock_target.py`, `orbit_scope.py`, `block_scope.py`, `lasserre2_sdp.py`, `lasserre2_scs.py`, `lasserre2_clarabel.py`, result JSONs.
- Full exact p* data: in `research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py` (S87/N87) and `lock_target.py` (parse/recheck).

## 5. Next actions

1. Read `PLAN.md` and choose **Track W (weighted C5)** first, with **Track M (mixed Lovász–Motzkin)** as the parallel high-risk bet.
2. Implement Track W's definitions from Step 21 before any new code; uniform C5 calibration is mandatory.
3. The C1/m3 campaign remains active but finite: use it only as calibration/testbed unless you write an all-n inequality or global certificate. Never present a finite Lasserre number as a Θ result.
4. If a track dies, write the logical kill in its campaign README and update one line in `memory/WORKING_STATE.md`; rotate to the next track in `PLAN.md`.

## 6. Reference exact numbers

| Quantity | Value |
| :--- | :--- |
| θ(C7) | 3.3176672073940954 |
| Θ lower (d=700 audit) | 3.2588407547461085 |
| Lean lower | 3.258840066218353 |
| α(C7²), α(C7³) | 10, 33 |
| VSC(C7²), VSC(C7³) | 10.936722073, 36.512219220 (SCS) |
| m3(3/5) target m* | 2218112/77998197 = 0.028437990688425785 |
| DNN lower | 0.0273842934215176 |
| Lasserre-2 SCS lower | 0.027516860536253893 |
| C1(p*) | +0.3959177 |
| W32.3 window for C̄7 | (2.109916264, √5] |
| Aut(C7³) | 16464 |
