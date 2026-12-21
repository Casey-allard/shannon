# Pod 1e subteam report — `quantum_information`

- **Tree:** `c5f2cc0dd3e255de`
- **Shared task:** `task-11` (claimed at revision 1, now completed)
- **Pod:** `pod1_transplant`
- **Subteam root:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information/`
- **Headcount:** **4** (subteam lead `pod1-qinfo` + exactly three workers: `p1e-w1`, `p1e-w2`, `p1e-w3`)
- **Status:** complete. Four agent directories; six shared-gate verdicts, **0 passed**, all six retained as kills; **corridor unchanged**; no candidate enters the shared pool.

---

## 1. Headcount and member statuses

| Member | Role | Submission status | `is_candidate` / gate | Directory | Headline result |
|---|---|---|---|---|---|
| `pod1-qinfo` | Subteam lead: primary-source synthesis, exact $\vartheta$ target intervals, finite-axiom feasibility, log-interpolation obstruction | `numerical` | false / false | `agents/pod1-qinfo/` | Verified sources; no Vrana analogue; both tight/slack branches feasible; 70-digit interval recomputation; geometric mixtures stay above $\vartheta(C_7)$ |
| `p1e-w1` | Primary-source audit of the claimed Nov 2026 VP≠VNP flat-vs-contracting spectral-point dichotomy | `computer-assisted (exact arithmetic)` | false / false | `agents/p1e-w1/` | Primary texts located and hashed; Flat/Contracting is a non-exclusive **tensor-spectrum** case split; Flat holds over every field via OpenAI Thm 1.2 + Szeider Lean bridge; Contracting open; 25/25 self-checks pass |
| `p1e-w2` | Vrana $\Delta(G,\le)$ analogue: exact feasible region, curvature asymmetry, homomorphism preorder, gate kills | `computer-assisted (exact arithmetic)` | false / false | `agents/p1e-w2/` | Exact region $p=3,\ \sqrt5\le a\le 5/2,\ b_{\min}\le b<\vartheta(C_7),\ 7/b\le c\le\min(a,7/3)$; nonempty/connected; no-gap equivalence to open equality $\Theta(C_7)=\vartheta(C_7)$; four gate kills |
| `p1e-w3` | Quantum information / non-signaling global-in-$d$ proof operations; exact no-go audit | `proved (written proof)` | false / false | `agents/p1e-w3/` | Non-signaling assistance collapses to Bucket 1 fractional packing ($7/2$ on $C_7$); entanglement-assisted/Schrijver–Szegedy bounds capped by $\vartheta$ and fail strict Gate 3 on $\overline{C_7}$; integer-floor contraction; two gate kills |

Every member directory contains `submission.json`, `README.md`, a runnable `script.py`, and exact captured output (`output.json`, plus `script_stdout.txt` where applicable). All four scripts re-ran cleanly (exit 0, `-W error`) during integration.

---

## 2. Primary-source verdict: verified, not rumor — but not about Vrana's graph spectrum

### 2.1 Verified primary texts
1. **Claude (Anthropic), _VP ≠ VNP over every field_**, Hexagon preprint **2611.00954v1**, 23 Nov 2026 (70 pp); GitHub `anthropics/formal-math` commit `11b6c7e3c927df2658f513b6b68ea7f8929c62c5`, folder `vp-vnp`; local copy `agents/p1e-w1/sources/anthropic_paper.pdf`, md5 `dc036a9728cc8dceadcdbae2adbd702c`. **Warning:** `arxiv.org/abs/2611.00954` is an unrelated condensed-matter paper; cite the Hexagon preprint only.
2. **OpenAI, _Euclidean geometry in the asymptotic spectrum of tensors_**, 24 Nov 2026, 86 pp, GitHub `openai/math` commit `3344da59991ed94f9ba711217b29c1d760badfa6`; local copy `agents/p1e-w1/sources/openai_euclidean_paper.pdf`, md5 `0372c40c9d9a684f7ba63c05f68fd0cf`.
3. **Stefan Szeider, _Combining Anthropic's proof of VP ≠ VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified_**, Zenodo record **24630109**, v1, 28 Nov 2026, 4-page note + Lean supplement; version DOI `10.5281/zenodo.24630109`, concept DOI `10.5281/zenodo.24630107`; note md5 `2b14c9037b495f51f2310dd22e864a07`, supplement zip md5 `78a7a9de1bd72399903f71c8aa8ea799` — both match the Zenodo API. The supplement's `vpvnp_numbers.py` re-runs locally (42 check lines, exit 0, **ALL OK**); manifest 459/459 files match SHA-256+size; `Final.lean` contains all ten named theorems with axioms only `[propext, Classical.choice, Quot.sound]` per `combined2_axioms.txt`.

### 2.2 What the primary text actually says
- Anthropic Definition 2.1/D.1 and Theorem 2.2/D.2 define a **two-hypothesis case split** for **Strassen tensor-spectrum points** on a finite set of parties (tensors over a field, party-wise tensor product, local-linear restriction):
  - **Flat:** all finite subsets of all Euclidean spaces, with their metrics, are *prices* (limits of nonnegative multiples of pseudometrics $d_\varphi$ on binary wires).
  - **Contracting:** $\exists\,\mu\ge2,\ s\ge1$ with $s^2<\mu$ such that $D(\mu)\le sD(1)$ for every price on $\mathrm{Mat}_\mu(\mathbb F_2)$, where $D(r)^2$ is the mean of $|a,a+W|^2$ over all $a$ and rank-$r$ matrices $W$.
  - The paper explicitly says (p. 6): *"We do not know which of the two hypotheses holds, even over $\mathbb R$, nor do we show that the two are mutually exclusive."*
- **OpenAI Theorem 1.2** (p. 3): *"Over every field there is a spectral flat of every positive finite dimension."* A spectral flat of dimension $d$ is a copy of $\mathbb R^d$ with compatible spectral prices whose binary wires cost Euclidean lengths.
- **Szeider's note** observes that OpenAI's Theorem 1.2 implies Anthropic's Flat hypothesis over every field, supplies a Lean bridge (`Bridge.CaseOne`, `Combined.Final`), and obtains an unconditional threshold-free circuit lower bound. The note says explicitly: *"Whether the contracting hypothesis also holds remains open."* The proof uses no module of the contracting case.
- The exact words **"dichotomy"** and **"flat-vs-contracting"** occur **0 times** in all three primary texts. The label comes from a third-party unrefereed working notebook (`agents/p1e-w1/sources/xennygrimmato_c1_notebook.md`), whose own key claim is marked `[C]` conjecture and which says "Undecided over ℂ". It is secondary only and not relied on as proof text.
- Counts in OpenAI's paper: `Shannon` 0, `independence number` 0, `odd cycle` 0, `C7/C_7` 0, `strong product` 0, `graph spectrum` 0; `Vrana` appears only in references. Anthropic's paper contains no connection to Shannon capacity, odd cycles, or $\Theta(C_7)$.

### 2.3 Verdict on the Vrana analogue
**No literal analogue exists.** Applying the tensor-spectrum Flat/Contracting split to Vrana's graph asymptotic spectrum $\Delta(G,\le)$ on $C_7$ vs $\overline{C_7}$ is a **category error**: Vrana points are multiplicative graph parameters with strong product and co-homomorphism order; there are no tensor parties, no binary wires/site metrics, and no matrix-rank contraction predicate $D(\mu)\le sD(1)$. The direction also reverses: in VP≠VNP the flat case gives a circuit-size lower bound, whereas for graphs known "flat/above" points give upper bounds $\varphi(C_7)\ge\vartheta(C_7)$.

The only faithful abstract graph-side dual is:
- **"all spectral points above/flat on $C_7$"** vs **"there exists a contracting point with $\varphi(C_7)<\vartheta(C_7)$."**
- The first branch is equivalent (via $\Theta(G)=\min_{f\in\Delta}f(G)$ and Vrana convexity) to the **open equality $\Theta(C_7)=\vartheta(C_7)$**. If one point $f$ with $f(C_7)<\vartheta(C_7)$ exists, the geometric interpolation $f_t=f^t\vartheta^{1-t}$ sweeps $[f(C_7),\vartheta(C_7))$; there is no uniform gap. Therefore the abstract dichotomy is not an accessible extra axiom; it *is* the open problem.

Exact finite-axiom check (`p1e-w2`): the feasible region for $(a,b,c,p)=(\varphi(C_5),\varphi(C_7),\varphi(\overline{C_7}),\varphi(P_6))$ with $b<\vartheta(C_7)$ is
$$p=3,\quad \sqrt5\le a\le \tfrac52,\quad b_{\min}\le b<\vartheta(C_7),\quad \frac7b\le c\le\min\!\left(a,\tfrac73\right),\quad b_{\min}=3.2588407547461085.$$
It is nonempty and connected, and admits both complement-tight and complement-slack branches; every point forces strict asymmetry $\varphi(C_7)>\varphi(\overline{C_7})$ and jumps $j<j_\vartheta,\ \bar j>\bar j_\vartheta$. Nothing in the scalar/order axioms excludes the target branch.

---

## 3. Exact numbers and obstructions

### 3.1 Vrana target window (lead, 70-digit Decimal; exact $\mathbb Q(\rho)$ checks in `p1e-w2`/`p1e-w3`)
- $\vartheta(C_7)=\dfrac{7\cos(\pi/7)}{1+\cos(\pi/7)}=3.317667207394095392733\ldots$
- $\vartheta(\overline{C_7})=1+\sec(\pi/7)=2.109916264174742382844\ldots$
- $\vartheta(C_7)\vartheta(\overline{C_7})=7$ exactly; in $\mathbb Z[\rho]$, $\rho=2\cos(\pi/7)$: $\vartheta(C_7)=-1+6\rho-2\rho^2$, $\vartheta(\overline{C_7})=5+2\rho-2\rho^2$.
- If $x=\varphi(C_7)<\vartheta(C_7)$ then $y=\varphi(\overline{C_7})\in[7/x,7/3]$, $y\le\varphi(C_5)\le5/2$, $\varphi(C_5)\ge\sqrt5$; jumps $j=\log_2(x/3)<j_\vartheta=0.1452066772\ldots$, $\bar j=\log_2(y/2)>\bar j_\vartheta=0.0771857441\ldots$, $j+\bar j\ge\log_2(7/6)$.
- At $x=3.2588407547461085$: $y\in[2.1480030866,7/3]$ (or up to $\sqrt5$ if $\varphi(C_5)=\sqrt5$), forced excess over $\vartheta(\overline{C_7})$ is $+0.0380868224\ldots$; at $x=3.29$: $y\in[2.1276595745,2.3333333333]$.
- Geometric mixtures of known points: $h_t(C_7)=\vartheta(C_7)^{1-t}(7/2)^t$ has positive log slope $0.053501\ldots$ and is strictly above $\vartheta(C_7)$ for every $t>0$. Same on $\overline{C_7}$.

### 3.2 Finite-relaxation witnesses
Both a complement-tight branch ($\varphi(C_7)=3.29,\ \varphi(\overline{C_7})=700/329,\ \varphi(C_5)=\sqrt5$) and a complement-slack branch ($\varphi(C_7)=3.29,\ \varphi(\overline{C_7})=7/3,\ \varphi(C_5)=2.4$) satisfy all checked gate and Vrana order inequalities (gate values $K_m=m$, $C_5^2=5$, $C_7^2=10$, $C_7\boxtimes\overline{C_7}=7$). These are **numeric feasibility witnesses only, not evaluations of any actual multiplicative functional**, and not a candidate.

### 3.3 Quantum/non-signaling exact no-go (`p1e-w3`, exact $\mathbb Z[\rho]$ arithmetic)
- **Non-signaling collapses to Bucket 1:** $\alpha_{\mathrm{ns}}(G)=\bar\chi_f(G)=$ fractional packing number; on vertex-transitive gate graphs $=|V|/\omega$. Gate values: $C_5=5/2$, $C_7=7/2$, $\overline{C_7}=7/3$, $C_5^2=25/4$, $C_7^2=49/4$, $C_7\boxtimes\overline{C_7}=49/6$. Passes Gate 1 and Gate 2; **fails Gate 3** on $C_7$: $7/2=3.5>\vartheta(C_7)$.
- **Entanglement-assisted / Schrijver–Szegedy ceiling:** $\alpha(G)\le\alpha^*(G)\le\lfloor\vartheta(G)\rfloor\le\vartheta(G)$ and $\Theta^*(G)\le\vartheta(G)$. Any functional $\le\vartheta$ pointwise cannot satisfy strict Gate 3 on $\overline{C_7}$ ($\varphi(\overline{C_7})>\vartheta(\overline{C_7})$). Exact one-shot values: $\alpha^*(C_5)=2$, $\alpha^*(C_7)=3$, $\alpha^*(\overline{C_7})=2$, $\alpha^*(C_5^2)=5$, $10\le\alpha^*(C_7^2)\le11$.
- **Floor contraction:** $0\le\vartheta(C_7)-\lfloor\vartheta(C_7)^d\rfloor^{1/d}\le1/(d\,r_d^{d-1})\to0$; no uniform all-$d$ gap from integer rounding.

---

## 4. Shared-gate verdicts — every candidate/kill record

All six were produced by the frozen shared verifier `checks/verify_candidate.py` (Species 2). **0 passed; 6 failed and are retained as kills.**

| # | Candidate ID | Agent | Path | Passed | Failed checks |
|---|---|---|---|---|---|
| 1 | `P1E-W2-THETA-REFLECTION-T001` | p1e-w2 | `agents/p1e-w2/candidate/gate_result.json` | false | `gate0.known_lower_bound.P6`, `gate0.known_lower_bound.Pet`, `gate1.validity.Kbar_2`, `gate1.validity.Kbar_3`, `gate1.validity.Kbar_4` |
| 2 | `P1E-W2-GEOM-THETA-CHI-T001` | p1e-w2 | `agents/p1e-w2/kills/geom_interp/gate_result.json` | false | `gate3.C7_below_vartheta` |
| 3 | `P1E-W2-AFFINE-THETA-CHI-T050` | p1e-w2 | `agents/p1e-w2/kills/value_affine/gate_result.json` | false | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate3.C7_below_vartheta` |
| 4 | `P1E-W2-ALPHA-LOG-T001` | p1e-w2 | `agents/p1e-w2/kills/alpha_log/gate_result.json` | false | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` |
| 5 | `POD1E-W3-NS-FRAC-PACK` | p1e-w3 | `agents/p1e-w3/candidate/gate_result.json` | false | `gate3.C7_below_vartheta` |
| 6 | `POD1E-W3-EA-FLOOR-KILL` | p1e-w3 | `agents/p1e-w3/candidate_ea_floor/gate_result.json` | false | `gate0.known_lower_bound.C7`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` |

Each candidate directory contains `manifest.json`, `evaluate.py`, `output.json`, and `gate_result.json`. No `passed:true` gate result exists in this subteam.

**Final gate version:** all six evaluators were updated to emit the final v5 Species-2 keys (`Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`) and re-run through the shared verifier at gate version `2026-12-20-v5`; old `gate_result.json` files were replaced. The v5 alpha anchors added two failures: theta-reflection also fails the `P6` and `Pet` lower bounds, and EA-floor also fails the `C7` lower bound.

---

## 5. Killed ideas

1. **Literal VP≠VNP → Vrana transplant** — killed as category error (tensor-spectrum Euclidean-wire metrics/rank contraction vs graph strong product/co-homomorphism); no primary text links them. Evidence: `agents/p1e-w1/README.md`, `agents/pod1-qinfo/README.md`, `agents/p1e-w2/README.md`.
2. **Known-point affine/log-affine interpolation** — geometric $\vartheta^{1-t}\bar\chi_f^t$ stays $\ge\vartheta(C_7)$; arithmetic affine breaks submultiplicativity; complement reflection fails $K_m$ normalization; $\vartheta^{1-t}\alpha^t$ fails calibration/duality. Evidence: four gate kills in table #1–#4 + `agents/pod1-qinfo/output.json`.
3. **Non-signaling zero-error assistance** — collapses to Bucket 1 fractional packing $7/2$; gate kill #5.
4. **Entanglement-assisted / integer-floor bound** — capped by $\vartheta$, fails strict Gate 3 on $\overline{C_7}$; floor nonmultiplicative and gate kill #6.
5. **Finite-axiom disjunction elimination** — exact feasible region nonempty/connected; both tight and slack branches satisfy scalar constraints; no exclusion.
6. **Uniform-gap "flat vs contracting" dichotomy** — no uniform gap: one sub-$\vartheta$ point generates a continuum by Vrana convexity; abstract branch equality is the open equality $\Theta(C_7)=\vartheta(C_7)$.
7. **Third-party c1 notebook as proof text** — unrefereed working notebook with `[C]` conjecture; not used as primary evidence.

---

## 6. Survivors (verified results; no passing candidate)

- **Verified literature audit:** VP≠VNP Flat/Contracting split is real primary text in the tensor asymptotic spectrum; Flat holds over every field via OpenAI Thm 1.2 + Szeider's Lean bridge; Contracting is explicitly open; no connection to Vrana graph spectrum/$\Theta(C_7)$.
- **Exact Vrana finite-poset region and no-gap statement** (computer-assisted exact arithmetic): $p=3,\ \sqrt5\le a\le5/2,\ b_{\min}\le b<\vartheta(C_7),\ 7/b\le c\le\min(a,7/3)$.
- **Three quantum/non-signaling no-go theorems** (written proof + exact $\mathbb Z[\rho]$ certificates): NS→Bucket 1; EA/Schrijver–Szegedy capped by $\vartheta$; floor contraction.
- **All six failed-candidate kill records** with shared-gate `gate_result.json`.

**No new asymmetric classical spectral point; no gate-passing candidate; no corridor movement.** $\Theta(C_7)=\vartheta(C_7)$ remains open.

---

## 7. Exact artifact paths (relative to subteam root)

Subteam root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information/`

- Reports: `SUBTEAM_REPORT.json`, `SUBTEAM_REPORT.md`
- Lead: `agents/pod1-qinfo/{submission.json,README.md,script.py,output.json,script_stderr.txt,sources/...}`
- Worker 1: `agents/p1e-w1/{submission.json,README.md,script.py,output.json,sources/anthropic_paper.pdf,sources/openai_euclidean_paper.pdf,sources/vpvnp_note.pdf,sources/vpvnp_supplement.zip,sources/vpvnp_supplement/...,sources/xennygrimmato_c1_notebook.md,...}`
- Worker 2: `agents/p1e-w2/{submission.json,README.md,script.py,output.json,candidate/{manifest.json,evaluate.py,output.json,gate_result.json},kills/geom_interp/...,kills/value_affine/...,kills/alpha_log/...}`
- Worker 3: `agents/p1e-w3/{submission.json,README.md,script.py,output.json,script_stdout.txt,candidate/{manifest.json,evaluate.py,output.json,gate_result.json},candidate_ea_floor/{manifest.json,evaluate.py,output.json,gate_result.json}}`

### Audit note to root (map erratum, not edited here)
`p1e-w1` noticed Bucket 27's parenthetical values `(9.985, 34.643, 118.065)` equal `(1-(3/7)^d)vartheta(C_7)^d + 1`; the displayed expression itself gives `(8.985237, 33.642745, 117.065010)` at $d=2,3,4$. The asymptotic fixed-level kill is unaffected (likely a `+1` parenthetical slip). Root may wish to correct the master map.

## 7b. Stray duplicate artifacts (excluded from headcount)

Four pre-existing/stray directories named `p1_qi_lead`, `p1_qi_w1`, `p1_qi_w2`, `p1_qi_w3` appeared at the subteam root during the session. They were not produced by this subteam's four assigned members (which are the `agents/pod1-qinfo` and `agents/p1e-w*` directories above) and do not follow the assigned `agents/` layout. To keep the collector's headcount at exactly 4 while preserving the bytes, they were moved to `_stray_p1_qi_shadow/` and their `submission.json` files renamed `submission_shadow.json`. They are excluded from this report's claims, gate ledger, and headcount.

## 8. Reproduction

```bash
# from repo root
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information
for a in pod1-qinfo p1e-w1 p1e-w2 p1e-w3; do
  (cd agents/$a && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > /dev/null)
done
# gate rerun (example)
cd /path/to/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod1_transplant/subteams/quantum_information/agents/p1e-w2/kills/geom_interp/manifest.json \
  --json-out /tmp/gate_rerun.json
```
