# Pod 1e lead (`pod1-qinfo`) — primary-source audit and Vrana-analogue obstruction

**Agent:** `pod1-qinfo` (Pod 1e lead, quantum information / non-signaling)
**Subteam:** `quantum_information`
**Status of this directory:** primary-source audit verified; the Vrana analogue is **killed as a category error**; the exact finite-poset computations are **numerical/computer-assisted**, with the basic algebraic identities proved by hand.

## 1. Bottom line

1. **The claimed Nov 2026 VP ≠ VNP "flat vs contracting" split is real and has a verifiable primary source — but it is a dichotomy in *Strassen's asymptotic spectrum of tensors*, not in Vrana's graph spectrum Δ(G,≤).**
   - Anthropic's proof of `VP ≠ VNP over every field` (Hexagon `2611.00954v1`, 23 Nov 2026) splits on two hypotheses, **Flat** and **Contracting**.
   - OpenAI's `Euclidean geometry in the asymptotic spectrum of tensors` (24 Nov 2026, 86 pp) proves **Theorem 1.2**: *"Over every field there is a spectral flat of every positive finite dimension."*
   - S. Szeider, Zenodo record **24630109**, DOI **10.5281/zenodo.24630109** (v1, 28 Nov 2026), *Combining Anthropic's proof of VP ≠ VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified*, observes that OpenAI's Theorem 1.2 implies Anthropic's **Flat** hypothesis over every field, ports the two Lean developments, and obtains an unconditional Lean-checked circuit lower bound. The note explicitly leaves **whether the contracting hypothesis also holds open**.
   - This is **verified primary text** (4-page Zenodo note + Lean supplement + 86-page OpenAI preprint fetched 2026-12-20), not a rumor. However, describing it as a *graph* spectral-point dichotomy on $C_7$ vs $\overline{C_7}$ is a category error. There is no such statement in Vrana's Δ(G,≤).

2. **Exact definitions (from the primary texts / ported Lean).**
   - **Tensor spectral point**: nonnegative $F$ on tensors on a finite party set, monotone under restriction, multiplicative under tensor product, additive under direct sum, $F(0)=0,F(1)=1$. Price $H(T)=\log_2 F(T)$. Binary wire $E_{ab}(2)$ gives pseudometric $d_F(a,b)=\log_2 F(E_{ab}(2))$.
   - **Flat (Anthropic `Nc.Flag.CaseOne` / `Paper.Flat`)**: all finite families of points of all Euclidean spaces, with their Euclidean distances, are *prices* (limits of nonnegative multiples $c\,d_F$ of spectral-point pseudometrics).
   - **Contracting (Anthropic `Paper.Contracting`)**: there exist an integer $\mu\ge2$ and real $s\ge1$ with $s^2<\mu$ such that
     $$D(\mu)\le s\,D(1)\quad\text{for every price }w\text{ on } \mathrm{Mat}_\mu(\mathbb F_2),$$
     where $D(r)^2$ is the mean of $|a,a+W|^2$ over all matrices $a$ and rank-$r$ matrices $W$.
   - **OpenAI spectral flat of dimension $d$**: a copy of $\mathbb R^d$ with compatible spectral prices whose binary wires cost their Euclidean lengths.

3. **Vrana Δ(G,≤) has no literal Flat/Contracting counterpart.**
   - Vrana's points are multiplicative graph parameters ($\varphi(K_1)=1$, monotone under co-homomorphisms, multiplicative under $\boxtimes$, additive under $\sqcup$); there are no tensor parties, no wires, no Euclidean site placements, and no matrix-rank contraction predicate $D(\mu)\le sD(1)$.
   - The only faithful graph-side translation of OpenAI's flat-existence theorem is **Vrana's probabilistic refinement theorem** (every spectral point admits an entropy/concavity refinement satisfying (P1)–(P4), Theorem 1.1/1.2 of arXiv:1903.01857). That theorem already holds for every graph spectral point and yields only the known complement-duality and curvature inequalities — not a sub-$\vartheta$ value.
   - On the finite gate/order relaxation, both a **complement-tight** ("flat-analogue") branch and a **complement-slack** ("contracting-analogue") branch satisfy the Species-2 gate inequalities and known Vrana order inequalities while having $\varphi(C_7)<\vartheta(C_7)$, $\varphi(\overline{C_7})>\vartheta(\overline{C_7})$. Thus no disjunction-elimination argument can settle the target on those axioms. Explicit numerical feasibility witnesses (NOT claimed to be spectral points) are in `output.json`.

4. **The target region is exactly the known Vrana curvature asymmetry (recomputed to 70 Decimal digits).**
   - $\vartheta(C_7)=\dfrac{7\cos(\pi/7)}{1+\cos(\pi/7)}=3.317667207394095392733\ldots$
   - $\vartheta(\overline{C_7})=1+\sec(\pi/7)=2.109916264174742382844\ldots$
   - Exact identity $\vartheta(C_7)\vartheta(\overline{C_7})=7$ (checked to $10^{-69}$ in 70-digit Decimal arithmetic; also proved exactly in `agents/p1e-w3` over $\mathbb Z[\rho]$, $\rho=2\cos(\pi/7)$).
   - Any spectral point with $x=\varphi(C_7)<\vartheta(C_7)$ must have
     $$y=\varphi(\overline{C_7})\in\left[\frac7x,\frac73\right],\qquad y\le\varphi(C_5)\le\frac52,\qquad \varphi(C_5)\ge\sqrt5,$$
     and in jumps $j=\log_2(x/3)$, $\bar j=\log_2(y/2)$: $j<\log_2(\vartheta(C_7)/3)=0.1452066772\ldots$, $\bar j>0.0771857441\ldots$, $j+\bar j\ge\log_2(7/6)$.
   - At the Lean lower checkpoint $x=3.2588407547461085$, the window is $y\in[2.1480030866,7/3]$ (or $[2.1480030866,\sqrt5]$ if $\varphi(C_5)=\sqrt5$), $j=0.1193963549$, $\bar j\ge0.1029960664$ bits. At $x=3.29$: $y\in[2.1276595745,2.3333333333]$. These agree with MASTER_OBSTRUCTION_MAP §4.
   - **No mixture of known points enters the target:** the geometric (log-convex) interpolation $h_t(C_7)=\vartheta(C_7)^{1-t}(7/2)^t$ has positive slope $\ln((7/2)/\vartheta(C_7))=0.053501\ldots>0$ and is strictly above $\vartheta(C_7)$ for every $t>0$; same for $\overline{C_7}$. Verified at $t=0,\frac14,\frac12,\frac34,1$ in `output.json`.

5. **Quantum/non-signaling audit (worker `p1e-w3`, independent directory).**
   - Non-signaling zero-error assistance collapses exactly to the fractional packing / fractional clique-cover number $\bar\chi_f(G)$ (Bucket 1): on the gate graphs $C_7\mapsto7/2$, $\overline{C_7}\mapsto7/3$, $C_7^{\boxtimes d}\mapsto(7/2)^d$. It is multiplicative and passes Gate 1 and Gate 2, but fails Gate 3 on $C_7$ ($7/2>\vartheta(C_7)$).
   - Any upper bound bounded pointwise by $\vartheta$ (Beigi/Schrijver/Szegedy-type entanglement-assisted bounds) cannot satisfy the strict Gate-3 requirement on $\overline{C_7}$: $\varphi(\overline{C_7})\le\vartheta(\overline{C_7})$ fails strict inequality. Integer-floor bounds contract to $\vartheta$ as $d\to\infty$.
   - Both are retained as killed candidates with shared-gate records.

## 2. What is proved, what is numerical, what is killed

- **Verified from primary text / hashes:** Zenodo note & supplement MD5 match the Zenodo API; OpenAI arXiv/preprint fetched; the note's Lean bridge theorem `Combined.perm_all_every_field` is present in `sources/vpvnp_supplement/.../Final.lean`; the supplement's `vpvnp_numbers.py` re-runs locally and prints `ALL OK` (42 check lines, exit 0). We did **not** rebuild Lean (the supplement requires Lean 4.34.1 / a 141 GB OpenAI build tree); this is a text + numeric-reproducibility audit, not an independent kernel check.
- **Exact by hand / low-degree algebra:** $\vartheta(C_7)\vartheta(\overline{C_7})=7$; the definitions of Flat/Contracting; the slopes of the geometric interpolation; the rational feasibility-witness inequalities (using $\sqrt5<23/10$).
- **High-precision Decimal (70 digits), not interval-certified:** the displayed $\vartheta$ decimals, the jump values, and the bracket residuals. Independent exact rational-interval checks over $\mathbb Z[\rho]$ are in `agents/p1e-w3/output.json` and `agents/p1e-w2/` (see their reports).
- **Killed:** the literal transplant of the VP≠VNP Flat/Contracting dichotomy onto Vrana's Δ(G,≤) as a $C_7$/$\overline{C_7}$ spectral-point dichotomy (category error). Also killed: geometric interpolation of known spectral points as a route into the sub-$\vartheta$ region; non-signaling-as-sub-$\vartheta$ functional; integer-floor entanglement-assisted bound as a multiplicative functional.

## 3. Files

- `script.py` — self-contained standard-library audit (Decimal 70-digit, no network).
- `output.json` — exact captured stdout (hashes, statement checks, supplement `ALL OK`, crossover check, $\vartheta$ values, target intervals, gate-vector witnesses, log-interpolation).
- `script_stderr.txt` — empty (clean run with `-W error`).
- `sources/` — downloaded primary sources: `vpvnp_note.pdf/.txt`, `vpvnp_supplement.zip` (+ extracted Lean project `vpvnp_supplement/`), `openai_spectral_flats.pdf/.txt`.
- `submission.json` — machine-readable submission.
- `../p1e-w1/`, `../p1e-w2/`, `../p1e-w3/` — the three worker directories; aggregate in `../../SUBTEAM_REPORT.json` and `../../SUBTEAM_REPORT.md`.

## 4. Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information/agents/pod1-qinfo
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json 2> script_stderr.txt
```

No candidate directory is submitted by the lead: this directory proposes no quantitative multiplicative functional; it is an audit/obstruction record. The two worker candidate directories carry their own `manifest.json`, `evaluate.py`, `output.json`, and shared-verifier `gate_result.json` (both passed=false, retained as kills).

## 5. Falsifiers

- A primary text in which "Flat" or "Contracting" is predicated of a Vrana graph spectral point (or of a graph functional's value on $C_7$/$\overline{C_7}$) would refute Section 1's category-error verdict.
- A vanishing/negative $\ln((7/2)/\vartheta(C_7))$ or any known-point interpolation with value $<\vartheta(C_7)$ would refute the interpolation kill.
- A gate-vector witness check failing any listed inequality would refute Section 1.4's finite-relaxation non-exclusion statement.
