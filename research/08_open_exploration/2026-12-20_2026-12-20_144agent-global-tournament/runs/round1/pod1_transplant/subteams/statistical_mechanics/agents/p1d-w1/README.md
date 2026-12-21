# p1d-w1 — Primary-source audit of the claimed Nov-2026 VP ≠ VNP "flat-vs-contracting spectral-point dichotomy" and its transfer to Vrana's Δ(G,≤) on C₇ vs C̄₇

| Field | Value |
|---|---|
| Agent | `p1d-w1` |
| Pod / subteam | `pod1_transplant` / `statistical_mechanics` |
| Task | Primary-source audit + logical-transfer test (no new candidate functional) |
| Status | **killed** (claimed dichotomy absent from primary record; no transfer to Δ(G,≤)) |
| Status detail | Text/hash audit deterministic and reproducible; window arithmetic elementary numeric; no Lean, no candidate, no gate run |
| Files | `script.py`, `output.json`, `run_stdout.txt`, `TRANSFER_ANALYSIS.md`, `evidence/` (verbatim snapshots + `MANIFEST.sha256`) |

## Verdict

**The claimed Nov-2026 VP ≠ VNP "flat-vs-contracting spectral-point dichotomy" is not present
in either named primary text.** The stem `dichotom` occurs **0** times in the VP ≠ VNP paper
(TeX and rendered PDF) and **0** times in the Euclidean tensor-spectrum paper (TeX and
rendered PDF), and the phrase has **0** hits in the three other available Nov-24 family-379
LaTeX builds. In the Euclidean paper "flat" means only a **spectral flat** — a Euclidean
space carrying compatible spectral prices (`intro.tex:170–172`) — and "contracting" occurs
only as ordinary tensor contraction (3 occurrences in the TeX, all listed in
`TRANSFER_ANALYSIS.md` §1.2). The only occurrence of the claimed phrase in the repository is
`COMMON_BRIEF.md:81`, the tournament brief that asks for this audit. **Rumor / unverifiable
as stated; no theorem number or page can be quoted because no such theorem exists.**

**No transfer to Vrana's Δ(G,≤) is supplied by either paper.** Neither constructs a
⊠-submultiplicative, ⊔-additive, cohomomorphism-monotone graph functional, neither has any
`strong product` / `homomorphism` / `Shannon` / `C_7` / `C7` / `odd cycle` occurrence, and
neither evaluates anything on C₇ or C̄₇. The W32.3 window remains open:
`φ(C̄₇) ∈ (2.109916264174742, √5]` for a G1-tight point with `φ(C₇) < ϑ(C₇)`.

## What is verified primary text (bundled verbatim in `evidence/`)

All 107 evidence files are SHA-256-checked by `script.py` against
`evidence/MANIFEST.sha256` (`manifest_ok: true`). Originals read from wick at
`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`. 30 exact passages are
located and verified (`all_passages_verified: true`, `passages_missing: []`).

### "VP and VNP are different" (OpenAI, November 23, 2026) — `evidence/primary/VP_build/Paper.tex`

- **Theorem 1.1 (separation), p. 2, `\label{thm:separation}`**: over every field, border
  circuits for `f_n` require `exp(Ω((log n)^{5/4}))` gates, even measuring approximation in
  degree `n` only. (VP ≠ VNP over every field.)
- **Corollary 1.2, p. 2, `\label{thm:projections}`**: directed Hamiltonian cycle polynomial
  and (outside characteristic 2) the permanent; also determinantal complexity.
- **Theorem 3.1 (stretch), p. 6**; Lemma 3.2 (replay, p. 6); Lemma 3.3 (boundary
  evaluation, p. 7); Lemma 4.1 (p. 8); Proposition 4.2 (p. 8); Lemma 5.1 (Residue pins,
  p. 11); Lemma 5.2 (p. 12); Lemma 7.1 (epoch, p. 18). These are arithmetic-complexity
  results; the proof uses Euclidean tensor prices as a technology.
- Counts in `Paper.tex`: `spectral point` 0, `spectral flat` 0, `flat` 0, `dichotom` 0,
  `asymptotic spectrum` 0, `Shannon` 0, `strong product` 0, `homomorphism` 0,
  `independence number` 0, `C_7`/`C_{7}`/`C7` 0, `odd cycle` 0. `graph tensor` 1 (line 261:
  "Place the graph tensor as $C_{D,m}$, one diameter per edge", an individual tensor in the
  price argument); `disjoint union` 1 (line 794, about memory buckets); `contracting` 1
  (ordinary tensor contraction).

### "Euclidean geometry in the asymptotic spectrum of tensors" (OpenAI, November 24, 2026) — `evidence/primary/Euclid_build/*.tex`

- **Definition, tensor spectral point** (`prices.tex:23–29`): a nonnegative number on each
  tensor on a fixed finite set of parties, `F(0)=0`, `F(1)=1`, monotone under restriction
  (local linear maps), `F(X⊗Y)=F(X)F(Y)`, `F(X⊕Y)=F(X)+F(Y)`. A Strassen **tensor**
  spectral point, not a function on graphs.
- **Definition, spectral flat** (`intro.tex:170–172`): "a copy of `R^d` with compatible
  spectral prices whose binary wires cost their Euclidean lengths."
- **Theorem 1.1 (Euclidean prices), p. 2, `\label{thm:main}`**: for every field `k` and
  real Hilbert space `K`, a compatible `H(T;x)` for every tensor and placement `x` of its
  indices, with wire cost `‖u−v‖`, `H(Δ_S(q))=W(S) log₂ q`, and for each finite `S` a
  tensor spectral point `F_S` with `H(T;x)=W(S) log₂ F_S(T)`.
- **Theorem 1.2 (Existence of spectral flats), p. 3, `\label{thm:flats}`**: over every
  field there is a spectral flat of every positive finite dimension. Proof by contradiction
  assuming a largest flat dimension `k` (`ports.tex:4–7`), via field transfer, cube
  exclusion, port graphs, routing, compression/descent/diagonal. **This is an existence
  theorem, not a flat-vs-contracting dichotomy.**
- Also: Lemma 5.1 (Homogeneous flat prices, p. 23, `lem:homogenization`); Proposition 5.2
  (Copying a common label, p. 23, `lem:submod`); **Theorem 5.3 (Mean width of a shared
  label, p. 25, `thm:flatlaw`)**; Theorem 6.1 (Isometry-invariant spectral prices, p. 27);
  Theorem 4.1 (Shifted crossing, p. 16); Theorem 4.3 (Curvature / CAT(0), p. 21).
- Counts (24 `.tex` files, 301,093 bytes): `flat` 82, `spectral flat` 14, `spectral point`
  41, `contracting` 3, `dichotom` 0, `dichotomy` 0, `asymptotic spectrum` 4,
  `asymptotic spectrum of graphs` 0, `Shannon` 0, `zero-error` 0, `strong product` 0,
  `independence number` 0, `homomorphism` 0, `cohomomorphism` 0, `disjoint union` 0,
  `Lovasz/Lovász` 0, `clique` 0, `graph tensor` 2, `Vrana` 1 (only as co-author),
  `C_7`/`C_{7}`/`C7` 0, `odd cycle` 0.

### Vrana's Δ(G,≤) — `evidence/refs/vrana_1903.01857.txt` (arXiv:1903.01857v1, 2019; secondary primary text)

- Δ(G) = functions `f` on finite graphs with **(S1)** `f(G⊔H)=f(G)+f(H)`, **(S2)**
  `f(G⊠H)=f(G)f(H)`, **(S3)** homomorphism `H→G` between complements ⇒ `f(H)≤f(G)`,
  **(S4)** `f(K_1)=1`; duality `Θ(G)=min_{f∈Δ(G)} f(G)` (eq. (2), p. 1).
- **Theorem 1.2, p. 2**: bijection between Δ(G) and maps `F` on probabilistic graphs
  satisfying (P1)–(P4). **Theorem 5.10, p. 23**: equivalent convex-corner characterization
  (C1)–(C4), the form used in the map §5.
- Attribution note: the map §4 cites "Vrana (2019, Theorem 1.2)" for the affine-cone
  signature; in the actual paper Theorem 1.2 is the converse probabilistic
  characterization. The signature/window follows elementarily from (S1)–(S4) + known point
  values + cohomomorphism inequalities; it is re-derived in `script.py`.

## Absence evidence (search counts)

All patterns zero in **VP TeX, Euclid TeX, the three companion TeX builds, VP PDF, Euclid
PDF**: `flat-vs-contracting (any spacing/hyphen)`, `flat-vs-contracting literal`,
`contracting spectral`, `spectral[- ]point dichotomy`, `dichotom (stem)`,
`flat…contract` within 30 chars, `contract…flat` within 30 chars. Companion corpus = 69
`.tex` files, 784,956 bytes (matrix-multiplication, sunflowers, circuit-lower-bounds Nov-24
builds). The one companion `Shannon` hit is "Shannon entropy in bits" (`entropy.tex:199`),
not Shannon capacity. See `output.json → claimed_dichotomy` and
`corpora.*.claimed_phrase_patterns` for exact per-corpus counts.

Local repo grep (excluding `runs/`):
`grep -rliE --exclude-dir=runs 'flat[- ]vs[- ]contract|flat.{0,5}contracting|contracting spectral|spectral.point dichotomy' research/`
→ exactly one file, `COMMON_BRIEF.md:81` (the tournament brief itself). The wick-side
`archive_search.py` prior-art search found only Vrana/Δ(G) background, no such dichotomy.

## What is repo commentary vs primary text vs rumor

- **Primary text (verified here):** the two TeX/PDF snapshots and the Vrana 2019 text above.
- **Repo commentary (NOT primary text, not re-proved here):** OAI-379 card
  (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md`
  lines 82–131); gen1 Theorem 6/8/9 and Escape A/B/C
  (`research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md`);
  Stage 41 CS41-All-s-PR / CS41-Cross-All-s
  (`research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md`).
  These repo audits already record that Family 379 gives no point of Δ(G,≤), no reduction
  from `α(C₇^{⊠n})` to a tensor price, and that every tensor/pullback route is sealed at
  `≥ H_f(C₇)=7/2=3.5 > ϑ(C₇)`. They leave intrinsic points of Δ(G,≤) open (Escape C).
- **Rumor / unverifiable:** the asserted "flat-vs-contracting spectral-point dichotomy"
  itself. It appears only in the tournament brief; it is absent from the primary record.
  We record ABSENCE, not fabrication of theorem content.

## Transfer audit (details in `TRANSFER_ANALYSIS.md`)

Obligations O1–O7 for a graph spectral point from tensor prices — a single tensor spectral
point on all graph-derived tensors; a graph-tensor functor `G↦T_G` with
`T_{G⊔H}=T_G⊕T_H` (S1) and `T_{G⊠H}=T_G⊗T_H` (S2); cohomomorphism-to-restriction
monotonicity (S3); `T_{K_1}=1`/clique calibration (S4); a graph-only value independent of
placement `x`/site set `S`; and explicit C₇ vs C̄₇ values — are **all unsupplied**. Key
gaps: object mismatch (price on `(tensor, placement)` vs scalar on graphs), operation
mismatch (tensor ⊗/⊕ vs graph ⊠/⊔), order mismatch (local linear maps vs homomorphisms
between complements), scaling `F_S=2^{H/W(S)}` depending on `S`/`W(S)` (Thm 5.3), and
`C₇^{⊠n}`'s `7^n` vertices versus `F_S` on a fixed finite party set. No `dichotomy`
transfers because **there is no object in Δ(G,≤) constructed to transfer it to**.

## What is proved / written vs numerical vs killed

- **Source audit (deterministic, hash-verified):** all counts, 30 exact passages, the PDF
  page table (VP: Thm 1.1 p. 2, Cor 1.2 p. 2, Thm 3.1 p. 6, …; Euclid: Thm 1.1 p. 2,
  Thm 1.2 p. 3, Thm 4.1 p. 16, Thm 4.3 p. 21, Lemma 5.1 p. 23, Prop 5.2 p. 23, Thm 5.3
  p. 25, Thm 6.1 p. 27, …), the absence of the claimed phrase.
- **Written logical analysis:** `TRANSFER_ANALYSIS.md` §2–§3 (no transfer to Δ(G,≤)).
- **Numerical (elementary double precision, checked):** `ϑ(C₇)=3.3176672073940958`,
  `ϑ(C̄₇)=7/ϑ(C₇)=1+sec(π/7)=2.1099162641747422`, `√5=2.2360679774997898`, window
  `(2.1099162641747422, 2.2360679774997898]`, `3.5 > ϑ(C₇)`; see `output.json →
  numeric_window.checks` (all true).
- **Killed:** (1) the claimed flat-vs-contracting dichotomy as a claim about these primary
  texts; (2) any claim that either paper constructs an element of Δ(G,≤) or evaluates on
  C₇/C̄₇; (3) the naive tensor-spectral-point = graph-spectral-point identification.
- **Not killed:** the W32.3 window; intrinsic Δ(G,≤) points outside tensor pullbacks
  (Escape C); the tensor-price machinery as an arithmetic-complexity tool.

## Candidate / gate

**No quantitative functional is proposed.** This is a negative primary-source audit, so
there is no `candidate/` directory, no `manifest.json`/`evaluate.py`, and
`checks/verify_candidate.py` was **not** run (`gate.applicable=false`). No closed bucket is
re-proposed; the only transfer route considered is the tensor-spectral-point pullback
(closest to Bucket 5 / OAI-379 tensor prices), which the primary texts do not construct and
which repo seals place at `≥ 3.5 > ϑ(C₇)`.

## Reproduction

```bash
cd <this directory>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
# writes output.json; deterministic stdout is saved in run_stdout.txt
```

Expected head of stdout: `manifest_ok: True files_checked: 107`; `all passages verified:
True missing: 0`; all `claimed phrase hits (all corpora): True`; `pdf page table all_found:
True`; checks all `True`.

## Falsifier

`script.py` reports a nonzero `claimed_phrase_patterns` occurrence, a missing passage, or a
failed manifest hash; or any primary text passage/ theorem constructing a graph-tensor
functor O1–O7 with distinct certified values on C₇ and C̄₇. Also:
`grep -rniE "dichotom|flat[- ]vs[- ]contract|contracting spectral" evidence/primary/VP_build evidence/primary/Euclid_build evidence/family379_other | wc -l` → expected 0.
