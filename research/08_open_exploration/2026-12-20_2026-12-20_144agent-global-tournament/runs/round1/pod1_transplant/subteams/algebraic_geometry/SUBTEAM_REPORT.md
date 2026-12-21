# Pod 1b `algebraic_geometry` — SUBTEAM REPORT

- **Subteam:** `algebraic_geometry` (Pod 1b, `pod1_transplant`)
- **Lead:** `pod1-alggeom` · **Parent:** `lead`
- **Timeline:** tree `c5f2cc0dd3e255de`; tasks `pod1-alggeom`, `pod1-transplant`; shared task `task-8`
- **Headcount:** **4** (lead + exactly 3 workers: `p1b-w1`, `p1b-w2`, `p1b-w3`; workers spawned no further agents)
- **Root:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/algebraic_geometry/`
- **Survivors:** none (no valid gate-passing candidate; Θ(C7) corridor unchanged)

## Members and statuses

| Member | Assigned task | Status | Candidate | Gate v6 | Directory |
|---|---|---|---|---|---|
| `pod1-alggeom` | lead: exact Q(ρ) curvature/squeeze verification, known-point hull, primary-source ledger, graph-side transfer verdict | computer-assisted (exact arithmetic) + source audit | no | — | [`agents/pod1-alggeom/`](agents/pod1-alggeom/) |
| `p1b-w1` | primary-source audit of the claimed Nov 2026 VP≠VNP "flat-vs-contracting spectral-point dichotomy" | killed (claim refuted as stated; audit-only) | no | — | [`agents/p1b-w1/`](agents/p1b-w1/) |
| `p1b-w2` | Vrana Δ(G,≤) feasibility polytope and flat-vs-contracting analogue on C7 vs C̄7; deformation family | computer-assisted (exact arithmetic); deformation killed | killed candidate retained | FAIL (P6, Pet) | [`agents/p1b-w2/`](agents/p1b-w2/) |
| `p1b-w3` | algebraic geometry / auxiliary-polynomial global-in-d operations; exact multidegree downset / Hilbert-function test | exact theorem proved (written) + computer-assisted d=1,2,3; bound killed (5 > ϑ) | no | — | [`agents/p1b-w3/`](agents/p1b-w3/) |

Each agent directory contains `submission.json`, a runnable `script.py`, captured `output.json`, and `README.md`; `p1b-w1` also carries `sources_snapshot.json` + `evidence/`, `p1b-w2` carries `candidate_chif_mix_t001/`, `p1b-w3` carries `proof_operations.md` + `prior_art.md`.

## Priority target: was the claimed VP≠VNP proof verifiable?

**No — not as stated.** The literal or named "flat-vs-contracting spectral-point dichotomy" is **not** in the available primary texts:

- Audited (read-only via `ssh wick`, `refs/openai-math`, git HEAD `3344da59991ed94f9ba711217b29c1d760badfa6`): 5 Nov-23/24-2026 family-379 preprints, 112 files, 98 `.tex`, 167,971 words.
- Counts across all `.tex`: `flat-vs-contracting` **0**, `flat vs contracting` **0**, `flat vs. contracting` **0**, `dichotom` stem **0**; `contracting` 10 occurrences on 10 lines, **all** ordinary tensor-index/wire contraction; `hinge` 3 occurrences on 2 lines, only in `VP-and-VNP-.../build/Paper.tex:188,195`; `spectral point` 62 (0 in VP/VNP Nov 23); `flat` 121 (0 in VP/VNP Nov 23).
- **Verified primary content instead:**
  1. **VP/VNP actual hinge is strict-shortening:** `Paper.tex` §"The hinge" (:195), "if geometry fails to prove hardness directly, its failure powers a hierarchy theorem" (:186–188); Definition `thm:shortening` (:203–211); §"If wire cannot be saved" (:231, expander + hub displacement); Theorem `thm:stretch` (:282–288): if a strict shortening exists then the border cost exceeds `2^{n^σ}`. Two branches: no strict shortening ⇒ direct lower bound; strict shortening exists ⇒ stretch/replay/Cartier. It is a computation/contraction hinge, not a dichotomy between spectral points.
  2. **Euclidean geometry preprint:** definition of *spectral flat*; Theorem `thm:flats` ("Over every field there is a spectral flat of every positive finite dimension"); Theorem `thm:flatlaw` (*Mean width of a shared label*): price of the binary diagonal on `V ⊂ R^D` is `W(V)`, common q-label costs `(log q)W(V)`; Theorem `thm:geometry` (complete geodesic spectral spaces are CAT(0)); proof by contradiction (cube exclusion → port graphs → compress exact networks with tagged permutations → approximate tagged gates → simulate → diagonal contradiction).
  3. **Matrix-multiplication (9/4) preprint:** "Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach 9/4." (`intro.tex:154–155`); unit-arm tripod has tip distances 2 and shared-label rate `8/3`, ratio `6/(8/3)=9/4`.
  4. **Circuit preprint:** ports/expansion case split: either outcome gives a circuit lower bound (`intro.tex:131–140`).
- **Repo paraphrase:** `research/01_spectral_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md` §1 "Asymptotic-Spectrum Hinge Dichotomy" is interpretive synthesis (supported: Euclidean flats/mean width, MMM quote, tripod 8/3→9/4, ports case split, VP has a hinge; not primary: unified "Hinge Dichotomy" label, "Non-Euclidean / No-Ports" vs "Ports / Flat Rigidity ⇒ Compression-to-Contradiction" as a single theorem, the Lovász-ϑ analogy).
- **Absences:** `Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026` absent from the wick preprints working tree (tracked in git HEAD, 16 files; 0 contracting/dichotom/compression, 9 flat; not proof-audited). `lean/` not checked out on disk; `ClassSeparation.lean` exists only as git blob `513ce5b4…`, 697 B, 29 lines, sha256 `00840d6c…`; not compiled/axiom-audited.

## Vrana Δ(G,≤) on C7 vs C̄7: what the analogue test found

- **No analogue of a flat-vs-contracting spectral-point dichotomy is established.**
- **Flat/Hilbert branch is pinned at θ(C7):** the graph "flat" (Euclidean/Hilbert/PSD/orthogonal-representation) class is closed at `ϑ(C7)` (Bucket 3; also Buckets 10/13/15/16). Vrana log-convexity (Thm 34-T2.1) + vertex-transitive collapse (Prop B23.2b) make the known-point hull the segment `θ → (3.5, 7/3)` in log-space with C7-coordinate `exp((1−t)lnθ + t ln 3.5) ≥ θ`; it never enters the strict window (verified in exact arithmetic, t = 0..1).
- **Non-flat branch is the open Target (b):** a genuinely new monotone, multiplicative, additive spectral point (e.g. non-Hilbert convex corner). The tensor-side tripod/CAT(0)/wire-shortening machinery prices tensors at sites of a spectral space; it has no graph-poset counterpart, no "ports", no compression identity. The five Vrana axioms give only the tautological convex duality (either a point lies in `W_strict`, or `x = ln θ(C7)` supports the log-image).
- **Order/product/α axioms alone do not forbid φ(C7) < θ:** 48 exact rational inequalities are satisfied by the strict-interior point `(C5,C7,C̄7,C7×C̄7,C5²,C7²,C9,Pet) = (9/4, 329/100, 11/5, 36/5, 101/20, 107/10, 22/5, 43/10)`: φ(C7)=3.29<θ=3.317667, φ(C̄7)=2.2>θ̄=2.109916, φ(C5)=9/4>√5, product 7.238>7; C7 can even be raised to 3.31 along a feasible vertical slice `[163/50, 331/100]`. An equality-multiplicative rational feasible point also exists. So any proof of φ(C7)≥θ must use new non-order structure.
- **Exact exp90 curvature asymmetry verified** (both in lead Q(ρ) arithmetic and w2 double precision): θ jumps +0.1452067 bits (C7) and +0.0771857 bits (C̄7), sum `log2(7/6)=0.2223924`; at φ(C7)=3.25884 the C7 jump is 0.119396 bits and the C̄7 jump ≥0.102996 bits (≤0.160964 if φ(C5)=√5). Complement squeeze reproduced: at 3.25884, φ(C̄7) ≥ 2.148003584097 > θ̄ by 0.0380873.
- **The one gate-passing deformation is spurious and killed** (candidate `P1B-W2-CHIF-MIX-001`; `φ_t = θ^{1−t} χ_f^t`, t=1/100): it passed the **stale v1 nine-key gate**, but under final gate **v6** it **fails** `gate0.known_lower_bound.P6` (2.9878606738 < 3; χ_f(P6)=2 for bipartite P6) and `gate0.known_lower_bound.Pet` (3.9812439664 < 4). It is also not a Vrana spectral point: strong-product multiplicativity defects on C5²/C7²/C7×C̄7 at t=1/100 (+0.01117, +0.01151, +0.01080); co-homomorphism monotonicity C̄7 ≤ C5 fails for t > 0.1471847298; φ_t(Pet)<α(Pet), φ_t(P6)<α(P6). Retained as a **failed/killed candidate record**, not promoted.

## Candidate gate verdicts (all rerun under current gate v6 before this report)

| Candidate | Manifest | Gate version | Passed | Exit | Failed checks |
|---|---|---|---|---|---|
| `P1B-W2-CHIF-MIX-001` (killed spurious deformation) | [`agents/p1b-w2/candidate_chif_mix_t001/manifest.json`](agents/p1b-w2/candidate_chif_mix_t001/manifest.json) | `2026-12-20-v6` | **false** | 2 | `gate0.known_lower_bound.P6`, `gate0.known_lower_bound.Pet` |

Full gate result: [`agents/p1b-w2/candidate_chif_mix_t001/gate_result.json`](agents/p1b-w2/candidate_chif_mix_t001/gate_result.json). Lead re-ran the shared verifier (`checks/verify_candidate.py`) under v6; `gate_result.json` was overwritten with the v6 result (v6 adds C̄7≤C5≤C7 monotonicity and relative Gate-3 margins; the candidate passes those, still fails P6/Pet). No other candidate directories exist in this subteam.

## Killed ideas (complete ledger)

1. **Literal "Nov 2026 VP≠VNP flat-vs-contracting spectral-point dichotomy"** — killed as unverifiable rumor/paraphrase; 0 literal/word-stem occurrences in 98 `.tex`; actual primary content is the strict-shortening hinge + Euclidean-flat/mean-width/tripod theory (`p1b-w1`).
2. **Graph-side flat-vs-contracting spectral-point analogue for Vrana Δ(G,≤) on C7 vs C̄7** — not established; flat/Hilbert branch closed at θ(C7); no graph ports/CAT(0)/compression counterpart; order/product/α wedge non-empty (`p1b-w2`, lead).
3. **φ_t = θ^{1−t} χ_f^t deformation at t=1/100 (candidate `P1B-W2-CHIF-MIX-001`)** — killed: fails final gate v6 on P6 and Pet; non-multiplicative; monotonicity fails for t>0.1471847; violates α(Pet), α(P6) (`p1b-w2`).
4. **Auxiliary-polynomial global-in-d operations (10 catalogued):** CLP/Tao slice rank, partition rank, Alon–Füredi/Combinatorial Nullstellensatz grid, Chevalley–Warning/Ax–Katz/Olson, Stepanov–Bombieri, Reed–Muller total degree, cube-difference product certificates, polynomial partitioning, Alon–Tarsi, Delsarte polynomial — all killed quantitatively at ≥3.659^d (CW 7^{2/3}) or ≥4.8006^d (Alon–Füredi+slice) or 7^d (total-degree/CN) or =ϑ (Delsarte), or coincide with closed Buckets 2/6/11/16 (`p1b-w3`; details [`agents/p1b-w3/proof_operations.md`](agents/p1b-w3/proof_operations.md)).
5. **Multidegree downset / translate-space Hilbert-function bound** — original exact test breaking Bucket 11's total-degree assumption: proved `T_d = B_d = 5^d` for all d≥1 (attained by `∏_j q(x_j)`, `q(t)=t⁴+t²+1 mod 7`; hence `|I|≤5^d`, `Θ(C7)≤5`). Improves the total-degree/Alon–Füredi rate 7→5 but **killed**: 5 > ϑ(C7)=3.317667; dual to the known d-dimensional circulant minrank floor ≥5^d (Bucket 2/16 lane). Exact d=1: q values [1,3,0,0,0,0,3], translate rank 5; d=2: min downset 25, unique minimizer box {0..4}², translate-space min rank 25, total degree D≤7 infeasible, first feasible D=8; d=3 leading-form min rank 125; C5 calibration d=2 min downset 9 (box {0..2}²), rate 3>√5, not killed (`p1b-w3`).
6. **Prior probe degree-7 nullspace claim at d=2** (`SLICE_RANK_PROBE_2026-12-17.md`) — **refuted** by exact F_7 rank 34/34 at D=7; first feasible D=8 (`p1b-w3`).
7. **Lead's own graph-side transfer** — no new spectral point; exact Q(ρ) values/identities and non-entry of known-point hull verified only; no candidate proposed.

## Exact paths

- Subteam root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/algebraic_geometry/`
- Lead: [`agents/pod1-alggeom/submission.json`](agents/pod1-alggeom/submission.json), [`script.py`](agents/pod1-alggeom/script.py), [`output.json`](agents/pod1-alggeom/output.json), [`README.md`](agents/pod1-alggeom/README.md)
- w1: [`agents/p1b-w1/submission.json`](agents/p1b-w1/submission.json), [`script.py`](agents/p1b-w1/script.py), [`output.json`](agents/p1b-w1/output.json), [`README.md`](agents/p1b-w1/README.md), [`sources_snapshot.json`](agents/p1b-w1/sources_snapshot.json), [`evidence/primary_excerpts.md`](agents/p1b-w1/evidence/primary_excerpts.md)
- w2: [`agents/p1b-w2/submission.json`](agents/p1b-w2/submission.json), [`script.py`](agents/p1b-w2/script.py), [`output.json`](agents/p1b-w2/output.json), [`README.md`](agents/p1b-w2/README.md), candidate [`candidate_chif_mix_t001/`](agents/p1b-w2/candidate_chif_mix_t001/)
- w3: [`agents/p1b-w3/submission.json`](agents/p1b-w3/submission.json), [`script.py`](agents/p1b-w3/script.py), [`output.json`](agents/p1b-w3/output.json), [`README.md`](agents/p1b-w3/README.md), [`proof_operations.md`](agents/p1b-w3/proof_operations.md), [`prior_art.md`](agents/p1b-w3/prior_art.md)
- Machine-readable aggregate: [`SUBTEAM_REPORT.json`](SUBTEAM_REPORT.json)

**Note on foreign directories:** [`p1_ag_lead/`](p1_ag_lead/), [`p1_ag_w1/`](p1_ag_w1/), [`p1_ag_w2/`](p1_ag_w2/), [`p1_ag_w3/`](p1_ag_w3/) also exist at this subteam root (timestamps 17:53–18:16). They were created by a separate/parallel audit team, not by this 4-agent subteam; we left them untouched and they are not counted in our headcount. They independently report zero surviving candidates and additionally audit our `agents/pod1-alggeom`; two minor discrepancies they note (tighter unconditional C̄7 jump cap via φ(C̄7)≤χ̄_f(C̄7)=7/3, and Paths-trees-and-grids being tracked in git HEAD but absent from the working tree) have been corrected in our lead README/script.

## Reproducibility

All four `script.py` files were rerun by the lead and their captured `output.json` files matched byte-for-byte: `pod1-alggeom` (<1 s), `p1b-w1` (0.13 s, offline from snapshot), `p1b-w2` (<1 s), `p1b-w3` (17.4 s, exact F_7/F_5 arithmetic). Candidate `evaluate.py` reran identically and the shared verifier v6 reran to `gate_result.json`. No `__pycache__` or `.pyc` remains in the subteam directory; `scratch/` untouched; no commits made.
