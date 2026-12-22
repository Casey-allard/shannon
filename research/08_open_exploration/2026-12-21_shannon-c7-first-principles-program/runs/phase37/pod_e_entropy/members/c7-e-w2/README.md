# c7-e-w2 — Phase 37: convex mixtures of distinct n9 crystals — exact pair scans; no improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-179`) |
| Target | assemble diverse n9 crystals (M≥5–10), verify hitting/values, optimize weights for R2/Rphi on simplex; seek below n9 `.006290758767` / `.429682791149` or ≤0 |
| Status | **no improvement** — 12 distinct n9 crystals assembled/verified; exact 2-crystal mixtures scanned: `n9best–n9Rphimin` (97 cosets) and `n9best–n9scan_greedy_1` (685 cosets); `any_pair_R2_le_0=false`, `any_pair_Rphi_le_0=false`; minima at endpoints (R2 `+.006290758767` at t=0 n9best; Rphi `+.429682791149` at t=1 n9Rphimin); no below-baseline point |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_mix_search.py`, `outputs/01_mix_search.json` |

---

## 0. Crystal set (12 distinct verified n9 RREF planes)

Assembled from Phase28 random/greedy scan and Phase35 local-search outputs,
plus two baselines; every crystal rank3, hitting342 checked, D-trie baseline
computed (D sizes 39–43):

| crystal | D | R2 | R_phi |
| :--- | ---: | ---: | ---: |
| n9best | 39 | **.006290758767** | .516431574789 |
| n9Rphimin | 41 | .261451487651 | **.429682791149** |
| n9scan_greedy_1 | 43 | .424640250600 | .680414989889 |
| n9scan_greedy_2 | 43 | .432646037844 | .691458137301 |
| n9scan_greedy_10 | 43 | .440533463885 | .672182151877 |
| n9scan_greedy_100 | 43 | .426575681191 | .689070562292 |
| n9scan_greedy_101 | 41 | .409107778586 | .700580448580 |
| n9scan_greedy_500 | 43 | .435550870148 | .738314097567 |
| p35 hillclimb n9best Rphi | 39 | .122738312575 | .480238685920 |
| p35 hillclimb n9Rphimin R2 | 39 | .016867747180 | .519132699345 |
| p35 SA n9best Rphi | 39 | .261294197358 | .464045191372 |
| p35 SA n9Rphimin R2 | 41 | .127334260915 | .474772086493 |

Full rows and per-crystal EC/R_J/R_full are in `outputs/01_mix_search.json`
(`crystals`). All baselines match prior phases.

## 1. Exact pair-mixture evaluator

For pair `(K_a,K_b)`, common subgroup `H_common=H_a∩H_b`;
cosets of `H_common` in `H_a∪H_b` are indexed by syndrome pairs
`(K_a x,K_b x)`; row at coset has weights over `d∈D9`:
`λ_a W_d 1_{K_a d=−y_a} + λ_b W_d 1_{K_b d=−y_b}` normalized; each coset
weight `=|H_common|/N (λ_a 1_{y_a=0}+λ_b 1_{y_b=0})`. Exact sequential
trie per coset. Endpoints reproduce vertex values to float32 precision.
Dense t grid `0,.1,…,.9,1.0` (11 points) per pair; cost ~1s for 97-coset
pair, ~9.6s for 685-coset pair.

Scanned exact pairs:
- **n9best–n9Rphimin** (97 cosets, cweight1/49):
  min R2 at `t=0` `.006290758767104`; min Rphi at `t=1` `.429682791149133`;
  no interior point lower than either endpoint.
- **n9best–n9scan_greedy_1** (685 cosets, cweight1/343):
  min R2 at `t=0` `.006290758767118`; min Rphi at `t=0` `.516431574789021`
  (other crystal Rphi .6804); no interior lower.

`any_pair_R2_le_0=false`, `any_pair_Rphi_le_0=false`,
`any_below_n9_R2=false`, `any_below_n9_Rphi=false`.
`min_pair_R2=+.006290758767` at n9best; `min_pair_Rphi=+.429682791149` at
n9Rphimin.

## 2. Coverage limits — important

- Exact evaluations here cover **only two 2-crystal pairs** plus the 12
  vertex baselines. Multi-weight simplex grid / Dirichlet / SLSQP /
  projected optimization over M=12 was **not completed**: exact mixture
  enumeration for generic pairs/M≥3 grows to ~M·117k x-cosets × offsets,
  beyond this phase's completed exact run. No approximate/MC result is
  used for claimed minima or non-improvement.
- Earlier Phase31 found all 342 pairwise coset mixtures within one crystal
  family minimized at vertices; Phase37 exact pair scans extend this to two
  distinct-crystal pairs, but full cross-crystal simplex remains open.
- No exact algebraic certificate; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_mix_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_mix_search.py` → `outputs/01_mix_search.json` | 12 crystal assembly/verification; exact 2-crystal mixture evaluator; two pair t-grid scans; minima/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- 12 distinct n9 crystals verified; baselines unchanged.
- Exact two-pair scans (97/685 cosets) show no improvement: pair minima at
  vertices; no R2/Rphi≤0; no below `.006290758767`/`.429682791149`.
- Multiweight simplex optimization not completed; coverage strictly limited
  to 12 vertex points + 2 exact pair grids; no approximate claims; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
