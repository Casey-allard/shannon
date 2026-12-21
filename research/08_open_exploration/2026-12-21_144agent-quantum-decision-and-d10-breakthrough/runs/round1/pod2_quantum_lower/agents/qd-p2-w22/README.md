# qd-p2-w22 — Prior-art and knowledge synthesis for the quantum lower bound on α*(C7⊠²)

- **Agent:** `qd-p2-w22` (direct worker, Pod 2 `pod2_quantum_lower`)
- **Assignment:** read-only prior-art and knowledge synthesis for the quantum lower bound `α*(C7⊠²)=11`; map what was tried, exact residuals, closed mechanisms, genuinely fresh directions, theoretical constraints, and concrete next steps.
- **Status:** synthesis complete. **No new m=11 witness, no new m=11 exclusion, no change to `10 ≤ α*(C7⊠²) ≤ 11`.** I did not read any other new pod's Round-1 outputs. All writes are inside this agent directory.
- **Machine-readable companion:** [`notes_prior_art.json`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/notes_prior_art.json>) (chronology, mechanisms, constraints, citation ledger, residual ledger).
- **Own verification artifacts:** [`scripts/verify_constraints.py`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/scripts/verify_constraints.py>), [`outputs/constraints_verification.json`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/outputs/constraints_verification.json>), [`outputs/verify_constraints.log`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/outputs/verify_constraints.log>).
- **Submission:** [`submission.json`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/submission.json>).

Path prefixes used below (all quoted):

```
ROOT=/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon
CAMP=$ROOT/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
PRIOR=$ROOT/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
```

---

## 0. Bottom line (also in `notes_prior_art.json → bottom_line`)

1. **Bracket unchanged:** `10 ≤ α*(C7⊠²) ≤ 11`. Also `α*(C7)=3`. `θ(C7)=7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954`, `θ(C7)² = 11.006915699018139`, floor `11`. `α(C7⊠²)=10` (Hales), `α_q(C7⊠²)=10` (projective/maximally entangled only).
2. **Prior campaign exhausted 24 quantum seats per round** (12 upper + 12 lower, two rounds) and produced **no m=11 `povm_code` manifest, no accepted `npa_degree4` certificate, no exact algebraic lift**. Best numerical zero-product residual was **2.5093447466420672e-06** at r=36 (Round-2 W06 polish of the site-invariant `Gu` GNS artifact; "d=6" in the brief). Best non-artifact general-PSD improvement was **1.0597e-05** at r=12 (Round-2 W08 polish of W07 factor-rank s=2). All are 6–7 orders of magnitude above the `1e-12` witness threshold.
3. **Naive Z7²/Weyl–Heisenberg covariance is already closed.** L2 (common unitary orbit of seeds) gives `m ≤ r ≤ 10`; full vertex-transitive covariance gives `d ≥ m = 11` regardless of rank or projective phases. Thus a `Z7²`- or `Aut(C7²)`-covariant POVM at d=7,8,9,10 is impossible. "Non-commuting projective" by itself does not evade this; **per-message representations/gauges or symmetry breaking** are required.
4. **`α_q(C7⊠²)=10` barrier:** a projective, maximally-mixed ansatz (`H=I/d`, projectors) cannot produce m=11. Any m=11 witness must be non-projective or have non-uniform `H`.
5. **Genuinely fresh space for Pod 2:**
   - full **general-PSD block-frame `K=r`** at **r=9,10,11** (complete parametrisation; prior K=r only ran to r=8; r=9..12 had only K=1 or factor-rank s=2);
   - **correct-GNS `Gc`** polish at r=16 (raw 3.26358e-5, never polished) and Gc extraction extended to original **d=7..11 ⇒ r=49,64,81,100,121** (prior GNS stopped at d=6, r=36);
   - **symmetry-broken / message-dependent** Weyl–Heisenberg or projective representations with non-projective effects (K>1);
   - **structure-first exact Q(ζ7) constructions** (prior exact toolkit was only applied post hoc to hopeless float near-candidates).
6. **HS-Gram first-order relaxation:** m=9,10,11 feasible, m=12 infeasible (independently reproduced here with CLARABEL). Its threshold equals `floor(θ²)=11`, so it cannot exclude m=11. `m≥12` is already excluded globally by Beigi's `α* ≤ θ`.
7. **`θ′ = θ = 11.006915699…`** on C7⊠²; no spectral / commuting / rank relaxation below 11 survives. Excluding m=11 is exactly excluding the clique defect `D=49−4m=5` (the open Gap Lemma / strip inequality `S_a≥1`).

---

## 1. Scope, isolation, and method

Read-only sources covered:

- Campaign docs: [`COMMON_BRIEF.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/COMMON_BRIEF.md#L94-L101>), [`TARGETS.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/TARGETS.md#L35-L52>), [`PRIOR_STATE.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/PRIOR_STATE.md#L22-L54>), [`CERTIFICATE_FORMAT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/CERTIFICATE_FORMAT.md#L41-L48>), [`checks/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/checks/README.md#L5-L18>). Verifier `--schema` (v1.1.0, sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`) read for the `povm_code` field/tolerance contract.
- [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md#L56-L75>) (Buckets 1–37; quantum records at §3 lines 56–75, open benchmark line 118).
- Whole prior campaign `PRIOR`: `SYNC_01.md`, `SYNC_02.md`, `runs/round1` and `runs/round2` quantum reports, agent READMEs/submissions. (Read-only.)
- Older read-only campaigns: `2026-12-20_alpha-star-c7-sq`, `2026-12-20_alpha-star-c7-sq-close`, `2026-12-20_classical-spectral-point-vs-entanglement`, and the `t2_quantum` round-2 workstream of `2026-12-20_2026-12-20_144agent-global-tournament` (upper-bound side only).
- **Not read:** any `runs/round1/pod1`, `pod3`, `pod4`, `pod5`, `pod6` output of the current campaign, nor other pod2 agents' outputs.

Computations: one lightweight CPU-only script `scripts/verify_constraints.py` (CLARABEL only, no SCS) run with

```bash
cd "$CAMP/runs/round1/pod2_quantum_lower/agents/qd-p2-w22"
CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_constraints.py
```

It writes only `outputs/constraints_verification.json` and the captured log. It re-implements the graph facts, Hales strip arithmetic, the 20-variable HS-Gram SDP and θ(G[U]) independently (imports no prior script).

---

## 2. Terminology warning: two different `d`/`r` conventions in prior quantum work

| Context | Meaning of `d` / `r` | Numbers in prior work |
|---|---|---|
| Rank-one frame `W_i∈C^{49×r}`, `W_i=Q_i diag(λ)` | `r = rank(ρ)` = effective local Hilbert dimension on `supp(ρ)`; `K=1` means one rank-one effect per site | K=1 searched r=3..16; `K=r` is complete general PSD at rank r |
| General block frame `W_i∈C^{49K×r}` | same r; `K` = rows per site = rank bound for each `β_i^u`; `K=r` complete | K=r run only r=3..8 (+ lead r=3..5) |
| GNS multiplication-operator extraction (upper W08; R2 W06/W07) | `d` = original local Hilbert dimension entering `L²(M_d)` of dimension d²; truncated operator space has **r=d²** | d=4,5,6 ⇒ r=16,25,36; "d=7..11" would mean r=49,64,81,100,121 |

**Consequence:** "expand local Hilbert dimension to d=7..11" is **already partly done** in the rank-one frame ansatz (r=7..16 were swept). The genuinely untouched pieces are (a) complete general-PSD `K=r` at r=9,10,11 and (b) GNS extraction at original d=7..11 (r=49..121).

---

## 3. Chronological map of the m=11 quantum lower-bound attempts (with exact residuals)

All residuals below are numerical zero-product Frobenius maxima over the 441 ordered confusable pairs after trace normalization (`common.verify_ensemble.residual_metric`), unless marked `Fo` (the frame/block objective, `Fo=0 ⇔ feasible in that ansatz`). None is `<1e-12`. No `m=11 povm_code` manifest was ever prepared.

### 3.1 2026-12-20 — first alpha* audits

- **`2026-12-20_classical-spectral-point-vs-entanglement`** — `α*(C7)≤floor(θ)=3`, `α*(C7⊠²)≤floor(θ²)=11`; no dimension≤4 m=11 POVM found; m=11 left open. [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_classical-spectral-point-vs-entanglement/README.md#L8-L19>).
- **`2026-12-20_alpha-star-c7-sq`** — independent audit of the Mergen preprint (4-of-25-page preview only; claimed proof not verifiable, not refuted). Exact Gap-Lemma reformulation `D:=Σ_Q d(Q)=n²−4m`, target `D≥9`. Degree-2 tracial NPA = θ² (540×540 feasible at m=11). **Earliest m=11 POVM search, local d=3..6:** best `Fo=0.3125920609135062` at r=4; by r=3..6: `0.4448303639, 0.3125920609, 0.4833794084, 0.3957993944`. [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq/README.md#L18-L29>), [`results/povm_search.json`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq/results/povm_search.json>) (`m11_search[]`, `summary`).
- **`2026-12-20_alpha-star-c7-sq-close`** — degree-3 NPA-2 exact SDP: 392 slots (389 free), ten localizing blocks `[21,10,6,3,12,6,12,6,24,12]` (sum 112) + two degree-2 blocks `(50,49)`. m=10 feasible `p≈1/49`; m=11 **not** excluded: CLARABEL `NumericalError`; SCS at fixed `p=0.0005` gives a pseudo-moment with `min eig = −1.9203529896e−9`, equality residual `3.82e−13`, full M2 min eig `−1.66e−12`. Clique localizers are structurally redundant at degree 3. Gap Lemma local lemma `ψ(Q)=‖H^{1/2}−V_Q^{1/2}‖₂²≤d(Q)`; `‖R_Q‖₁≤2d(Q)` refuted (ratio ≈16.97); scalar relaxation admits m=12, D=1. [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/README.md#L14-L19>), [§2 lines 36–43](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/README.md#L36-L43>), [§4 lines 56–65](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/README.md#L56-L65>).
- **Global tournament T-2 quantum (adjacent, upper-bound side):** quantum/non-signaling *global functionals* for Θ(C7); all four routes collapsed or were killed. Not an α*(C7⊠²) lower-bound search. [`ROUND2_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum/ROUND2_REPORT.md#L9-L18>), [§4](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum/ROUND2_REPORT.md#L46-L83>).

### 3.2 2026-12-21 prior campaign `PRIOR`, Round 1 (Pod 4: 12 upper + 12 lower)

**Upper half** — no certificate: degree-4 reduction counts (31,809 free params; M4 20 blocks max 1592; full M2 80 blocks max 148); 4,957-variable 2×2-clique-localizer K-lift built but not solved; CLARABEL full-K failure; degree-3 m=11 SCS pseudo-moment re-audited; Gap strip reduction and local lemmas; GNS `Gu` extraction: raw pair residual `4.895e−6` at r=16 → normalized **2.290778307956164e−5** (r=25 `1.6732e−5`, r=36 `8.6044e−6`); d=4 r=16 min eig `G_a = +1.632e−6`, all message sums equal `H0` to 8.7e−17. Covariant no-go `d≥11`. [`ROUPER_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md#L16-L24>) ([new results 28–49](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md#L28-L49>), [falsifier/GNS 205–218](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md#L205-L218>)), [`lq-p4u-w08/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/README.md#L31-L94>).

**Lower half** — rows of the residual ledger:

| rank / method | best value | what / file |
|---|---:|---|
| general POVM, r=2..5 (exact-sum L-BFGS-B) | **4.86169659627599e−5** (r=5 complex) | W05 `povm_5_cplx_best`; r=5 real 5.11757e−5, r=4 real 6.45212e−5, r=3 complex 9.61860e−5, r=2 complex 1.47253e−4 |
| K=1 frame, lead sweep r=3..16 | best Fo r7 0.163663, r8 0.1407, r9 0.126291, r10 0.114141, r11 0.196121, r12 0.208184 | `Fo` units; [`LOWER_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/LOWER_REPORT.md#L3-L47>) |
| K=1 frame r=9..16 (W07) | best Fo **0.0840782636** at r=15; r=9..16 `0.123771, 0.110262, 0.106244, 0.101645, 0.097952, 0.092801, 0.084078, 0.085573` | 64 runs [`lq-p4l-w07/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w07/README.md#L23-L59>) |
| K=r general PSD block frame r=3..8 (W11, 66 runs) | r=8 K=4 best Fo 0.1413515; r=3..8 K=1 best `0.44445, 0.31253, 0.24013, 0.19503, 0.16371, 0.14135` | [`lq-p4l-w11/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w11/README.md#L6-L15>), [table 97–104](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w11/README.md#L97-L104>) |
| factor-rank s=2, general PSD, r=9..12 (W07) | residual `4.9484e−4, 3.4924e−4, 4.0510e−4, 2.8616e−4` | later polished by W08 R2 |
| GNS `Gu` (upper formula) r=16,25,36 | `2.29078e−5, 1.6732e−5, 8.6044e−6` | site-independent artifact (`Gu` is a scaled localizing operator repeated at every site) |

Lead audit: 241 `.npz` scanned; 135 `rho`+`beta` candidates checked; **0 feasible at 1e-12**; best 4.86169659627599e−5. [`lq-pod4-lower/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-pod4-lower/README.md#L5-L13>), [75–87](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-pod4-lower/README.md#L75-L87>). SYNC_01: quantum unchanged; 0 m=11 manifests; 5 m=10 controls; best ~4.86e−5. [`SYNC_01.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/SYNC_01.md#L40-L43>).

### 3.3 2026-12-21 prior campaign Round 2 (R2-6 lower; R2-5 upper)

**Correct GNS extraction audit (important):**

- `Gu = diag(1/√λ) E[newidx]^T (L0 E)[newidx] diag(1/√λ)` applies the same permutation to both factors ⇒ `E^T L0 E`, **site/message-independent** (variation 1.84e−18 at r=16); normalized residual `2.290778307956164e−5`. It is a valid PSD near-ensemble, not the GNS tuple.
- Correct conjugated `Gc = invsqrt(λ) E[newidx]^T L0 E[newidx] invsqrt(λ)` at r=16: normalized cross residual **3.263580081073688e−05**, min eig beta `2.580855819235434e−6`, min eig rho `0.0188078046`, min eig `G_a` +1.1868885e−6, min eig `H0` +8.649366e−3, sum residual 2.3245e−16, site variation genuine. **Gc was never polished**; W09 found it nonstationary (projected-gradient ratio 0.69) while Gu is stationary (ratio 5.6e−16). [`lq-p4l-w07/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w07/README.md#L20-L55>), [`lq-pod4-lower/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-pod4-lower/README.md#L11-L35>).

**Polished near-candidates (best → all far above 1e-12):**

| candidate | before | after | min eig β | file |
|---|---:|---:|---:|---|
| W06 rho-free PGD of `Gu` d=6/r=36 | 8.6044e−6 | **2.5093447466420672e−6** | −8.19e−19 | `agents/lq-p4l-w06/outputs/arrays/polished_d6.npz` |
| W06 d=5/r=25 | 1.6732e−5 | 4.0337e−6 | +3.16e−19 | `.../polished_d5.npz` |
| W06 d=4/r=16 | 2.2908e−5 | 7.1692e−6 | +2.45e−15 | `.../polished_d4.npz` |
| W08 GNS r=16 (`Gu`) | 2.29078e−5 | 9.75506e−6 | +9.70e−6 | `agents/lq-p4l-w08/outputs/improved/gns_r16.npz` |
| W08 W07 s=2 r=9..12 | 3.70e−4, 3.64e−4, 3.33e−4, 2.35e−4 | 1.58128e−5, 1.49031e−5, 1.19314e−5, 1.05970e−5 | +1.58e−3..+2.17e−3 | `.../w07_r{9..12}_s2.npz` |
| W08 W05 r=5 cplx | 4.8617e−5 | 3.72578e−5 | +4.08e−3 | `.../w05_r5_cplx.npz` |
| W08 W02 r=3 uniform | 7.13995e−4 | 8.05551e−5 | +6.77e−3 | `.../w02_r3_uniform.npz` |

W05 L-BFGS-B: r=5 cplx `4.7421e−5` (observed `4.7060e−5`), r=5 real `4.7430e−5`, r=4 `6.30e−5`, r=3 `8.0154e−5`, r=7 `8.0154e−5`, r=8 `1.47e−4`. W02 PGD: r=5 `4.5023e−5`, r=3 uniform `1.95445e−4`. R2 W05 extended exact-sum general POVM to r=6..8: residuals `9.0e−5, 8.0e−5, 1.47e−4` (iteration limits). Lead audit of 103 `.npz` / 73 ensembles: 0 feasible at 1e-12; 67 PSD within 1e-9. [`ROUND2_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/ROUND2_REPORT.md#L3-L32>), [`lq-p4l-w06/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w06/README.md#L10-L41>), [`lq-p4l-w08/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w08/README.md#L8-L24>), [`lq-pod4-lower/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-pod4-lower/README.md#L44-L62>).

**Exact lift audit (R2 W04):** 38 unique arrays, 26 usable PSD ensembles, 0 ready, 0 strict `<1e-12`. Gaussian-rational lift at D=12/60 gives entry errors `0.04/0.008` vs uniqueness thresholds `3.47e−3/1.39e−4`; exact screen fails at `trace_rho_equals_one`; LLL field detection rejects non-negligible entries in Q, Q(i), Q(√2), Q(ρ); Q(ζ7) flags are spurious dense approximations with large coefficient heights (Q-dim 6). [`lq-p4l-w04/README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w04/README.md#L8-L89>).

**Upper R2:** clean 4,957-var K-lift export (22 realified blocks; A `19593×4957`; 53 eq rows rank 27, nullspace 4930; 44 ineq rank 21; stored nnz 749,500 vs 269,877 true; 552 missing zero rows, 23 redundant ineq). Full-K CLARABEL `MaxTime` after 1 iteration (~577/589 s) with non-PSD points; mode X/E `NumericalError`; no certificate; one test manifest rejected by shared verifier. Strip inequality open; commuting/diagonal and uniform-H reductions proved; projection `Σrank≤3d` proved only d≤3. [`ROUPER_REPORT_R2.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md#L14-L46>) ([diagnostics 47–75](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md#L47-L75>), [strip 137–159](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md#L137-L159>)).

**SYNC_02:** corridor unchanged; quantum `{10,11}` open; 0 accepted m=11 codes/manifests; only one m=10 control manifest; best polished d6 residual 2.50934474664e−6; corrected GNS Gc 3.26358e−5 is a PSD near-ensemble not a code; no exact algebraic lift. [`SYNC_02.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/SYNC_02.md#L7-L14>) ([30–39](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/SYNC_02.md#L30-L39>), [51–58](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/SYNC_02.md#L51-L58>)).

### 3.4 Current campaign (Round 1)

Pod 2 is asked to: polish corrected Gc (3.2636e−5) and d=6 (2.5093e−6) arrays; expand local Hilbert d=7..11, especially d=7 Weyl–Heisenberg/Z7²-covariant; non-commuting projective reps; any `<1e-12` survivor must be lifted to exact Q(ζ7). [`COMMON_BRIEF.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/COMMON_BRIEF.md#L94-L101>), [`TARGETS.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/TARGETS.md#L35-L52>). This seat read none of the other pods' Round-1 outputs.

---

## 4. Key prior no-gos and theoretical constraints (do not repeat these dead ends)

| # | Constraint | Exact content / value | Status / source |
|---:|---|---|---|
| 1 | **Beigi θ bound** | `α*(G) ≤ θ(G)`; `θ(C7)=3.3176672073940954`, `θ(C7)²=11.006915699018139`; `α*(C7)≤3`, `α*(C7⊠²)≤11`; **m≥12 infeasible globally** | Published (Beigi arXiv:1002.2488v2); repo [prior_art.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w09/prior_art.md#L9-L18>) lines 9–18, 60–67; recomputed here |
| 2 | **θ′ = θ** | Schrijver `θ′=11.006915701298640` (CLARABEL), reduced LP `11.006915699018123`; optimal θ primal is entrywise nonnegative; Delsarte LP same | Prior R1 lower W10 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w10/README.md#L79-L91>) lines 79–91 |
| 3 | **α_q(C7⊠²)=10** | projective `H=I/d` (maximally entangled) codes cannot reach m=11; `α_q ≤ α*`; classical `α(C7⊠²)=10` (Hales), `α(C7⊠³)=33` | Published (Mančinska–Roberson arXiv:1212.1724v2; Hales 1973); [prior_art.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w09/prior_art.md#L19-L26>) lines 19–26 |
| 4 | **HS-Gram relaxation** | 20 vars (P,Q over 10 D4-orbits), two 49×49 PSD blocks; m=9,10,11 feasible, **m=12 infeasible**; m=11 boundary `min eig P+(m−1)Q ≈ 2–4e−6`; threshold = `floor(θ²)=11`; cannot exclude m=11 | Prior R1 W03 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w03/README.md#L137-L172>) lines 137–172; **independently reproduced here (CLARABEL)** |
| 5 | **Degree-2 / degree-3 NPA** | degree 2 = θ² = 11.006915699 (feasible m=11); degree 3: 392 slots/389 free, blocks `[21,10,6,3,12,6,12,6,24,12]` + `(50,49)`; m=10 feasible `p≈1/49`; m=11 only SCS p=0.0005 pseudo-moment `−1.92e−9`; clique localizers redundant at degree 3 | Prior 2026-12-20 campaigns; [`alpha-star-c7-sq-close README`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/README.md#L14-L19>) lines 14–19, 36–43 |
| 6 | **Rank-tight vertex theorem** | general PSD β, arbitrary r: if `Σ_i rank β_i^u = r` at every vertex, then `m=1`; hence every m≥2 ensemble has a **slack vertex** `Σ_i rank β_i^u ≤ r−1`. Corollaries: R2 (r=m=11, K=1, full support impossible), R3 (r=10, exactly one missing message per vertex impossible) | Proved prior R1 lower W09 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w09/README.md#L9-L38>) lines 9–38, 54–75 |
| 7 | **Full-rank-effect no-go** | if some `β_i^u` has rank r, all other messages live on `U=V\N[u]` (40 vertices, 144 edges) and `m−1 ≤ floor(θ(G[U])) ≤ floor(39/4)=9`, so `m≤10`; exact rational PSD dual `y=39/4`; `θ(G[U])=9.7476824644…` | Prior R1 lower W09 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w09/README.md#L77-L87>) lines 77–87; **reproduced here** |
| 8 | **Commuting / classical-support / rigidity** | commuting or diagonal protocols: `m≤α(C7⊠²)=10` any rank; any classical-support 10-frame on one of the **980 MIS** (3 Aut-orbits 392,392,196; all dominate all 49 vertices) is operator-saturated — no 11th PSD message of any rank; **leakage**: in any m=11 ensemble at least `Tr ρ` (≥1/11 of total trace) lies outside every MIS; all-sites-active rank-one `m=r` forces rank(ρ)=1 | Proved prior R1 lower W08 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w08/README.md#L9-L18>) lines 9–18, 47–90, 121–140 |
| 9 | **L2 common-covariance / Weyl–Heisenberg–Gabor cap** | if `w_i^u = U_u g_i` with the **same** unitary representation of the translation group (`U_u` any rep, in particular common WH/Gabor), the diagonal condition at a fixed vertex forces `{g_i}` pairwise orthogonal ⇒ `m ≤ r`. Hence **no m=11 in this family for r≤10**; full translation-covariant common-character family is a special case | Proved prior R1 lower W06 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w06/README.md#L22-L28>) lines 22–28, 64–114 |
| 10 | **Vertex-transitive covariance needs d≥11** | `P_i^{g u0}=U_g P_i^{u0} U_g†` (any unitary/projective action of a transitive site group, e.g. Z7² translations or Aut(C7²)): at u0 the m effects are nonzero (trace 1/49 in A-form) and pairwise orthogonal ⇒ `m ≤ d`. Thus **translation-covariant Weyl POVMs on C^7 are impossible**, and d=7,8,9,10 fully covariant is impossible. `Aut(C7²)` irreps have dims `{1,2,4,8}` ⇒ no irreducible Aut-covariant solution d=11..16 (reducible not exhaustively searched) | Proved prior R1 upper W08 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/README.md#L152-L159>) lines 152–159; also [`ROUPER_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md#L214-L217>) lines 214–217 |
| 11 | **MUB / Fourier obstruction** | 7 WH MUBs of C^7 have all cross-basis overlaps `1/√7 ≠ 0`; a rank-one r=7 dictionary from these bases cannot mix bases across confusable active sites ⇒ commuting ⇒ m≤10. Single Hadamard/Fourier basis commuting ⇒ m≤10; explicit MUB-row / Fourier designs Fo=2.822/2.980 | Prior R1 lower W08 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w08/README.md#L18>) line 18, 84–92 |
| 12 | **Defect / Gap / strip** | `R_Q=ρ−Σ_iΣ_{u∈Q}β_i^u ⪰ 0`, `d(Q)=Tr R_Q`, `D=Σ_Q d(Q)=49−4m ≡ 1 (mod 4)`. m=10→9, **m=11→5**, m=12→1 (m=12 globally infeasible). θ gives only `D≥5`, so excluding m=11 is exactly excluding `D=5`. Strip `P_a` rows `{a,a+1}`: `S_a=Σ_b d(Q_{a,b})=7−2Tr V_{P_a}`, `D=Σ_a S_a`; `S_a≥1 ∀a ⇔ Tr V_{P_a}≤3` ⇒ `D≥9` ⇒ `m≤10`. **Open**. Hales n=7 strip masses `[3,3,3,3,3,2,3]`, `S_a=[1,1,1,1,1,3,1]`, `D=9`; local attainment `Tr V_P=3` in d=3; `θ(strip)=3.317667>3`, pairwise-trace LP 3.5, scalar clique LP allows m=12; `Σrank≤3d` proved d≤3 only | Prior R1 upper [`ROUPER_REPORT.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md#L69-L79>) lines 69–79, 224–271; [`ROUPER_REPORT_R2.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md#L137-L159>) lines 137–159; **Hales strip and D arithmetic verified here** |
| 13 | **Degree-4 K-lift status (Pod 1)** | 4,957 vars, 22 blocks, 53 eq rows rank 27 (nullspace 4930), 44 ineq rank 21; explicit zeros 749,500 stored vs 269,877 true; 552 missing zero rows; 23 redundant ineq; CLARABEL full-K `MaxTime` 1 iter (~577/589 s) non-PSD; modes X/E `NumericalError`; no `npa_degree4` manifest. Objective `max p` is not α*: need infeasibility/Farkas or `D≤0` mapping | Prior R1/R2 upper [`ROUPER_REPORT_R2.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md#L14-L46>) lines 14–46, 94–136 |
| 14 | **Exact lift** | W04 standalone exact verifier supports Q, Q(i), Q(√2), Q(ρ=2cos(π/7)), Q(ζ7) with exact LDL^T PSD certificates, exact Hermiticity/trace/completeness/zero products; rational uniqueness threshold `|x−p/q|<1/(2D²)` (D=24→8.7e−4, 120→3.5e−5, 2000→1.25e−7, 10⁴→5e−9, 10⁶→5e−13). Prior near-candidates cannot be lifted (entry errors ~1e−2 at D=12/60 vs thresholds); Q(ζ7) is dense over Q so float LLL fits are heuristic | Prior R1 W04 [`README.md`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w04/README.md#L8-L78>) lines 8–78, 137–200; R2 W04 [lines 8–89](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents/lq-p4l-w04/README.md#L8-L89>) |

Shared verifier contract (`povm_code`): `effects` is the β ensemble summing to `rho`; `claim_type="povm_m11_code"` only accepted for m=11 on C7⊠²; tolerances hermitian/PSD `1e-9`, completeness `1e-9`, Gram `1e-12`, orthogonality Frobenius `1e-12`, trace `1e-9`; `sites` all 49 vertices in effect-axis order; `rank` = dim(rho) = numeric rank. [`--schema` output; `checks/verify_lower_and_quantum.py`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/checks/verify_lower_and_quantum.py>).

---

## 5. What is genuinely fresh for Pod 2 (mechanism-by-mechanism)

### M1 — Higher local Hilbert dimension d=7..11 / general PSD K=r
- **Prior:** K=1 rank-one frames r=3..16 (lead r=3..16; W01 r=3..12; W07 r=9..16); general-PSD K=r only r=3..8 (lead r=3..5; W11 r=3..8 K=1..r; W05 block pilot r=2..5; R2 W05 general POVM r=6..8); factor-rank s=2 at r=9..12 (W07, later W08-polished to 1.06e−5..1.58e−5); GNS r=16,25,36 only (d=4,5,6).
- **Closed:** nothing for generic d=7..11; common-covariant/vertex-covariant versions at d≤10 are excluded (see M2).
- **Genuinely fresh:** (i) **complete K=r at r=9,10,11** (never run; only K=1 or s=2 existed); (ii) **GNS Gc extraction at original d=7..11 ⇒ r=49,64,81,100,121** (prior GNS stopped at d=6/r=36); (iii) polish unpolished **Gc r=16**; (iv) K=r at r=7,8 with modern rho-free PGD/L-BFGS and good seeds (only shallow Adam pilots so far).
- **Recommendation:** extend the correct conjugated GNS extraction; polish with the W06 round-2 rho-free PGD (alternating PSD + equal-sum projections, line search) and L-BFGS-B; then warm-start full K=r at r=9..11. Report both Fo and authoritative `common.verify_ensemble` residual; run to stationarity (prior candidates nonstationary).

### M2 — Z7² / Weyl–Heisenberg covariance
- **Prior:** L2 common-covariance cap `m≤r` (r≤10); full vertex-transitive covariance `d≥m=11`; `Aut(C7²)` irreps `{1,2,4,8}`; translation-covariant Weyl POVM on C^7 impossible; cyclic Z7-covariant K=1 frames r=6..10 best Fo 936.87, 596.49, 1639.81, 2353.79, 3143.15 in their unnormalized conventions; constant Fo gaps; MUB obstruction.
- **Closed:** common-U_u seed construction at r≤10; full Z7²/translation covariance at d=7..10 (any rank, projective phases cancel).
- **Genuinely fresh:** **message-dependent representations/gauges** `w_i^u = U^{(i)}_u g_i` or `D_i U_u g_i` (breaks common-U), **covariance under a proper subgroup** only with defects/broken symmetry, **reducible full site-covariant constructions at d=11..16** (prior only excluded irreps). General-PSD K=r version of cyclic covariance was not searched (W06 Family B was K=1 rank-one only).
- **Recommendation:** do not spend budget on common WH/Z7²-covariant d≤10; if using WH structure, break covariance explicitly (per-message gauge/cocycle or fundamental-domain defect) and use K>1 effects.

### M3 — Non-commuting projective representations
- **Prior:** `α_q(C7⊠²)=10` (projective maximally entangled); MUB/WH-MUB and single-basis rank-one dictionaries collapse to commuting m≤10; explicit MUB/Fourier designs Fo 2.822/2.980; direct uniform-H d=2..4 short gradient searches only diagnostic; single-POVM state-weighted packing trivially feasible at m=11 (not α*).
- **Closed:** projective `H=I/d` m≤10; commuting any-rank m≤10; MUB/single-basis rank-one dictionaries; common-covariant reps.
- **Genuinely fresh:** non-projective/non-uniform protocols built from non-commuting projective reps, e.g. per-message WH displacements with different gauges, or POVM elements as sums of non-commuting rank-one projectors across inequivalent reps (K>1). Any projective `H=I/d` ansatz is dead; projectivity/maximal entanglement must be broken.
- **Recommendation:** state explicitly which of (i) non-uniform ρ, (ii) non-projective/higher-rank β, (iii) noncommuting POVMs is exercised; use exact-sum general-POVM parametrisation or K=r block frame, verify effects not simultaneously diagonalizable.

### M4 — General PSD block frames
- **Prior:** exact complete reformulation `W_i∈C^{49K×r}`, `W_i^*W_i=ρ`, `W_i=Q_i diag(λ)`, `Q_i^*Q_i=I_r`; `MK=M⊗1_{K×K}`; `MK∘(W_iW_j^*)=0`; `K=1` strict restriction (explicit P3 m=2 r=3 exact counterexample shows K=1 not WLOG); K=r complete. K>1 modestly improves Fo at small r in shallow Adam pilots; R2 W05 r=6..8 warm starts improved O but plateaued; R2 W03 factor-rank-s engine and W11 high-rank continuation not completed.
- **Genuinely fresh:** full K=r at r=9,10,11; factor-rank-s sweeps s=3..r at r=9..12 (R2 plans never run); better optimizers and stationarity/curvature diagnostics; warm starts from W07 s=2 polished arrays, GNS truncations, Gc.
- **Recommendation:** use validated block-frame engine; monitor projected gradient; report both Fo and `cross_product_fro_max`; do not treat K=1 negatives as general-PSD evidence.

### M5 — Exact Q(ζ7) lift
- **Prior:** standalone exact verifier + lift toolkit (Q, Q(i), Q(√2), Q(ρ), Q(ζ7); exact LDL^T PSD; rational reconstruction; LLL detection; value clustering; symmetry averaging); m=10 controls pass exactly; Q(√2) lift of an m=10 frame works; fake m=11 rejected; exactness thresholds as above; R2 W04 lift probe fails at entry errors 0.04/0.008.
- **Closed:** float rounding of ~1e−6..1e−5 candidates; Q(ζ7) float membership is heuristic/dense.
- **Genuinely fresh:** **structure-first exact constructions** in Q(ζ7) or real subfield Q(ρ) (low-height cyclotomic integer coefficients; e.g. WH matrix units ω^k), so Hermiticity/completeness/zero products hold exactly; exact PSD by LDL^T; exact certificate format coordinated with Pod 6. Only attempt lift after a <1e−12 survivor; never round above threshold.

---

## 6. Independent constraint verification done in this seat (`scripts/verify_constraints.py`)

Run: CLARABEL only, no SCS, CPU only; output [`outputs/constraints_verification.json`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/outputs/constraints_verification.json>), log [`outputs/verify_constraints.log`](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod2_quantum_lower/agents/qd-p2-w22/outputs/verify_constraints.log>).

| Check | Result |
|---|---|
| Closed form | `θ(C7)=3.317667207394096` (float64; canonical 3.3176672073940954); `θ(C7)²=11.006915699018139`; floors 3 and 11; `α(C7)=3`, `α(C7⊠²)=10` |
| Graph facts | 49 vertices, 196 edges, degree 8, closed neighborhood 9, 441 ordered confusable pairs; 49 cyclic maximal 2×2 cliques, each vertex in 4; D4 orbit sizes `[49,196,196,196,196,392,392,196,392,196]`; confusable orbits `(0,0),(0,1),(1,1)` |
| Hales 10-code | independent set (0 conflicts); strip masses `Tr V_{P_a}=[3,3,3,3,3,2,3]`; `S_a=[1,1,1,1,1,3,1]`; `D=ΣS=9=49−4·10` — matches prior reported values |
| Defect arithmetic | `D=49−4m`: m=9→13, m=10→9, **m=11→5**, m=12→1 (m=13→−3); `D≡1 mod 4`; θ gap for m=11 `+0.006915699018` |
| HS-Gram SDP m=10 | CLARABEL `optimal`, 12.28 s; trace(P)=1.0; `min eig(P−Q)=−1.35e−16`, `min eig(P+9Q)=5.157e−4` |
| HS-Gram SDP m=11 | CLARABEL `optimal`, 17.15 s; trace(P)=1.0; `min eig(P−Q)=−3.69e−15`, `min eig(P+(m−1)Q)=2.055e−6` |
| HS-Gram SDP m=12 | CLARABEL `infeasible`, 21.46 s |
| θ(G[U]) | CLARABEL `optimal`, 3.77 s; `|U|=40`, 144 induced edges; `θ=9.747682464431984 < 10` (prior exact rational dual `y=39/4`) |

**Reproducibility note:** the prior `probe_hsgram_norm.py` variable named `trP` actually summed all 49×49 entries of P (total entry sum = 1), not the trace. The relaxation cone is homogeneous, so normalizing by total entry sum or by the true trace is equivalent for feasibility. This script uses true trace `=49·P_(0,0)=1`; feasibility/infeasibility statuses match the prior run (m=10,11 optimal; m=12 infeasible). The value of the boundary minimum eigenvalue at m=11 is solution-dependent for a feasibility SDP (prior sum-normalized 4.259e−6; here trace-normalized 2.055e−6), so only statuses are comparable.

---

## 7. Recommended concrete next steps (ranked)

1. **Correct GNS Gc polish + extension to original d=7..11.** Polish `Gc` at r=16 first (raw 3.26358e−5, nonstationary; Gc is the true site-dependent conjugation, whereas `Gu` was a constant-block artifact). Then reconstruct `Gc` at r=49,64,81,100,121 via top-r PSD truncation of `M2` from the old `p=0.0005` SCS pseudo-moment, record min eig of `G_a`, `H0`, site variation, sum residual and normalized cross residual, PSD-project negatives, and run rho-free PGD (W06 round-2 recipe) + L-BFGS-B. Fresh: prior GNS stopped at original d=6 (r=36); prior Gc never polished.
2. **Complete general-PSD block-frame `K=r` at r=9,10,11** (and r=7,8 with modern optimizers). Use `W_i∈C^{49K×r}`, `W_i=Q_i diag(λ)`, `MK=M⊗1_{K×K}`, `Fo=2Σ_{i<j}‖MK∘(W_iW_j^*)‖_F²`. Warm-start from W07 s=2 polished arrays (`1.06e−5..1.58e−5`), GNS truncations and Gc. Run to projected-gradient stationarity; record saddle curvature; report both Fo and authoritative `common.verify_ensemble` `cross_product_fro_max` over 441 ordered confusable pairs.
3. **Symmetry-broken / message-dependent Weyl–Heisenberg projective ansätze.** Parametrize `w_i^u = D_i U_u g_i` or `U^{(i)}_u g_i` with per-message gauges/cocycles, K>1 per site; verify effects are not simultaneously diagonalizable, ρ non-uniform / effects non-projective (to evade α_q=10). Avoid common-covariant `w_i^u=U_u g_i` at r≤10 (L2) and full site-covariant d≤10 (vertex-transitive no-go). Broken-covariance (proper subgroup/fundamental-domain defect) and reducible d=11..16 covariant constructions remain open.
4. **Structure-first exact Q(ζ7) constructions.** Only after a candidate beats 1e−12 (or directly as an algebraic ansatz): entries as low-height integer combinations of `1,ζ7,…,ζ7^5` (or real subfield Q(ρ) for real symmetric matrices); exact Hermiticity/trace/completeness/zero products; exact PSD via Hermitian LDL^T over the conjugation-fixed real subfield; also emit `.npz` + `povm_code` manifest for the shared verifier; coordinate with Pod 6 on the exact cyclotomic certificate schema. Prior W04 exact verifier/lift toolkit is the starting point; do not round residual >1e−12 candidates.
5. **Factor-rank-s sweeps s=3..r at r=9..12** (prior s=2 only; R2 W03 high1/high2/mid plans never executed) and homotopy/continuation from m=10 solutions. Lower priority than full K=r.
6. **Certification protocol if any candidate `<1e-12`:** run independent `common.verify_ensemble`; build `povm_code` manifest (`claim_type="povm_m11_code"`, graph `"C7 strong C7"`, 49 sites in effect-axis order, `arrays.npz` with `rho`/`effects`=β, `rank=dim rho=numeric rank`, `local_dimension≥rank`, SHA-256s); run shared `checks/verify_lower_and_quantum.py`; then exact lift via W04 `verify_povm_witness.py`/Q(ζ7) exact LDL^T; report to lead. Never claim α*=11 without exact certificate.

---

## 8. Risks and anti-patterns

- Do **not** claim "local d=7..11 is fresh" without distinguishing `r=rank(ρ)` (rank-one frames already searched r=7..16) from GNS original `d` (only d=4..6). Fresh parts: full K=r at r>8, GNS original d=7..11.
- Do **not** rerun the common-covariant WH/Z7² seed ansatz at d≤10 — analytically excluded (L2; vertex-transitive covariance). "Non-commuting" alone is insufficient if the same `U_u` is used for every message.
- Do **not** use a projective `H=I/d` ansatz for m=11 — `α_q(C7⊠²)=10`.
- Do **not** use SCS-only / solver `NumericalError` as a certificate; do not claim float `PASS_NUMERIC` as exact; exactness requires exact arithmetic (W04 verifier).
- Do **not** try rational/algebraic rounding on residuals ~1e−6..1e−5 (entry errors far exceed uniqueness thresholds; Q(ζ7) LLL fits spurious).
- Do **not** treat HS-Gram m=12 infeasibility as new — global `α*≤11` is already from θ; HS-Gram threshold equals `floor(θ²)=11`.
- Do **not** confuse single-index state-weighted orthogonal packing (trivially feasible at m=11) with the two-index α* ensemble.
- Do **not** compare Fo values across normalizations (W06 Family B `W_i^*W_i=7I_r`; W05 exact-sum O; block-frame Fo=2Σ‖MK∘W_iW_j*‖_F²; canonical residual `cross_product_fro_max`).

---

## 9. Quick citation index (exact paths + lines)

All paths are under the quoted `CAMP` / `PRIOR` / `ROOT` prefixes above. Main items:

- Campaign contract: `CAMP/COMMON_BRIEF.md:16-33,58-79,94-101`; `CAMP/TARGETS.md:35-52,59-65`; `CAMP/PRIOR_STATE.md:22-54`; `CAMP/CERTIFICATE_FORMAT.md:41-48`.
- Prior SYNCs: `PRIOR/SYNC_01.md:40-43,84-90`; `PRIOR/SYNC_02.md:7-14,30-39,51-58`.
- Prior R1 lower: `PRIOR/runs/round1/pod4_quantum_alpha/lower/LOWER_REPORT.md:3-47,49-96`; lead `.../agents/lq-pod4-lower/README.md:5-13,31-38,40-60,89-118`.
- Prior R1 upper: `PRIOR/runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md:16-24,28-49,54-79,152-168,170-218,224-271,293-309`; `.../agents/lq-p4u-w09/prior_art.md:9-26,60-73,120-193`; `.../agents/lq-p4u-w08/README.md:31-94,138-167`.
- Prior R2 lower: `PRIOR/runs/round2/pod4_lower_round2/ROUND2_REPORT.md:3-32,34-49,51-81`; lead `.../agents/lq-pod4-lower/README.md:11-35,44-62,65-93`; W06 `.../agents/lq-p4l-w06/README.md:10-41,43-60,62-86`; W07 `.../agents/lq-p4l-w07/README.md:20-55,57-76`; W08 `.../agents/lq-p4l-w08/README.md:8-24,59-64,85-95`; W04 `.../agents/lq-p4l-w04/README.md:8-89,91-168`.
- Prior R2 upper: `PRIOR/runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md:14-46,47-75,94-125,126-194`; `.../agents/lq-p4u-w09/prior_art_r2.md:3-40`.
- Mechanism no-gos: `PRIOR/.../lower/agents/lq-p4l-w06/README.md:22-28,64-114` (L2 cap, Families A/B); `.../lower/agents/lq-p4l-w08/README.md:7-18,84-92,121-140` (commuting/saturation/leakage/MUB/α_q); `.../lower/agents/lq-p4l-w09/README.md:9-38,54-109,128-137` (rank-tight/full-rank-effect/r=1/two-vector); `.../lower/agents/lq-p4l-w10/README.md:8-21,50-60,79-91,130-180` (θ,θ′,HS-Gram context,SWOP); `.../lower/agents/lq-p4l-w03/README.md:137-172` (HS-Gram); `.../lower/agents/lq-p4l-w04/README.md:8-78,137-200` (exact verifier/lift); `.../upper/agents/lq-p4u-w08/README.md:152-159` (covariant d≥11, irreps); `.../upper/agents/lq-p4u-w07/README.md` (Gap lemmas L3/L4 and strip; cited in ROUPER_REPORT.md:224-271); `.../lower/agents/lq-p4l-w05/README.md:8-35,111-140,142-233` (general POVM best 4.8617e−5; K=1 not WLOG); `.../lower/agents/lq-p4l-w07/README.md:23-59` (high-rank table); `.../lower/agents/lq-p4l-w11/README.md:6-15,37,64-76,97-123` (K=r block frame r=3..8).
- Older campaigns: `ROOT/research/08_open_exploration/2026-12-20_alpha-star-c7-sq/README.md:18-29,56,122-125`; `.../2026-12-20_alpha-star-c7-sq-close/README.md:14-19,36-43,56-65,76-79`; `.../2026-12-20_classical-spectral-point-vs-entanglement/README.md:8-19`; `.../2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum/ROUND2_REPORT.md:9-18,46-83`.
- Obstruction map: `ROOT/research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md:47,56-75,116-119`.
- Own: `notes_prior_art.json` (all structured entries); `scripts/verify_constraints.py`; `outputs/constraints_verification.json`; `outputs/verify_constraints.log`; `submission.json`.

---

## 10. Honest limitations

- This is a synthesis of prior numerical/partial results; the negative search statements are local/nonconvex evidence, not global optimality or impossibility proofs (unless listed as proved no-gos).
- I did not rerun the prior heavy searches or re-verify the large `.npz` candidate arrays; prior reports already include independent audits (SYNC_01/SYNC_02, W04 audits). My independent computations cover closed-form constants, graph/Hales/strip arithmetic, the 20-variable HS-Gram SDP and θ(G[U]) only.
- The prior campaign reports are the authoritative record; some agent README line numbers are from the read snapshots and may shift if files are edited in future campaigns (they are read-only).
