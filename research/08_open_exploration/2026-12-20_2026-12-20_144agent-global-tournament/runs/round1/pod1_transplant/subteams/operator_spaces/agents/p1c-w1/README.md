# p1c-w1 — Primary-source audit: the Nov-2026 flat-vs-contracting spectral-point dichotomy and its non-transplant to Vrana's spectrum on C7 vs Cbar7

**Agent:** `p1c-w1` · **Pod:** `pod1_transplant` · **Subteam:** `operator_spaces`
**Status:** `killed` (transplant killed; primary-source audit and numerical checks completed; no Species-2 candidate is proposed).
**Run:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (offline; exit 0; empty stderr; deterministic).

---

## 1. Crisp verdict

1. **The phrase "flat-vs-contracting spectral-point dichotomy" is a paraphrase, but its mathematical content is verbatim in the primary text** — not in OpenAI's *VP and VNP are different* (Nov 23), which has **0** occurrences of "flat", **0** of "dichotom*" and **0** of "contracting case/hypothesis" (its one word "contracting", line 867, is the ordinary verb "contracting the coefficients"), but in Anthropic's *VP ≠ VNP over every field* (`paper.pdf`, 70 pages, read via the locally extracted `sources/anthropic/paper.txt`):
   - **Definition 2.1 / Thm 2.2** (`paper.txt` lines 193–214, 258–283; PDF §2.1, pp. 4–6): two hypotheses on the field `k`, "the contracting case and the flat case"; **Theorem 2.2**: "Over every field k at least one of the two hypotheses of Definition 2.1 holds"; "We do not know which of the two hypotheses holds, even over R, nor do we show that the two are mutually exclusive."
   - **Definition D.1 / Thm D.2** (`paper.txt` lines 1633–1645; Appendix D, p. 30): the same two hypotheses and theorem in appendix form.
2. **OpenAI's Nov-24 Euclidean paper supplies the flat branch over every field.** `sources/euclid/build/intro.tex` lines 174–177: *"Theorem [Existence of spectral flats]. Over every field there is a spectral flat of every positive finite dimension."* A spectral flat is a Euclidean space equipped with compatible spectral prices whose binary wires cost Euclidean lengths (`ew.tex` lines 3–8; `intro.tex` lines 170–173). OpenAI's spectral points are Strassen spectral points, additive under direct sums (`prices.tex` lines 23–27), hence also Anthropic spectral points (cover-subadditive, Def. A.1, `paper.txt` 1023–1025). On a spectral flat the wire metric is Euclidean and `H(Δ_S(q)) = W(S) log_2 q` (Thm `thm:flatlaw`, `ew.tex` 161–164), so every finite Euclidean configuration occurs with `c = W(S)`, `ε = 0`. **Thus OpenAI's `thm:flats` implies Anthropic's flat hypothesis over every field.** (This observation is also stated in the public note by S. Szeider, DOI `10.5281/zenodo.24630109`, 2026-11-28; only its metadata/abstract were checked via the Zenodo API, not its PDF/Lean supplement.)
3. **The dichotomy is about tensor prices/spectral points on a fixed finite set of parties over a field `k`, not about graph spectral points.** It contains no graph, no strong product, no co-homomorphism, and no C7/Cbar7. OpenAI's theorem is field-side and holds for every field, so choosing a field cannot create a C7-vs-Cbar7 asymmetry.
4. **Consequence for Vrana's Δ(𝒢):** the Nov-23/24 mechanism **does not hand over** a multiplicative functional `φ` with `φ(C7) < ϑ(C7)`, `φ(Cbar7) > 1+sec(π/7)`, `φ(C5) ≥ √5`. This is killed as a transplant. The natural strong-product-compatible pullbacks (fitting/adjacency matrices) are in fact **provably floored above ϑ(C7)** for every field: we verify the fractional-Haemers LP lower bound `H_f^F(C7) ≥ 3.5 = 7/2 > ϑ(C7) = 3.3176672074`. The audit does **not** claim to close the separately open non-crossing-sum tensor-evaluation residue recorded in the repo (Stage 41 / evidence card OAI-379); it says this mechanism supplies no such tensor or graph functional.

---

## 2. Primary texts verified (not secondary rumor)

All sources were copied read-only from `ssh wick` and hashed; every one of the **78** primary files matches its remote `sha256sum` (`sources/PROVENANCE.json`, `sources/remote_sha256_check.txt`). Full 22-quote table with exact line spans, anchors and file sha256 is in `output.json` (`audit.quotes`).

| Source | Local copy | What it contains |
|---|---|---|
| Anthropic, *VP ≠ VNP over every field* (paper.pdf, 70 pp.; README: AI-written, no human checked) | `sources/anthropic/paper.pdf`, `paper.txt`, `README.md`, `Statement.lean`, `Paper.lean` | **flat/contracting two hypotheses + Thm 2.2/D.2**; flat-case proof (Lem. E.3/E.4, Prop. E.5, Thm. E.6, Prop. E.10); contracting-case diagonalization (not needed). |
| OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors* (Nov 24; build/*.tex, 26 files) | `sources/euclid/` | `thm:main` Euclidean prices (`intro.tex:39–58`); spectral flat definition (`intro.tex:170–173`, `ew.tex:3–8`); **`thm:flats` existence over every field** (`intro.tex:174–177`); mean-width law (`ew.tex:161–164`); proof by contradiction from a largest flat dimension (`intro.tex:204–314`). |
| OpenAI, *VP and VNP are different* (Nov 23; `Paper.tex`) | `sources/vpvnp/` | **No flat/contracting dichotomy**; its actual §2 "hinge": strict shortening (lines 203–212) vs no strict shortening; stretch theorem (282–285). |
| OpenAI, *Circuit lower bounds for Hamiltonian cycle and the permanent* (Nov 24) | `sources/circuit/` | Companion circuit/spectral application; no flat/contracting words in `intro.tex` (0/0/0). |
| OpenAI, *An exponential bound for sunflowers* (Nov 24) | `sources/sunflowers/` | Application of mean-width prices to sunflowers (not used for the kill). |

Secondary/corroborating (not used as proof): Szeider Zenodo note metadata (DOI above); prior repo audits `research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md`, `stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md`, `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md`, and Tomar, *Euclidean prices for tensors and graphs*, Hexagon `2612.00226` v5, as reviewed in `research/06_socratic_steps/socratic_step21_breakthrough/lit_scout/README.md` §1.3/§2.1 — a **graph-tensor** (tensor-spectrum) invariant, not Θ(C7) and not a Vrana point in the target window.

**Honest verification caveat.** We read the relevant theorem statements and proof text and independently checked the mathematical claims that admit finite numerical verification (§5). We did not re-prove the 70-page paper, did not rebuild any Lean development, and treat both preprints as AI-written research artifacts per their READMEs. The statements quoted above are verified primary text; the full theorems are not independently certified here beyond what §5 checks.

---

## 3. What "flat" and "contracting" mean; exact logical form

Let `k` be a field and `V` a finite party set. A `V`-tensor is `⊗_{v∈V} k^{n_v}`; product = tensor product party by party; restriction = local linear maps. An Anthropic **spectral point** is `φ: tensors → [0,∞)` with `φ(1)=1`, `φ(st)=φ(s)φ(t)`, and `φ(s) ≤ Σ_j φ(t_j)` whenever `s` is a sum of restrictions of `t_j` (Def. A.1, `paper.txt:1023–1025`). A **price** is a pointwise limit of `c·d_φ` (`c≥0`), where `φ(⟨q⟩_{uv}) = q^{d_φ(u,v)}` (wire exponent; Def. A.4, `paper.txt:1077–1080`). Note this class is *larger* than Strassen's (no direct-sum additivity required).

- **Flat hypothesis (Def. 2.1, `paper.txt:258–260`; Def. D.1, 1635):** for every finite subset `V` of a Euclidean space and every `ε>0` there are a spectral point `φ` on `V` and `c≥0` with `|c d_φ(u,v) − ‖u−v‖| ≤ ε` for all `u,v∈V`. Appendix D form: *All finite subsets of all Euclidean spaces, with their metrics, are prices.*
- **Contracting hypothesis (Def. 2.1, `paper.txt:208–214`; Def. D.1, 1636–1639):** there are an integer `μ≥2` and `s` with `1≤s`, `s²<μ` such that for `V = Mat_μ(F_2)` and for **every** spectral point `φ` on `V`,
  `E_{a,W: rk W=μ} d_φ(a,a+W)² ≤ s² E_{a,W: rk W=1} d_φ(a,a+W)²`.
  Every price on `Mat_μ(F_2)` satisfies `D(μ) ≤ √μ D(1)`; contracting says this Euclidean-rectangle bound improves by a constant factor for some `μ` (`paper.txt:270–279`, 1639–1641).
- **Theorem 2.2 = Theorem D.2:** over every field, **Flat ∨ Contracting**. The two are not known to be exclusive and the theorem is not effective (`paper.txt:282–283`, 1717–1720).
- **OpenAI `thm:flats` ⇒ Flat for every field.** Hence Contracting is not needed for VP≠VNP; the whole flat-case bound (Prop. E.5 / Thm. E.6 / Prop. E.10) applies unconditionally over every field. The OpenAI paper's own proof hinge is different: **existence of spectral flats of every dimension vs the port-graph/compression contradiction from a bounded largest flat dimension** (`intro.tex:174–177`, `204–314`); there is no "contracting" branch there and "dichotomy" appears 0 times in both OpenAI texts. (A separate OpenAI VP/VNP hinge is "strict shortening vs no strict shortening", `Paper.tex:195–212`, 233–285.)

---

## 4. Concrete global-in-d proof operations actually present in the texts

1. **Spectral flats in every finite dimension over every field** (OpenAI `thm:flats`, `intro.tex:174–177`). Proof by contradiction: if a finite field had largest flat dimension `k`, a configuration approaching a Euclidean `(k+1)`-cube could be filled in/rescaled/limited to give a larger flat, so the cube corners are uniformly excluded; port graphs, tagged exact network compression, approximate permutation gates with borrowed wires, descent and a diagonal contradiction then refute it (`intro.tex:204–314`; Parts II–III).
2. **Mean-width law on a flat** (`ew.tex:161–164`): for every finite `V⊂R^D`, the price of its binary diagonal is `δ(V)=W(V) = √(2π) E_{g~N(0,I_D)} max_{v∈V}⟨g,v⟩` (normalized so a segment has its length; planar polygons: half perimeter). Consequences used in the proof: convexity/translation invariance/homogeneity of flat prices (Lem. `lem:homogenization`), submodularity of `δ` (`lem:submod`), segment additivity, and finite-dimensional approximations of the support function by triangle support functions.
3. **Flat-case global accounting** (Anthropic Lem. E.4, Prop. E.5, Thm. E.6, `paper.txt:1822–1824`, `1851–1914`):
   - Balanced-product decomposition: any circuit of size `L` for the network polynomial `f_{k,ℓ}` gives `T_{k,ℓ} = Σ_{S balanced} t_S` with at most `L` products per balanced `S`, each routed through two hubs (`Lem. E.4`, `Lem. A.3`).
   - **One** spectral point `φ` is chosen on the finite set of **all** ends and hubs of **all** balanced sets simultaneously (a single Euclidean placement in `R^k`, `φ` depending only on `k`), not one per cut. Ends `(a,b)` sit at `½(e_a−e_b)/√2`; for balanced `S`, `w_S=Σ_{a∈S,b∉S}u_ab` has `‖w_S‖²=½k|S|(k−|S|)≥k³/9`; hubs sit at `±η w_S/‖w_S‖`, `η=1/(6√k)`. Every balanced cut is crossed by `|S|(k−|S|)≥2k²/9` wires; the hub displacement saves `k/12` in total wire length (`N−k/12`, `N=C(k,2)`).
   - Comparing `φ(T_{k,ℓ})` with the cover bound gives `log_2 L ≥ ℓ k^{3/2}/16`; with `k=r²`, `ℓ=100r` this is `log_2 L ≥ (log_2 m)^{4/3}/(16·100^{1/3}) = Ω((log m)^{4/3})` (up to lower-order additive terms), yielding `2^{Ω((log m)^{4/3})}` gates for the permanent; the sharpened Props. E.7–E.10 remove the threshold and reach `2^{(log m)^{4/3}/1600²}` in the Szeider port.
4. **Contracting-case diagonalization** (Anthropic §§F–K; not needed once Flat holds): Poincaré inequality → laws → trees → cutting computations → accelerator → diagonal refutation; gives the stronger `2^{Ω((log m)²/log log m)}` with ineffective constants.
5. **OpenAI VP/VNP hinge** (`Paper.tex:195–285`): if no strict shortening exists, a direct expander/balanced-cut/hub rerouting argument proves a lower bound; if a strict shortening exists, a stretch theorem (replay + boundary evaluation + Cartier operators) amplifies it to `2^{n^σ}`.

---

## 5. To which Buckets 1–28 does it belong, and why no C7/Cbar7 transplant

**Closest buckets:** **2** (GL-invariant/rank/Haemers/CVZ), **3** (Hilbert-space/PSD/orthogonal-rep; Lovász theta), **16** (fractional Haemers `H_f^F`). It is not a new graph-spectrum point at all; the natural pullbacks collapse to Bucket 16's floor. This is not "re-proposing a closed bucket": we are killing the transplant.

### 5.1 Type mismatch (the exact no-go)

Vrana's `Δ(𝒢)` consists of functions on finite graphs that are monotone under co-homomorphisms, multiplicative under **strong product** `G⊠H`, and additive under disjoint union. The Nov-2026 dichotomy is a statement about **tensor prices over a field `k` on a fixed finite party set `V`**: multiplicativity is under the tensor product of tensors (same parties), additivity is under direct sum, and the dichotomy's hypotheses quantify only over fields/spectral points. It outputs no graph parameter and no operation on vertex sets.

Moreover strong product multiplies vertex sets: `A_{G⊠H} = A_G⊗A_H + A_G⊗I + I⊗A_H`, not `A_G⊗A_H`. The **non-adjacency (conflict) matrix** is the tensor product: `A_{\overline{G⊠H}} = A_{\bar G}⊗A_{\bar H}`. Consequently strong-product-compatible tensor encodings are exactly the conflict/fitting-matrix encodings (Kronecker products), and those are the ones with the Haemers floor below. Other encodings (edge-wire graph tensors) are not multiplicative under `⊠`; using them loses Gate 1.

### 5.2 Quantitative kill of the natural pullbacks

- **Every OpenAI/Strassen spectral point `F` on two sites evaluated on a matrix `M` satisfies `F(M) ≥ rank(M)`:** `Δ_2(r)` is a restriction of any rank-`r` matrix, `F(Δ_2(r))=r` (`thm:main` gives `F_S(Δ_S(q))=q`), so monotonicity gives it. Hence on a fitting matrix of `C7`, `F ≥ minrank_F(C7) ≥ 4`; in the asymptotic fractional/blowup version `F ≥ H_f^F(C7)`.
- **Fractional-Haemers LP (reproduced in `script.py`, HiGHS, valid over every field):** `C5 → 2.5`, `C7 → 3.5`, `Cbar7 → 2.0`, `C7` blowups `q=2 → 7.0` (`/2 = 3.5`), `q=3 → 10.5` (`/3 = 3.5`). Thus `H_f^F(C7) ≥ 3.5` and `3.5 − ϑ(C7) = +0.18233279`.
  By Bukh–Cox multiplicativity (repo Bucket 16 / Stage 6 Theorem R1), `minrank_F(C7^{⊠d}) ≥ 3.5^d > ϑ(C7)^d` for every `d≥1` and every field `F`. So **no field, no rank-type spectral point, and no fitting-matrix pullback can produce `φ(C7) < ϑ(C7)`**; the gap is not a convention issue.
- **Other s-tensor functors:** clique 3-tensor gives `F=7` on `C7` (Bucket 14); `P_3` 3-tensor gives `F≈6.35/6.37` (Bucket 24); the repo's Stage 41 `CS41-All-s-PR` / `CS41-Cross-All-s` seals all `⊠`-sound partition-rank invariants and all OpenAI `R1` crossing sums at `≥ H_f^{\bar k}(C7) ≥ 3.5` for every order `s≥2` and every characteristic. The only unsealed residue is a non-crossing-sum variational `F_S(T)` on a non-standard tensor; **the flat/contracting theorem neither constructs such a tensor nor turns one into a graph functional on all finite graphs.**
- **Field cannot help:** `thm:flats` holds over every field, so Flat is universal; the Contracting branch is unnecessary, ineffective (no `μ`) and non-exclusive; neither branch references `C7`, `Cbar7`, or any graph.
- **Direction/encoding:** the flat-case proof starts from a hypothetical small circuit/cover of a **complete** network tensor `T_{k,ℓ}` (complete graph on `k` nodes, `ℓ` bits per edge; every balanced cut crossed by `≥2k²/9` wires) and bounds its tensor price from above. `C7^{⊠d}` is a sparse conflict structure (4-regular complement); balanced cuts of a cycle/path cross `O(1)` wires, so the `k^{3/2}` saving is unavailable without a new encoding. No reduction from `α(C7^{⊠d})` to such a cover is present.
- **Gate-window arithmetic (target side):** `7/ϑ(C7) = 1+sec(π/7) = ϑ(Cbar7) = 2.109916264174742` (to 4e-16); `ϑ(Cbar7) < √5` with width `0.1261517`; the required window for `φ(Cbar7)` is nonempty, so the kill is not vacuous. The mechanism simply produces no `φ` values on `C5, C7, Cbar7` at all.

### 5.3 Closest graph-level analogue (prior-art pointer)

Tomar, *Euclidean prices for tensors and graphs* (`2612.00226` v5, 2 Dec 2026) develops Euclidean price geometry for **graph tensors** and determines the asymptotic rank of graph tensors for many graphs, including `C7` under hypotheses. As recorded in `research/06_socratic_steps/socratic_step21_breakthrough/lit_scout/README.md` §1.3/§2.1, this is a tensor-spectrum invariant, **not** `Θ(C7)` and not a Vrana graph-spectrum point in the `(f(C7), f(Cbar7))` window. It is the closest verified graph-level analogue of the Euclid spectral-flat prices; it does not change this kill.

---

## 6. What `script.py` checks numerically/audit-wise (all values in `output.json`)

| Check | Result |
|---|---|
| Provenance: 78 primary files, sha256 + size vs remote `wick` | **78/78 match**, derived `paper.txt` sha matches, 70 page markers |
| Quote/line audit | 22 quotes, all anchors found; exact file + line spans + file hash in `output.json` |
| OpenAI VP/VNP `Paper.tex` | `flat=0`, `dichotom*=0`, `contracting case/hypothesis=0`; word `contracting=1` at line 867 (verb); actual hinge at 195–212 / 282–285 |
| Lovász `ϑ` via CLARABEL SDP | `C5=2.23606797752`, `C7=3.31766720742`, `Cbar7=2.10991626421`, `C5⊠C5=5.0000000018`, `C7⊠C7=11.006915725`, `C7⊠Cbar7=7.000000042` (all `optimal`, `|diff|<3e-8`) |
| Target window | nonempty: `ϑ(Cbar7)=2.109916264174742 < √5=2.23606797749979`; `7/ϑ(C7)−(1+sec(π/7)) = −4.4e−16` |
| OpenAI mean-width law (MC, `N=2·10⁶`, fixed seed) | segment `0.99868±0.00103` (exact 1); triangle `1.49886±0.00118` (exact 3/2); square `1.99910±0.00146` (exact 2); regular tetrahedron `1.82451±0.00062` (exact `3/π·arccos(−1/3)=1.8245203`); all |z|<1.3 |
| Flat-case hub geometry (Prop. E.5) explicit vectors | `k=8,16,32`: total end-to-hub distance ≤ `N−k/12` for every balanced `S` (max slack `−0.075, −0.099, −0.077`); identities `2Nη²≤k²η²`, `2η+δ≤0.34/√k`, coefficient `(1/12−1/50)/0.34=0.18627≥1/6` all hold |
| Flat-case exponent | `log₂L/(log₂m)^{4/3} = 0.0134652` for `r=10,100,1000`; equals `1/(16·100^{1/3})` |
| Fractional Haemers LP | `C5=2.5`, `C7=3.5`, `Cbar7=2.0`, `C7` blowups `/q = 3.5`; `3.5−ϑ(C7)=+0.18233279` |
| Fitting-rank sanity | `C5` circulant fitting matrix rank 3 (eigenvalues include `4.1e−16` zero, diag 1, zeros on non-edges); `C7` orthogonal representation in `R⁴` found (residual `2.2e−16`, Gram rank 4); in `R³` no solution (best multistart residual `0.466`) — consistent with `minrank_F(C7)=4` (numerical only, not a proof of the rank-3 obstruction) |

**Mean-width normalization note (correction to a prior repo number):** `sources` uses the primary-text convention `W(S)=√(2π)E max_{s∈S}⟨g,s⟩`, normalized so a segment has its length. For the regular tetrahedron side 1 this is `3/π·arccos(−1/3)=1.82452034`, twice the average-width value `3/(2π)·arccos(−1/3)=0.91226017` quoted in Stage 37 `P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md` §2.3. The wire exponent quoted there, `c_tet=(1/2)/0.91226=0.548089`, is the correct OpenAI-normalized value `1/1.82452`; only the label "mean width" for `0.91226` was off by the factor 2 convention. This does not affect the prior qualitative conclusion `c_tet>0.5`.

---

## 7. Status, falsifier, files

- **Status:** `killed` (transplant). Audit/numerical work is `numerical` + exact LP/SDP checks; no new theorem is claimed beyond the cited primary text and the elementary floor argument above.
- **Smallest falsifier:** exhibit an explicit Vrana graph spectral point `φ` (monotone under co-homomorphisms, multiplicative under `⊠`, additive under `⊔`, `φ(K_1)=1`) with `φ(C7) < 3.3176672073940954`, `φ(Cbar7) > 2.109916264174742`, `φ(C5) ≥ 2.23606797749979`, `φ(\bar K_m) ≥ m`; or give a construction from the Nov-23/24 flat/contracting proof text defining such a `φ` on all finite graphs. Equivalently, a gate-passing Species 2 manifest for this mechanism.
- **Files:** `script.py`; `output.json` = `output.txt` (exact stdout); `stderr.txt` (empty); `README.md`; `sources/PROVENANCE.json`; `sources/remote_sha256_check.txt`; `sources/{anthropic,euclid,vpvnp,circuit,sunflowers}/…` (primary copies). No `candidate/` directory: the mechanism does not suggest a quantitative Species 2 functional.
- **No candidate gate run was performed** (not applicable; `is_candidate=false`, `gate_passed=false`).
