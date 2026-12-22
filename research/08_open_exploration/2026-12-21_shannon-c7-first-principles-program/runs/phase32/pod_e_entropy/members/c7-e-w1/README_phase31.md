# c7-e-w1 — Phase 31: H-periodic quotient trie for n=9 best-R2 plane

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 31 (`task-161`) |
| Target | Quotient trie evaluator for n9 best-R2 K rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`; all343 vertices, uniform F7^9, mixture/cost/support |
| Status | **Implemented and verified with coset averaging.** All 343 vertices q=δ_s give exactly **R2=.006290758767102833, R_phi=.5164315747890058**, R_J=−.020822570100, R_full=.003175785, H−L=.882103906111, E[a]=2.801243956. Uniform q gives uniform F7^9: R2=R_J=6.332394697064, R_phi=6.659396019728, matching 9×n1 to ≤4e−13. **Correction:** R_phi for this K is `.516431575`, not `.429682791149`; the latter is another n9 shear's Rphi minimum (Phase28–30). Also the single-trie formula `q([d])W_d/Z` is only the conditional law at x∈H; true R2/Rphi for general q must average conditional tries over x syndromes t weighted by q(t). |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase30.md](README_phase30.md), [README_phase29.md](README_phase29.md), [README_phase28.md](README_phase28.md).
Natural logs; `K` rows above; `H=K⊥` size `7^6=117649`; quotient
`G/H≅F7^3` syndromes `s=Kx`, 343 cosets; `D9={0,±1}^9` size19683;
`W_d=u1^{wt(d)}`.

---

## 0. Outcome in one screen

1. **Quotient trie implemented** (`scripts/quotient_trie.py`).
   Precompute all `3^9=19683` offsets d, their weight `W_d` and syndrome
   `s=Kd∈F7^3` (343 codes). **All 343 syndromes occur**, with offset counts
   `39–65` (histogram in JSON); importantly
   `W_s=Σ_{d: Kd=s}W_d = 2.4159773526158617` is **constant** across s (as
   required by K hitting/Fourier duality). Thus `Z=Σ_s q_sW_s=W0` is
   independent of q∈Δ343.
2. **Correct H-periodic evaluation.** For x with syndrome t=Kx, conditional
   row weights over compatible d are
   `w_{t,d}=q(t+Kd) W_d/Z` (`Z=W0`); the x-marginal is `q(t)` (stationary
   face p_q). Collisions/entropy are invariant under adding x to symbols, so
   conditional level stats depend on d-prefix and t only through `q_t(s)=
   q(t+s)`. Therefore
   ```
   E[-ln C_i] = Σ_t q(t) E_{d~q_t W/Z}[-ln C_i(d-prefix)]
   E[phi(C_i)]= Σ_t q(t) E_{d~q_t W/Z}[phi(C_i)]
   target     = (Σ_t q(t) E_{d~q_t}[wt(d)]) ln(1/u)
   R2=Σ_i E[-ln C_i]-target;  Rphi=Σ_i E[phi(C_i)]-target
   H-L = H(q)+6ln7-9lnθ.
   ```
   The brief's single-trie `q([d])W_d/Z` is the `t=0` conditional only; it
   does **not** reproduce other vertices (single-trie over q=δ_s gave
   R2 .00629–.64514, Rphi .48459–.84512). Averaging over active t (weighted
   q_t) is required and restores translation invariance. For uniform q or
   single-support vertices the shifted trie is equivalent/shortcut.
3. **All 343 vertices verified:** q=δ_s, s=0..342, using true coset average;
   every one has exactly
   ```
   R2      = .006290758767102833
   R_phi   = .5164315747890058
   R_J     = -.02082257009973043
   R_full  = .003175784868793885
   H-L     = .8821039061113558
   E[a]    = 2.801243955545724
   ```
   (min=max over343). Row support counts per vertex vary39–65 but Z/W0 is
   constant; collision distribution translation-invariant. Total 343-vertex
   evaluation wall `.751 s` (~`2.2 ms`/vertex; each support ≤65 leaves).
4. **Uniform q=1/343 verified:** gives p_q uniform F7^9.
   `R2=R_J=6.33239469706435`, `R_phi=6.65939601972818`,
   `E[a]=4.73442787620802`, `target=2.78792753597459`,
   `C_full=...`, all match 9×n1 uniform values to `≤4.3e−13`;
   `H−L=6.719501483223?=ln343+6ln7−9lnθ` (checked to `3e−13`). One dense
   evaluation (`19683` leaves, full ternary trie) takes ~`.19 s`.
5. **Mixture sample (w1 sanity, not a scan):** q=.5δ_0+.5δ_49 (`g=(1,0,0)`;
   syndrome code49) gives true coset-averaged
   `R2=.954975816800`, `R_phi=1.361423107694`, both above vertex values;
   conditional-at-H single trie happens to equal this for this sign-symmetric
   two-point q (R2 diff `4e−16`), but general q can differ (the shift formula
   must be used). Endpoints q=δ_0,δ_49 are the verified vertex values.
6. **No R2/Rphi≤0** at vertices/uniform/sample; no conclusion on all mixtures
   here (w2). `H−L` positive; no unconditional Theta claim.

---

## 1. Formulas / cost / sparsity

- Syndrome map: code `(s0*49+s1*7+s2)`; offsets `d∈{0,1,6}^9`; weight
  `u^wt`; table `by_s[code]`; `W_s` constant as above.
- For each active t in `q`, build shifted `q_t(s)=q(t+s mod7)`; run ternary
  D-trie with leaf weights `q_t(Kd)W_d/Z`; multiply conditional level moments
  by q(t); sum; then
  `R2=Σmass_t(-lnC)-target`, `R_phi=Σmass_t phi(C)-target`,
  `target=Σ_t q(t)Ea_t ln(1/u)`.
- `R_J` uses global `EC_i=Σ_t q(t)EC_{i,t}` then `−ln`; `R_full` uses global
  `C_full=Σ_t q(t)Cfull_t`; implemented for completeness.
- D9 size19683; syndrome support343/343; counts per syndrome39–65;
  `Wsum min=max=2.41597735261586`; `Z=W0` constant.
- Cost: vertex trie support ~59 avg; 343 vertices `.75s`; dense uniform
  `.19s`; generic q cost proportional to active syndromes × support.
- Actual gap identity: `H−L=H(q)+6ln7−9lnθ`; at vertex H(q)=0 gives
  `.882103906111`; uniform q gives `ln343+6ln7−9lnθ=6.719501483...`.

---

## 2. Status / corrections / missing

**Verified:** quotient syndrome table all343; constant W_s/Z; coset-averaged
formula; all343 vertices uniform-H values; uniform q equals uniform F7^9;
sample mixture; cost/sparsity.

**Corrections to brief:**
- Rphi baseline for this K plane is **`.516431574789`**, matching Phase28/29/
  30 n9 best-R2 shear. `.429682791149` is the Rphi minimum at a different n9
  shear, not the uniform-H value of this plane.
- Single-trie weight `q([d])W_d/Z` is x∈H conditional only; general q requires
  the t-average above. Vertices/uniform still pass with true evaluation.

**Not done here (w2/w4):** all342 pairwise mixtures over t grids / full
343-simplex optimization; no R2/Rphi≤0 found on verified points. Global
R2/Rphi positivity proof open; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase31/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/quotient_trie.py
```
New script `scripts/quotient_trie.py` -> `outputs/quotient_trie.json`. Uses
copied `phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- Quotient D9 trie done: 19683 offsets; all343 syndromes supported; per-syndrome
  counts39–65; W_s constant2.4159773526 so Z constant.
- **All343 vertices verified true coset-average:** R2 `.006290758767103`,
  Rphi **`.516431574789006`**, RJ `−.020822570100`, Rfull `.003175785`,
  H−L `.882103906111`. Please correct brief Rphi `.42968279` (different n9
  shear).
- Uniform q: R2=RJ `6.332394697064`, Rphi `6.659396019728`, matches9×n1
  ≤4e−13.
- Warning: single-trie `q([d])W_d/Z` is conditional at x∈H only; true general-q
  evaluator must average over t with weight q(t) and shifted q_t. Sample
  mixture .5δ0+.5δ49 true R2 `.954976`, Rphi `1.361423` > vertices.
- No R2/Rphi≤0 on verified points; w2/w4 full scans not done here; no
  unconditional Theta claim.
