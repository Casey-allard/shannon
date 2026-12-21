# Prior art — α*(C7⊠C7), NPA/localizing hierarchies, and the Mergen Gap-Lemma claims

**Agent:** `lq-p4u-w09` (seat 9, pod4_upper). **Date:** 2026-12-21.
**Scope:** what is established (with precise source) versus claimed/unverifiable, for:
NPA hierarchy degree 4 / localizing moment SDPs; entanglement-assisted independence number
α*; quantum independence number of C7⊠C7 and odd-cycle strong powers; the Mergen
"Gap Lemma"/preprint claims; clique localizer inequalities and quantum clique constraints.

## 0. Bottom line

1. **Established general bound (published):** for every finite graph G,
   `α(G) ≤ α_q(G) ≤ α*(G) ≤ Θ*(G) ≤ ϑ(G)` and `α*(G) ≤ ϑ⁻(G)` (Schrijver variant);
   see Beigi [B10], Duan–Severini–Winter and Cubitt–Leung–Matthews–Winter as cited in
   Mergen's preview [M26]. On `C7⊠C7` this gives only
   `10 = α(C7⊠C7) ≤ α*(C7⊠C7) ≤ ϑ(C7)^2 = 11.0069156990181…`, hence
   **`α*(C7⊠C7) ∈ {10,11}`**. On odd-cycle strong products Schrijver's bound collapses
   to the Lovász value because the optimal primal Lovász matrix is entrywise nonnegative
   ([M26] p.2, citing [C+14]); no published improvement on `C7^n` was located.
2. **Restricted (projective) result, NOT an upper bound on α*:** for
   `α_q` (projective measurements on `I/d`), odd cycles satisfy
   `α_q(C_m⊠C_n) = ⌊m(n−1)/4⌋` for odd `3 ≤ m ≤ n`; in particular
   `α_q(C7⊠C7)=10` and `α_q(C9⊠C9)=18`. This follows from the projective rank
   `ξ_f(C_{2k+1})=(2k+1)/k` (Roberson; Mančinska–Roberson [MR16]) combined with
   Hales's classical construction [H73]; see [M26] pp.2–3. Since `α_q ≤ α*`, this only
   rules out projective maximally-mixed size-11 codes, **not** general POVM/non-uniform-H
   protocols.
3. **Mergen preprint [M26]:** real author-site Note Preprint (Dec 17 2026, updated
   Dec 19 2026; 4-of-25-page public preview; "pending institutional review"; page says
   "AI-agent performed… no separate human review"). It *claims*
   `α*(C_n^{⊠2}) ≤ (n²−9)/4` for odd `n ≥ 7`, hence `α*(C7⊠2)=10` and
   `α*(C9⊠2)=18`, plus higher-power and asymmetric-product exclusions. The preview
   contains **no proof, no definitions of the intermediate operators, no lemma/theorem
   proof bodies, no Lean/code artifact**; the supplied `-review.html` URL was 404 and no
   arXiv record was found in the 2026-12-20 audit recorded in
   `2026-12-20_alpha-star-c7-sq/notes/source_status.md`, `proof_reconstruction.md`,
   `independent_audit.md`. **Status: claimed, unverified from the accessible record, not
   refuted.** A GitHub-repo search hit `gokhanmergen/agentic-information-theory` appeared
   in web search; it was not verified here and no machine-checkable odd-cycle proof was
   located.
4. **NPA/localizing hierarchies:** the standard NPA moment/localizing SDP hierarchy
   [NPA08] is the natural rigorous relaxation framework; nevertheless **no published
   degree-4 (or any finite degree) NPA calculation deciding `α*(C7⊠2)` was located** in
   the repository or on the web. The old degree-3 campaign (inside repo) is the closest
   prior work: 392-slot symmetry reduction, no exclusion of m=11, numerically
   near-feasible positive-p pseudo-moment at m=11, no dual certificate. Our independent
   audit (this seat) reproduces its exact structure and the near-feasibility number.
5. **Clique localizers:** the named inequalities are simply tracial localizing matrices
   `L_P[w,w'] = τ(w* P w') ⪰ 0` for PSD P (NPA localizing step [NPA08]) applied to
   clique operator sums `A_i(Q)=Σ_{u∈Q} A_i^u`. At degree 3 (`w,w' ∈ {1,A_a}`),
   `L_{A_i(Q)}` and `L_{H−A_i(Q)}` are sums of site localizers and `A_i(Q)A_j(Q)=0`,
   `i≠j`, is a sum of site zero products: **structurally redundant** (old campaign and
   this audit agree). Genuinely new clique constraints first occur at degree 4, using
   *squared* localizers `L_{A_i(Q)^2}`, `L_{(H−A_i(Q))^2}`, `L_{H^2}`, etc., which contain
   the cross-site moments `τ(A_b A_i^u A_i^v A_c)` (`u≠v ∈ Q`) and `H`-coupled moments
   not present at degree 3 (peer seat `lq-p4u-w06` `notes/DEFINITIONS.md`; note
   `V_Q ≰ H` in general, so `L_{R_Q}` is invalid for non-uniform H). No literature
   theorem under the phrase "clique localizer inequality" was located; the underlying
   object is the standard localizing moment matrix.

## 1. Precise citations and what each source actually establishes

| ID | Source | Established / verified | Status |
|---|---|---|---|
| [B10] | Salman Beigi, *Entanglement-assisted zero-error capacity is upper bounded by the Lovász theta function*, arXiv:[1002.2488v2](https://arxiv.org/abs/1002.2488v2), Phys. Rev. A **82**, 010303(R) (2010) | Abstract (fetched 2026-12-21, HTTP 200): "the Lovász theta function is an upper bound on the zero-error capacity even in the presence of entanglement between the sender and receiver." Hence `α*(G) ≤ Θ*(G) ≤ ϑ(G)`; `α*(C7⊠2) ≤ ϑ(C7)^2 = 11.006915699…` ⇒ integer ≤ 11. | **Published/verified** |
| [MR16] | Laura Mančinska, David E. Roberson, *Quantum homomorphisms*, J. Combin. Theory Ser. B (2016), arXiv:[1212.1724v2](https://arxiv.org/abs/1212.1724) | Quantum graph homomorphisms, quantum independence number `α_q`, quantum clique number `ω_q`; `α_q ≤ α*` (repo note `2026-12-20_alpha-star-c7-sq/notes/npa_audit.md` §1). | Published; `α_q≤α*` direction is standard and checked in old notes |
| [H73] | R. S. Hales, *Numerical invariants and the strong product of graphs*, J. Combin. Theory Ser. B **15** (1973) 146–155 (as cited in [M26] ref [12]) | Classical independence numbers/constructions on strong powers of odd cycles; attains `⌊m(n−1)/4⌋` for odd `m,n`. Also Baumert–McEliece–Rodemich–Rumsey–Stanley–Taylor (1971) for the exact finite values (`α(C7⊠2)=10`, `α(C7⊠3)=33`), as recorded in repo notes. | Established; refs as cited in old repo notes/[M26] |
| [M26] | Gökhan Mergen, *Entanglement-Assisted Zero-Error Capacity of Odd-Cycle Strong Products and State-Weighted Orthogonal Packings*, author-site Note Preprint, Dec 17 2026 (updated Dec 19 2026), <https://www.gokhanmergen.com/agentic-information-theory/papers/entanglement-assisted-zero-error-odd-cycles.html> | Public 4-of-25-page preview only (saved text in `2026-12-20_alpha-star-c7-sq/sources/paper_preview.txt`). **Claims:** `α*(C_n^{⊠2}) ≤ (n²−9)/4` (odd `n ≥ 7`), `α*(C7^2)=10`, `α*(C9^2)=18`; `α*(C_n^{⊠k}) ≤ ϑ(C_n)^k − (6/25)n^{k−2}/2^k` for `k≥3`, odd `n≥6k`; nine exact-rational higher-power/asymmetric exclusions (Table II not in preview); parameter chain `α ≤ α_q ≤ α_p ≤ β* ≤ α*_frac ≤ ϑ`, `α_q ≤ α* ≤ α*_frac ≤ ϑ`; fractional clique-cover reduction `α*(G⊠H) ≤ χ̄_f(G) α*_frac(H)`; `β*(C_{2k+1})=2<ϑ(C_{2k+1})`. Page claims all analytical propositions formally verified in Lean 4 and reproducible scripts. **No proof/definitions/code in the accessible record.** | **Unverifiable claim / not refuted; not peer-reviewed; treat as conjecture** |
| [C+14] | Cubitt, Leung, Matthews, Winter; and Cubitt, Mančinska, Roberson, Severini, Stahlke, Winter, *Bounds on entanglement-assisted source-channel coding via the Lovász ϑ number and its variants*, IEEE Trans. Inf. Theory **60**(11):7330–7344 (2014) (as cited in [M26] refs [3],[8]) | Source of the CLMW operator formulation of `α*`; one-shot Schrijver sharpening `α* ≤ ϑ⁻`. [M26] p.2 notes Schrijver collapses to `ϑ` on odd-cycle strong powers because the optimal primal Lovász matrix is entrywise nonnegative. | Published (secondary via repo notes/[M26]; original papers not individually fetched here) |
| [NPA08] | M. Navascués, S. Pironio, A. Acín, *A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations*, New J. Phys. **10**, 073013 (2008), arXiv:[0803.4290](https://arxiv.org/abs/0803.4290) | Standard NPA moment/localizing hierarchy: moment matrix `Γ_{ij}=L(w_i^* w_j) ⪰ 0` and localizing matrices `L_{P}[w,w']=L(w^* P w') ⪰ 0` for positive polynomials; level k uses words up to length k. A convergent outer hierarchy (not finite-certifying at low degree in general). | Standard, published |
| [DW] | R. Duan, S. Severini, A. Winter, *Zero-error classical communication with entanglement* (as cited in [M26] ref [7]) | `α*(G) ≤ Θ*(G) ≤ ϑ(G)`. | Cited via [M26]; not separately fetched |
| [R12] | D. E. Roberson, *Variations on a theme: Graph homomorphisms and partial orders* (as cited in [M26] ref [10]) | Projective rank `ξ_f`, `α_p(G)=|V(G)|/ξ_f(G)` for vertex-transitive G, `ξ_f(C_{2k+1})=(2k+1)/k`, hence `α_p(C_{2k+1})=k`; combined with Hales gives `α_q(C_m⊠C_n)=⌊m(n−1)/4⌋`. | Cited via [M26]; not separately fetched |
| [Li26] | Yinan Li, *Entanglement-assisted Shannon capacity can be smaller than the Lovász theta function*, arXiv:[2612.15316](https://arxiv.org/abs/2612.15316) (as verified in repo `2026-12-20_2026-12-20_curvature-asymmetry/notes/literature.md`) | Hermitian Schatten-norm upper bound `O(G)`/`O_p(G)` giving `Θ*(G) < ϑ(G)` on McLaughlin and `Q^-(5,q)` point graphs. **Full text has zero occurrences of C7/odd cycle; no claim on `α*(C7⊠2)`.** | Published/preprint; verified in repo literature note |
| [M26b] | Gökhan Mergen, *Tighter Bounds on the Smallest Superadditive Pair for the Shannon Capacity of Graphs*, author-site Note Preprint, draft Dec 15 2026 (updated Dec 19 2026), "Pending Lean validation" | Verified abstract (repo `notes/literature.md` §1.5): `12 ≤ s* ≤ 28`, `n₀ ≤ 14`, `n_ϑ ≤ 13`, and `s* ≥ 15 ⇒ Θ(C7)=ϑ(C7)`. Not about `α*(C7⊠2)`; the stronger wording in the master map was not located. | Unreviewed author preprint; not directly relevant to α* |

Additional context (standard): CLMW definition of the entanglement-assisted independence
number (operator formulation recorded in `2026-12-20_alpha-star-c7-sq/notes/npa_audit.md`
§1, "CLMW10; formulation confirmed by the lead from arXiv:1810.00744"); graph `C7⊠C7` is
the 7×7 toroidal king graph with 49 maximal 2×2 cliques; `ϑ(C7)=7cos(π/7)/(1+cos(π/7))≈
3.3176672073940954`, `ϑ(C7)^2≈11.0069156990181`.

## 2. Repository prior-art traversal (what was actually searched)

- `grep`/`glob` over `research/08_open_exploration/**` for
  `Mergen | Gap Lemma | entanglement-assisted independence | alpha*(C7) |
  quantum independence | alpha_q | NPA | localizing | clique` and read the key notes:
  - `2026-12-20_alpha-star-c7-sq/notes/npa_audit.md` — degree-2 t racial moment audit:
    21 scalar variables, blocks 50/49, threshold `ϑ(C7)^2=11.0069…` (does not exclude
    m=11); degree-3 counts formulated but not solved; warns that Cycle 25/27/28
    "NPA-(1+AB)" numbers (`α_q(C7^2)=10`, `α_q^*≈10.30`) and `Tracial-NPA_2≈10.067` are
    **projective/tracial** parameters and do NOT upper-bound `α*`.
  - `2026-12-20_alpha-star-c7-sq/notes/proof_reconstruction.md`, `source_status.md`,
    `operator_lemmas.md`, `independent_audit.md` — the Mergen preview audit, proof
    reconstruction of the Gap Lemma, and source status (only 4-of-25 pages public;
    404 review URL; no arXiv; no Lean/code).
  - `2026-12-20_alpha-star-c7-sq-close/` (README, notes/npa2_sdp.md, notes/npa2_verify.md,
    notes/gap_lemma.md, notes/final_audit.md, checks/npa2_sdp.py, checks/npa2_verify.py,
    checks/gap_probe.py, results/*.json) — the degree-3 baseline audited by this seat.
  - `2026-12-20_2026-12-20_curvature-asymmetry/notes/literature.md` — verified arXiv
    citations for Vrana, de Boer–Buys–Zuiddam, Mghirbi–Douglas, Yinan Li, Mergen [M26b].
  - `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Buckets 1–37 — closed classical upper-bound
    engines; Bucket 20/25/26 explain why degree-2/Shor/2-point Lasserre-1 cannot certify
    Booleanity; Bucket 27 fixed-level Terwilliger/Lasserre-k collapses asymptotically;
    §3 commit `bf58fc3d` records the degree-3/α* state.
  - Peer upper-half notes (allowed): `lq-p4u-w06/notes/DEFINITIONS.md` (degree-4 clique
    localizers), `lq-p4u-w02/outputs/orbit_counts.json` and
    `lq-p4u-w03/outputs/orbit_counts_k4_m11.json` (degree-4 orbit counts:
    `k=4,m=11` → `33,784` nonzero cyclic orbits, `22,878` zero orbits).
- `scripts/archive_search.py` was inspected: it hardcodes
  `REPO_ROOT = /home/callard/shannon` and `DB_PATH = /home/callard/shannon/memory/
  ARCHIVE_INDEX.sqlite`; on this macOS iCloud checkout that path does not exist, so the
  FTS index tool was not runnable unchanged. The repository-wide FTS content was
  instead covered by the `grep` traversal above. (Read-only; no files outside this seat
  were modified.)
- Web search (`web_search`/`web_fetch`, 2026-12-21): Beigi arXiv page fetched; searches
  for NPA degree 4 + entanglement-assisted independence, quantum independence of C7^2,
  and Mergen odd-cycle claims returned no additional peer-reviewed degree-4 NPA
  calculation for `α*(C7⊠2)`; only the Mergen preview/author-site material and the
  standard α_q/α_p literature were found.

## 3. Strongest known upper bounds on α*(C7⊠C7) — exact statement

- **Published unconditional:** `α*(C7⊠C7) ≤ ϑ(C7⊠C7) = ϑ(C7)^2 =
  11.0069156990181…` [B10] (also via [DW]), hence integer `≤ 11`. Sharper one-shot
  bound `α* ≤ ϑ⁻` [C+14] equals `ϑ` on `C7⊠C7` (optimal Lovász matrix entrywise
  nonnegative), so still `11.006915…` and integer `≤ 11`. **No published bound of 10
  is established.**
- **Classical lower bound:** `α(C7⊠C7)=10`, attained by Hales [H73] (explicit
  independent set of 10 in `Z7²`), so `α* ≥ 10`. Therefore `10 ≤ α*(C7⊠C7) ≤ 11`.
- **Projective only:** `α_q(C7⊠C7)=10` [MR16, H73]; this is a lower bound on `α*` and
  rules out projective maximally-mixed size-11 codes only.
- **Claimed:** `α*(C7⊠C7)=10` in [M26] — unreviewed, proof not accessible, not
  independently verified; should be cited as a claim.
- **Degree-3 tracial NPA (old campaign + our independent audit):** no dual certificate;
  m=10 feasible; m=11 has a numerically near-feasible positive-p pseudo-moment
  (SCS p=0.0005, min block eigenvalue `−1.92e-9` old / `−1.71e-9` our independent
  reimplementation), so degree 3 gives **no upper bound below 11**.

## 4. What a degree-4 proof of α*(C7⊠2) ≤ 10 would have to overcome

1. **Valid new moments, not just re-summed degree-3 constraints.** Degree-3 site
   localizers and clique-sum localizers are redundant (§0.5). At degree 4 one may add
   fourth moments `τ(A_a A_b A_c A_d)` and squared clique localizers
   `L_{A_i(Q)^2}[w,w'] = τ(w* A_i(Q)^2 w')` (and `L_{(H−A_i(Q))^2}`, `L_{H^2}`,
   `L_{A_i(Q)H}` blocks; peer `w06` DEFINITIONS). These contain genuinely new
   cross-site moments `τ(A_b A_i^u A_i^v A_c)` (`u≠v∈Q`) and `H`-coupled moments.
   One must keep `L_{R_Q}` **out** unless `R_Q ⪰ 0`, which is false for non-uniform H
   (`V_Q ≰ H`; explicit m=2 full-protocol counterexample in `w06`).
2. **Unrestricted protocol class.** No `H=I/d`, no idempotence/projectivity, no
   `τ(HX)=τ(X)`, no `H`-commutation; general POVMs and non-uniform states. In
   particular the known `α_q=10` does not close the POVM case.
3. **A genuine exclusion of m=11 at the new level, with a certificate.** The m=11
   degree-3 SDP has a positive-p near-feasible point (`p~5e-4`, min block eigen
   `~−2e-9`), so m=11 is *not* separated by degree 3. A degree-4 proof must either prove
   the degree-4 SDP infeasible at m=11 (or max p = 0) and produce a **dual PSD
   certificate with positive margin**, ideally exact-rational or interval-verified
   eigenvalues — SCS-only or solver `NumericalError` is not a certificate (campaign
   rule). CLARABEL already returned `NumericalError` at m=11 in degree 3 and also
   failed at m=10 in our differently ordered independent reduction (a conditioning
   fragility). CLARABEL is required for any claimed certificate.
4. **Size/conditioning.** `k=4,m=11` has 33,784 nonzero cyclic fourth-moment orbits
   (peer `w03`), versus 371 third-moment real parameters; the degree-4 reduced SDP is
   much larger and poorly conditioned unless scaled/phase-I treated. The full
   degree-4 moment/localizing blocks are also much larger than the degree-3 max 50×50
   (and max 24×24).
5. **Alternative Gap-Lemma route:** `D:=Σ_Q d(Q)=n²−4m`; the target `m ≤ (n²−9)/4` is
   `D ≥ 9`. ϑ gives only `D ≥ 5`; `D ≡ 1 (mod 4)`, so one must exclude `D=5` for odd
   `n≥7` (attained classically at n=5). Local PSD-only facts `d(Q)≥0`,
   `ψ(Q)=‖H^{1/2}−V_Q^{1/2}‖_2² ≤ d(Q)`, `Tr(R_Q)_±` bounds, and operator-concavity
   lifts give only the trivial `m ≤ n²/4`; the scalar/fractional clique relaxation
   permits `m=12, D=1`. Any operator proof must use noncommutativity/orthogonality
   beyond trace constraints; refuting `‖R_Q‖_1 ≤ 2d(Q)` (ratio 16.97 witness) blocks
   naive local trace-norm routes. This is open.
6. **Degree 4 is the right *next* level, not a guaranteed decision:** degree 2
   collapses to `ϑ²=11.0069…`; degree 3 includes third moments + site localizers yet
   is numerically too weak at m=11; degree 4 is the first level containing the new
   squared-clique localizers and fourth moments, so it is the natural minimal next
   SDP to run. Whether it excludes m=11 is open; the NPA hierarchy converges only in
   the limit, and a degree-4 feasible pseudo-moment at m=11 would still not prove
   `α*=11` (nor would it exclude a deeper-level proof).

## 5. Explicit non-establishments / warnings

- Do **not** cite `α_q(C7⊠2)=10` or `Tracial-NPA_2≈10.067` or the Cycle 25/27/28
  "NPA-(1+AB)" values as upper bounds on `α*(C7⊠2)`; they concern restricted
  projective/fractional parameters (`≤ α*` direction).
- Do **not** cite [M26] as a proved theorem; it is an unreviewed author-site preview
  without public proof artifacts. The "Gap Lemma"/"halved clique defect" terms in the
  local map are reconstructions, not definitions verified from [M26].
- `α*(C7)=3` follows from `α(C7)=3` and `α*≤ϑ(C7)≈3.3177<4` [B10]; `α*(C7⊠2)` is
  the unresolved case.
- The exact classical values `α(C7^2)=10`, `α(C7^3)=33` are cited in repo notes from
  Baumert et al. (1971)/Hales and Lean certification; only their lower-bound witnesses
  were re-verified in this seat's structural audit (not re-proved here).
