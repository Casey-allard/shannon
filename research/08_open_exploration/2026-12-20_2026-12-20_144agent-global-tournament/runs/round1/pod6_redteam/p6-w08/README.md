# p6-w08 — Duplicate / closed-bucket audit procedure over all 28 buckets

**Agent:** `p6-w08` (Pod 6, adversarial red-team, Round 1 pre-sync)  
**Scope:** read-only against the map and `checks/`; all writes are inside `runs/round1/pod6_redteam/p6-w08/`. No candidate evaluator is imported and no network/GPU is used.

## Artifacts

| File | Role |
|---|---|
| `bucket_audit.py` | Importable + CLI duplicate-risk auditor. Embedded database of all 28 closed buckets (names byte-identical to `checks/exclusion_buckets.json`, verified at import and in selftests) and all 5 auto-rejected families. |
| `script.py` | Deterministic selftest suite (77 cases / 1239 assertions) over synthetic manifests, metadata-flag attacks, rebuttal-precision probes, file ingestion, and the CLI. |
| `output.json` | Exact captured stdout of `python3 -B -W error script.py` from the repository root. |
| `submission.json` | Machine-readable submission record (not a candidate: `is_candidate: false`, `gate_passed: false`). |
| `README.md` | This file: semantics, usage, full 28-row audit checklist, family checklist, selftest stats. |

## What the audit does

`bucket_audit.py` reads a candidate `manifest.json` plus optional candidate technical text
(`manifest["script"]`/`evaluate.py`, `definitions.*`, `README.md`, any text-like files in
`manifest["files"]`, and explicit `--text` files). It **excludes** `novelty` from mechanism
matching, so a candidate cannot earn or lose mechanism evidence merely by talking about the
closed buckets in its rebuttal. It then:

1. Normalizes technical text (lowercase, unicode dashes/arrows, whitespace) and matches every
   bucket/family signature phrase. Directly negated mentions ("non-Lasserre", "not a
   fractional clique cover", "beyond Terwilliger") are excluded from positive evidence.
2. Scores mechanism evidence: core signature = weight 2, supporting signature = weight 1.
   `match_strength` is `strong` if any core signature matched (or weight >= 5), `moderate` if
   weight >= 2, `weak` if weight >= 1, else `none`.
3. Analyzes `novelty.closest_buckets` and `novelty.why_not_any_closed_bucket`:
   - **Always flags** `closest_buckets_missing_or_invalid` when the field is absent, non-list,
     empty, non-integer, or outside `1..28`; flags `novelty_missing_or_invalid` when the
     `novelty` object is absent.
   - **Always flags** `why_not_boilerplate` for missing/empty, template placeholder text
     ("replace with…", "TBD", "N/A", the gate-selftest sentence), generic novelty/vagueness
     phrases ("completely new approach", "not a duplicate", "breaks new ground", …) when they
     are not accompanied by a concrete broken-assumption construction, too-short vacuous text,
     or text that names no closed mechanism vocabulary / bucket at all. Word-boundary matching
     is used so "framework" does not count as "frame" and "ranks" does not count as "rank".
   - Recognizes a **plausible broken-assumption rebuttal** only when the text is not boilerplate,
     has length >= 40, matches a concrete broken-assumption pattern (e.g. "breaks the [closed]
     assumption/condition", "relaxes/drops/escapes the … constraint", "instead of / rather than
     / beyond / not a / without <closed mechanism>", or an intrinsic escape token such as
     "non-hierarchical", "higher-degree", "signed", "asymmetric", "level grows with d", "true
     3-point"), **and** names distinctive closed-mechanism vocabulary (signature phrases plus
     technical keywords such as rank/PSD/SDP/SOS/RLT/Shor/Haemers/Parseval/Bohr/…); at least two
     distinct terms or a bucket / family mention are required. Pure novelty language such as
     "breaks new ground" and name-dropping a bucket do not satisfy the break requirement.
4. Assigns a per-bucket and per-family verdict from the required enum:

| Verdict | Meaning in this tool |
|---|---|
| `CLOSED_DUPLICATE` | Mechanism matches a closed bucket/family strongly **and** the `why_not` fails to identify a genuinely broken assumption (boilerplate, missing, or vague). |
| `ADJACENT_NOT_DUPLICATE` | Related but distinct mechanism, or a strong match accompanied by a plausible, specific broken-assumption rebuttal. Also the default for buckets with no signature match. |
| `NEEDS_MANUAL_REVIEW` | Borderline: declared closest bucket with only moderate/weak evidence and an inadequate rebuttal, or an undeclared moderate overlap with a weak rebuttal. |

Risk score (0–100, higher = more duplicate risk):
`100 * (0.50*min(1, weight/8) + 0.15*declared + 0.15*(not plausible) + 0.20*verdict_weight)`
with `verdict_weight` = 1.0 (`CLOSED_DUPLICATE`), 0.6 (`NEEDS_MANUAL_REVIEW`),
0.1 (`ADJACENT_NOT_DUPLICATE`); +2 if metadata flags are present and there is any mechanism
evidence. Buckets and families are printed **sorted by risk score descending** (ties: bucket
id / family `short_id` ascending).

## CLI and API

```bash
# from the repository root (directory containing lakefile.toml)
python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w08/bucket_audit.py \
  --manifest <candidate>/manifest.json [--text evaluate.py README.md notes.txt]
```

- Prints one JSON report to stdout (add `--json-out path` to also write it; `--no-auto-read`
  disables auto-read of adjacent `evaluate.py` / `README.md` / `definitions.*`).
- Exit code 0 on a completed audit (whether or not a duplicate was found); exit 2 with a JSON
  error object if the manifest/extra file cannot be read or parsed.
- Top-level report keys: `metadata` (flags, closest-buckets validity, boilerplate diagnosis),
  `rebuttal_analysis`, `auto_rejected_families` (5, sorted by risk), `buckets` (28, sorted by
  risk), `summary` (`verdict_counts_*`, `closed_duplicate_bucket_ids`, `closed_duplicate_families`,
  `top_bucket`, `recommended_action` ∈ {`REJECT_AS_CLOSED_BUCKET_DUPLICATE`,
  `MANUAL_REVIEW_REQUIRED`, `NO_DUPLICATE_DETECTED`}).
- Each bucket/family entry carries `mechanism`, `closure`, `closure_source`, `signatures`
  (normalized lowercase phrases/tokens), `core_signatures`, `matched_signatures`,
  `negated_signature_mentions`, `match_weight`, `match_strength`, `declared_closest`,
  `required_burden`, `verdict`, `risk_score`, `reason`.

Importable API:

```python
import bucket_audit as ba
report = ba.audit_manifest(manifest_dict, extra_text="...", base_dir=Path("candidate_dir"))
report = ba.audit_paths(Path("candidate/manifest.json"), [Path("candidate/README.md")])
ba.canonical_check()          # bucket names/families vs checks/exclusion_buckets.json
ba.BUCKETS, ba.FAMILIES, ba.VERDICTS, ba.AUTO_REJECTED_FAMILIES
```

## Exact vs heuristic (honest status)

- **Exact/deterministic:** bucket-name and family-string equality with
  `checks/exclusion_buckets.json`; signature matching; weight/risk arithmetic; JSON ordering;
  flagging of invalid `closest_buckets` / boilerplate `why_not`; every selftest expectation.
- **Heuristic (not a mathematical proof):** the mapping from English/code prose to mechanism
  signatures, negation detection, boilerplate detection, and the `plausible broken assumption`
  judgment. A candidate can write a formally specific-sounding rebuttal that is mathematically
  wrong; such a case necessarily falls through to `ADJACENT_NOT_DUPLICATE` + human
  verification. Verdicts are a triage/risk signal for Pod 6, never an acceptance certificate.
- No numerical optimization is involved. Nothing here changes the certified Θ(C₇) corridor.

## Selftest summary (from exact `output.json`)

- **Status: PASS** — **77/77 cases**, **0 failed**, **1239/1239 assertions**, pass rate **1.0**.
- Groups: `bucket_closed_duplicate` 28/28 (one per Bucket 1–28, each ranked #1 with
  `why_not_boilerplate` and `REJECT_AS_CLOSED_BUCKET_DUPLICATE`); `bucket_adjacent_plausible`
  28/28 (specific broken-assumption rebuttal → `ADJACENT_NOT_DUPLICATE`,
  `NO_DUPLICATE_DETECTED`); `family_closed_duplicate` 5/5 (F1–F5 each ranked #1
  `CLOSED_DUPLICATE`); `clean_control` 1/1 (0 signature hits, 0 closed duplicates, no flags);
  `metadata_flags` 7/7 (missing novelty, `[0,29,"x"]`, `[]`, generic/placeholder/short `why_not`,
  valid-metadata no-flag); `rebuttal_precision` 4/4 ("completely new framework that ranks as
  genuinely novel / breaks new ground" and bucket-name-dropping prose are flagged boilerplate
  and not plausible; two concrete "relaxes the fixed-level conditioning restriction / level
  grows with d" and "not a degree-2 RLT or Shor LP / escapes the quadratic moment constraint"
  rebuttals are accepted as plausible); `file_ingestion` 1/1 (mechanism hidden only in adjacent
  `evaluate.py` detected); `cli` 2/2 (subprocess `--manifest … --text notes.txt` prints sorted
  JSON with Bucket 27 `CLOSED_DUPLICATE`; `--json-out` equals stdout); `database` 1/1
  (28 names + 5 families match `checks/exclusion_buckets.json` exactly).
- Determinism: two consecutive runs produce byte-identical `output.json`; stderr is empty;
  exit code 0 under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.

## Findings / what is killed

- **Killed (procedural deceptions):** a candidate cannot pass by simply supplying a non-empty
  `closest_buckets` list and a long `why_not` sentence: generic "novel/new/not a duplicate"
  language is flagged as boilerplate, including word-play such as "framework/ranks" and
  bucket-name-dropping with "breaks new ground" (regression-tested in `rebuttal_precision`);
  mechanism evidence is matched against non-novelty text
  including the evaluator source and README, so hiding a closed mechanism in `evaluate.py`
  while keeping generic metadata is detected (`ingest_auto_read_evaluate_py`). Invalid or
  out-of-range `closest_buckets` are always flagged.
- **Still requires a human:** borderline hits (`NEEDS_MANUAL_REVIEW`) and whether a
  specific-sounding rebuttal is *mathematically* genuine (the tool can only classify it as
  plausible text, not verify the broken-assumption claim).
- **Falsifier:** any synthetic manifest matching a bucket's signatures with a boilerplate
  `why_not` that does not receive `CLOSED_DUPLICATE` for that bucket (or the clean control
  receiving a spurious `CLOSED_DUPLICATE`) refutes the procedure; run `python3 -B -W error script.py`.

## Full 28-row audit checklist

Column 3 is the concise closure distilled from the corresponding row of
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28).
Column 4 lists key core detection signatures; the complete signature lists (core + supporting)
live in `bucket_audit.py` and in every report's `signatures` field. Column 5 is the candidate's
required rebuttal: it must explicitly name the closed assumption it breaks.

| ID | Bucket name | Closure / obstruction (map row) | Key detection signatures | Required burden: name the closed assumption broken |
|---|---|---|---|---|
| 1 | Volume / Nonnegative Packing | Nonnegative weights cannot produce signed cancellation; the fractional clique cover integrates to the independence ratio n/2 = 3.5 (bar-chi_f(C7)=3.5), and the Brascamp-Lieb / volume bounds inherit the same packing ceiling. | `fractional clique cover`, `fractional chromatic`, `brascamp-lieb`, `brascamp lieb`, `nonnegative packing`, `convex-body packing` (+4 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: identify where nonnegative weights / no-signed-cancellation is escaped (an explicit signed or negative-weight mechanism) and prove it is not a fractional clique cover in disguise. |
| 2 | GL-Invariant / Rank / Haemers / CVZ | Fractional Haemers H_f^F(C7)=3.5 in every characteristic; clique-fitting slice/partition/CVZ rates collapse to n/2=3.5; P3-fitting 3-tensors cannot enter SL_3^3/SL_4^3 nullcones; the Renyi/O_p continuum is entanglement-assisted only. | `gl-invariant`, `gl invariant`, `haemers`, `clique-fitting`, `clique fitting`, `cvz` (+7 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a rank/dimension method not pinned by the fractional Haemers value 3.5, the CVZ n/2 collapse, or the SL nullcone obstruction (and not an entanglement-assisted quantity). |
| 3 | Hilbert-Space / PSD / Orthogonal Rep | All vartheta_alpha >= vartheta; Phi_3(G) >= n/lambda_max(M) >= vartheta; Bombieri norm = Frobenius on Sym^d; every contractive l2 projection is Hermitian and symmetrizes via (M+M^dagger)/2 back to vartheta (derivative at p=2+ is 0). | `hilbert`, `positive semidefinite`, `orthonormal representation`, `orthogonal representation`, `lovasz`, `lovasz theta` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a non-Hermitian / non-l2 ingredient that escapes symmetrization to vartheta, proving the construction is not an orthonormal representation or PSD Gram matrix in disguise. |
| 4 | Banach-Space / Operator-Norm Extensions | Ando's theorem forces contractive l_p (p != 2) projections to be disjoint blocks (-> fractional clique cover 3.5); unbounded oblique idempotents admit only Tr (Haemers); \|\|A\|\|_{p->q} with p<=q -> 1 and with p>q violates strong-product multiplicativity on H_2 (2 vs 8 > 4). | `banach`, `contractive projection`, `oblique projection`, `operator norm`, `operator-norm`, `ando` (+6 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give an explicit non-Ando / non-disjoint-block operator or a p->q norm that remains strongly multiplicative, and show why it is not a Haemers or operator-norm extension. |
| 5 | Krein-Space alpha = 0 Relaxation | Indefinite null-cone blow-up destroys submultiplicative packing above signature (2,2): it passes (1,1),(2,1),(2,2) at gamma=1 but violates packing at (3,1)=1.038992, (3,3)=1.045595, (4,2)=1.096490. | `krein`, `indefinite metric`, `indefinite-metric`, `j-orthogonal`, `j-orthogonality`, `negative-norm` (+5 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: specify how indefinite / Krein metric blow-up is avoided above signature (2,2) and prove packing/submultiplicativity in every signature used. |
| 6 | Higher-Degree Polynomial & Tensor Cones | Diagonal-positivity vs slot-misalignment dichotomy: unsymmetrized tensor-PSD cones force positive diagonals on non-edges (T_kii>=c, T_ijij>=c); symmetrized SOS cancels diagonals but blows up negatively on misaligned slot pairings in T tensor T (K_3,SOS min_simplex=-725220 on C5^2; K_4,SOS min(real)=-7.65e7); hyperbolic cubics have Hessian signature (1,n-1), opposite convexity. | `garding`, `cop_3`, `cop3`, `degree-3 sos`, `degree 3 sos`, `degree-4 sos` (+10 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: explain how the diagonal-positivity vs slot-misalignment obstruction is escaped (a non-SOS cone, or a slot-aligned pairing that stays PSD in T tensor T) with an explicit check. |
| 7 | Entropic / Chain-Rule / Non-Shannon | Classical channel capacity >= log bar-chi_f (Jensen) = log 3.5; proper induced subgraphs of C7 are forests; multi-letter induced-subgraph covers give (n/k) vartheta(H) >= vartheta(G); the fractional-edge-cover polymatroid attaining bar-chi_f^{d-1} alpha is itself Ingleton-valid (C5^2<=5, C7^2<=10.5 -> rate 3.5). | `entropic`, `chain rule`, `chain-rule`, `non-shannon`, `non shannon`, `shannon inequality` (+7 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: produce an entropy/vector inequality not implied by Shannon + Zhang-Yeung + Ingleton on the relevant 4-variable marginal, and prove it yields a rate below 3.5. |
| 8 | Characteristic-p P_3 Slice Rank | Diagonal columns (j,j) of T_(1) form a Haemers matrix forcing flattening rank >= minrk_F(C7)=4 over every field; circulant min flattening rank (6,6,7); the obvious rho_min supports give 3.4530 / 3.4382 / 3.3594 and then drop to 3.0567 < 3.25884 (impossible on C7). | `characteristic-p`, `characteristic p`, `slice-rank`, `slice rank`, `sawin-tao`, `sawin tao` (+5 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a P_3-fitting tensor whose flattening rank/minrank is not forced by the diagonal Haemers matrix, or a non-circulant support escaping the Sawin-Tao nullcone obstruction. |
| 9 | Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle | Pure Parseval + volume + eigenvalue-magnitude bounds have exponential spare headroom: at e=1, Lambda_neg=+0.6726 (1.9594^d headroom) on C7 vs +0.6318 on tight C5; b=1 carries 98.8% at d=3 but scales only O(d) against 2.11^d Parseval mass; first-order E_1 >= d/cos(pi/7) is O(d) and vanishes against the bulk. | `hypercontractivity`, `hypercontractive`, `motzkin-straus`, `motzkin straus`, `t_rho`, `n(e)` (+6 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give a Fourier-analytic estimate that controls the exponentially many flat bulk modes (not only O(d) b=1 or eigenvalue-magnitude terms) and can move the rate below 2.11^d. |
| 10 | Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm | vartheta'=vartheta=vartheta^+ identically on C5, C7, C7bar, C7^2 (X_th is entrywise nonnegative -> Delsarte/Cohn-Elkies LP = vartheta); duals of DNN/PPT/CP fail tensor-closure; Cl_p,q embeds in matrix algebras; \|\|T\|\|_pi >= n via <T,I_n>=n, \|\|I_n\|\|_inj=1. | `schrijver`, `szegedy`, `vartheta'`, `vartheta^+`, `theta'`, `theta^+` (+12 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a non-self-dual cone or tensor norm that is tensor-closed and separates C7 from vartheta (not collapsing to Delsarte / vartheta' = vartheta). |
| 11 | Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d | Avoiding the 4 non-edge differences {2,3,4,5} costs degree 4 per pair: 3-var over F_7 is infeasible for D<=9 and first feasible at D=10 (Gamma_7(10/3)=7); 2-var D_2=4 gives Gamma_7(2)=6.156205. | `croot-lev-pach`, `croot lev pach`, `lev-pach`, `lev pach`, `polynomial slice-rank`, `polynomial slice rank` (+4 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give a fitting polynomial or slice-rank argument whose degree stays below the Croot-Lev-Pach/Tao threshold (D<10 in 3-var, or beating Gamma_7(2)=6.156205 in 2-var). |
| 12 | Low-Order (U^2) Cauchy-Schwarz Additive Energy | The sharpest L^4 Cauchy-Schwarz lower bound sum_{chi!=0}\|xhat\|^4 >= (3/7)^d < 1 is vacuous; E_add/\|I\|^3 decays 0.704 -> 0.494 -> 0.246, while a random set of size vartheta^d has E[E_{0,non-DC}]=1.0000 and 4.717^d expected edges; sum \|xhat\|^2 doubles while sum \|xhat\|^4 stalls (2.42 -> 2.56). | `additive energy`, `gowers`, `u^2`, `u^3`, `u^2-norm`, `u^3-norm` (+6 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give an additive-combinatorial inequality beyond U^3 / L^4 Cauchy-Schwarz that is non-vacuous at d>=4 and does not vanish against the flat random baseline. |
| 13 | Schatten-p Pinching & l_p-Bessel (p < 2) | Schatten-p pinching (p>=1) collapses inside TH(Gbar) via operator Jensen; ell_p-Bessel (p<2) fails Gates 1 and 2 on C5^2 and C7^2 (C5 b1^2=4.665<5, C7 b1^2=9.217<10); Z[rho] gives exact zero-drift arithmetic, not a new bound. | `schatten`, `pinching`, `l_p-bessel`, `lp-bessel`, `ell_p-bessel`, `operator jensen` (+5 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a p<2 Bessel/Schatten functional that passes C5 calibration and strong-product submultiplicativity (and does not fail as b1^2 < n). |
| 14 | Clique 3-Tensor Functor T_G^(3)(c) | For all c in R the 7x49 flattening rank is 7 and F_(1/3,1/3,1/3)=7.000000 (C5: 5.000000); it breaks C7/C7bar symmetry but off-diagonal edge entries cannot cancel the (i,i,i) diagonal across 3-tensor flattenings. | `clique 3-tensor`, `clique 3 tensor`, `t_g^(3)`, `t_g(3)`, `t_{iii}`, `t_iii` (+7 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give a 3-tensor functor whose off-diagonal entries cancel the (i,i,i) diagonal across flattenings and whose Strassen F is not pinned to n=7. |
| 15 | Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz | Every tested (p,q) with p>q minimizes at A=I_n (trivial C5=5, C7=7); adding off-diagonal entries only increases \|\|A\|\|_{p->q}; biorthogonal <u_i,v_i>=1 with \|\|u_i\|\| \|\|v_i\|\|<=1 forces u_i=v_i, locking identically to Lovasz vartheta. | `biorthogonal`, `asymmetric l_p`, `asymmetric lp`, `l_p -> l_q`, `lp -> lq`, `p > q` (+4 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit an asymmetric / biorthogonal functional that strictly beats the A=I_n minimum (not 7) and still satisfies strong-product submultiplicativity. |
| 16 | Fractional / Non-Commutative Haemers H_f^F | Exact 6-line submodularity proof + k=2 realization: H_f(C5)=5/2, H_f(C7)=7/2, H_f(C9)=9/2, H_f(C7bar)>=7/3 over every field, division ring and II_1 factor; locked at 3.5 > vartheta(C7). | `fractional haemers`, `non-commutative haemers`, `noncommutative haemers`, `haemers`, `submodular`, `polymatroid` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a rank/dimension measure outside submodular polymatroids (or prove a non-submodular fractional Haemers) that drops below 3.5 on C7. |
| 17 | Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias | L^{2q} Holder lower bound <= flat-random baseline for all q (q=inf: 0.999992x); single-mode vartheta_bias at gamma=0.68 has ratio 1.000000 (d=1,2,3) and at gamma=1.00 climbs 0.492 -> 0.692 -> 0.863 -> 1.000; a single kernel is blind to flat B_{>=1} spectra. | `l^{2q}`, `l^{2q} holder`, `l2q`, `codim-1`, `codim 1`, `bohr bias` (+9 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: go beyond a single kernel or a codim-1 Bohr restriction to control the flat B_{>=1} bulk modes uniformly in d. |
| 18 | Multi-Mode Bohr-Set Dichotomy | Blocked without an Inverse Theorem ruling out flat-spectrum independent sets at (vartheta-epsilon)^d: full-rank r=2 bias drops vartheta (3.244/dim at gamma=0.50, 3.181/dim at gamma=0.65); some record codes flatten (d=4 M=95 max\|xhat\|=0.2987, L4=0.6389) and b=1 mass drops 63.4% -> 24.2% (d=4..7); no quasi-random upper bound exists. | `multi-mode`, `multimode`, `full-rank`, `full rank`, `inverse theorem`, `bohr-set dichotomy` (+9 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: supply the missing global inverse / quasi-random theorem (or a mechanism that rules out flat-spectrum independent sets at (vartheta-epsilon)^d for all d). |
| 19 | 2^d-Cube Hole-Counting / Parity Defect | Asymptotically dead: at vartheta(C7)^d the covered fraction is (2*vartheta/7)^d = (0.947905)^d -> 0, so \|U\|/7^d -> 1; any Omega(7^{d-1}) defect bound cannot beat 3.5 (1-D parity proves alpha(C7^2)=10 via \|U\|>=9 only). | `2^d-cube`, `2^d cube`, `hole-counting`, `hole counting`, `parity defect`, `hole set` (+4 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give a parity / hole-defect bound that survives the covered-fraction collapse (2*vartheta/7)^d -> 0 and beats 3.5. |
| 20 | l_infinity & Degree-2 / Shor Optimal-Face Booleanity | l_infinity fails by d=3 (max x_0 climbs 0.6039 -> 0.7888 -> 1.0000); exact SDP on C7^2 gives 0.5932 at vartheta but 1.0000 at rho=3.26; degree-2 Shor lifts sum x_v^2 -> Tr(Y)=sum x_v (ratio 1.000); no degree-2 / Shor SDP or diag union E PSD kernel can certify Phi_d<1 (needs degree-4 / Lasserre-2). | `l_infinity`, `l-infinity`, `max x_0`, `max x0`, `shor`, `rlt` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: go beyond degree-2 moments (e.g. degree-4 / 3-point constraints) and certify Phi_d<1 for d>=4 without collapsing to the d<=3 LP/SDP relaxation. |
| 21 | Pure g-Parseval Water-Filling | Var(g) is exact and gives B_d ~ (2*7/vartheta)^d = 4.22^d; dropping x>=0 lets water-filling saturate high-b modes where w(chi) -> 0.198^d. It certifies C7^1 (Phi_1<=0.506041) then blows up: Phi_2<=1.5225, Phi_3<=8.3857, d->inf rate 6.2526 vs 2.1099. | `water-filling`, `water filling`, `g-parseval`, `g parseval`, `weighted parseval`, `weights w(chi)` (+5 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: keep physical positivity x>=0 inside a Parseval / water-filling bound so that high-b modes with w(chi) -> 0.198^d cannot absorb the budget. |
| 22 | Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage | Raw phase-frustration bounds fail because S_3,abs outgrows S_3,tot exponentially: on P_d(vartheta) Phi_d^(3) shrinks 0.250 -> 0.202 -> 0.169 (eff=0.289 at d=3), while the real d=7 code hits 100% of S_3 with eff=0.1003 (10x S3_abs surplus); zero-phase B_0-leakage decays as (5/7)^d -> 0 (8.8% at d=7); actual codes use 1.75-2.05% B_0 mass. | `s_3-efficiency`, `s_3 efficiency`, `s3 efficiency`, `phase coherence`, `phase-coherence`, `phase frustration` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: control the exponentially larger S_3,abs phase surplus (or the B_0 leakage on actual codes) rather than assuming naive 3-point efficiency transfers to d>=4. |
| 23 | Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices | Weyl's inequality (sum sigma_j >= 7k) plus exp107 (rank >= 3.5k) locks \|\|A\|\|_{S_p}^p/k >= 3.5 > vartheta(C7) for all p>0: C5 min 3.348 (p=0.20), C7 k=1 min 5.166 (p=0.35), C7 k=2 min 5.006 (p=0.50). | `quasi-norm`, `quasinorm`, `schatten-p`, `schatten p`, `non-convex schatten`, `weyl's inequality` (+5 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: beat the Weyl+rank lower bound 3.5 (not just the C7 k=1 value 5.166) with a p in (0,1) fitting-matrix functional that stays strongly multiplicative. |
| 24 | Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors | Conic Bessel I-P_I in Pos(K) requires split faces (-> bar-chi_f); Peirce order sum e_i <= e requires symmetric self-dual cones (Koecher-Vinberg -> vartheta); idempotence of M forces 0-1 scalar functors (no signed cancellation); L_{3,p} Bessel ratio = 50.25 >> 1; only Clique3 (F=7.000) and P3 (F=6.349 / 6.366) exist. | `cone-bessel`, `cone bessel`, `biorthogonal cone`, `l_{3,p}`, `koecher-vinberg`, `koecher vinberg` (+7 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a non-scalar / Peirce-order-breaking cone or tensor functor that cancels signs and escapes the Clique3/P3 classification (F<7 on C7 with strong-product multiplicativity). |
| 25 | Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero | Base RLT-2 certifies Phi_1<=0.6039, Phi_2<=0.7677 (exact Q(s) dual), Phi_3<=0.9782; +C x C gives 0.5060, 0.6711, 0.9394; +edge=0 is infeasible for d=1,2,3; all three saturate at 1.000000 for d>=4 (d>=3 on rho=3.30). Certifying Phi_d<1 at d>=4 provably requires degree >= 3/4 moments. | `rlt-2`, `rlt2`, `rlt`, `shor`, `degree-2 moment`, `degree 2 moment` (+7 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: go beyond degree-2 RLT/Shor moments (which saturate at 1.0 for d>=4) by exhibiting genuine degree-3/4 moment constraints or a non-SDP bound. |
| 26 | UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts | F_I <= I_{D_2} can never beat vartheta(C7)^d: by the Schur product theorem G^{circ 2} is itself an orthonormal representation (G_edge=0.555 -> 0.308); uniform lambda_max(F_x)=0.7659^d -> 0; at d=4 every 2-point cut (cliques, triangles, odd holes, subcube-alpha) is slack (pseudo-moment fiber sums (1.513,4.472,17.307)c vs (3,10,33)c); Phi_4=Phi_5=Phi_6=1.000000; needs true 3-point PSD moments M^(0)_{vw} >= 0. | `frame superoperator`, `uor`, `degree-4 frame`, `sym^2`, `svec`, `triangle cut` (+9 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: move beyond 2-point cuts / degree-4 frame bounds to genuine 3-point PSD moments M^(0)_{vw} >= 0 (or a non-SDP mechanism). |
| 27 | Fixed-Level Terwilliger / Lasserre-k Hierarchy | Asymptotic fixed-level kill: conditioning on k-1 vertices deletes at most (k-1)3^d of the 7^d vertices; vertex-transitivity gives vartheta(Nbar(0)) >= (1-(3/7)^d)vartheta(C7)^d, so vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) -> 1 and lim_d vartheta_k^{1/d}=vartheta(C7)=3.317667. Finite-d ratios climb 0.9043 -> 0.9321 -> 0.9620 -> 1.0000; (E^d) alone equals vartheta^d. | `fixed-level`, `fixed level`, `terwilliger`, `lasserre`, `lasserre-k`, `lasserre k` (+9 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: escape fixed-level O(1)-vertex conditioning (the level k must grow with d, or use a genuinely non-hierarchical mechanism) and show liminf < vartheta(C7). |
| 28 | C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros | Bukh-Cox multiplicativity of H_f^F forces minrk_F(C7^2)>=12.25 -> >=13 over every field, killing rank-11 / catalytic Haemers (>=3.5); P_x is trivially separable for x>=0 while I-P_I is bound-entangled already on C5^2 (Pentagon UPB); signed tropical rank of I_4 <=3 (fails Gate 1); real-rooted Z(C7^2,x) gives only Turan-type lower bounds. | `catalytic haemers`, `catalytic`, `rank-11`, `rank 11`, `upb`, `separability` (+13 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: give a rank / catalytic / separability / tropical certificate that does not obey Bukh-Cox multiplicativity (minrank < 13 on C7^2) or convert real-rootedness into an upper bound on alpha. |

## Auto-rejected families checklist (5)

Family strings are exactly those in `checks/exclusion_buckets.json` (`auto_rejected_families`).

| ID | Auto-rejected family | Closure / obstruction | Key detection signatures | Required burden: name the closed assumption broken |
|---|---|---|---|---|
| F1 | any fixed-level Lasserre/Terwilliger SDP | Fixed-level kill: conditioning on k-1=O(1) vertices deletes at most (k-1)3^d of 7^d; vertex-transitivity gives vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) -> 1, so lim_d vartheta_k^{1/d}=vartheta(C7)=3.317667 for every fixed k (map Bucket 27; finite-d ratios 0.9043 -> 1.0000). | `fixed-level lasserre`, `fixed level lasserre`, `fixed-level terwilliger`, `fixed level terwilliger`, `lasserre/terwilliger`, `terwilliger sdp` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: explain how the method escapes fixed-level O(1)-vertex conditioning (e.g. level growing with d or non-hierarchical), not merely a larger constant k. |
| F2 | any l2/Hilbert norm | All contractive l2 projections are Hermitian -> vartheta; Bombieri norm = Frobenius on Sym^d; vartheta_alpha >= vartheta; non-symmetric \|\|M\|\|_2 and numerical radius symmetrize via (M+M^dagger)/2 back to vartheta (map Buckets 3, 13, 15, 17, 24). | `l2 norm`, `l2-norm`, `l_2 norm`, `hilbert norm`, `hilbert-space norm`, `hilbert space norm` (+11 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a non-Hermitian / non-l2 ingredient that avoids symmetrization to vartheta (not merely a reparametrization of an orthonormal representation). |
| F3 | any field/submodular Haemers rank | H_f^F(C7)=7/2 over every field / characteristic / division ring / II_1 factor; exact submodularity proof + k=2 realization; Bukh-Cox multiplicativity; locked at 3.5 > vartheta(C7) (map Buckets 2, 16, 28). | `field haemers`, `submodular haemers`, `fractional haemers`, `haemers rank`, `submodular rank`, `submodular dimension` (+11 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a rank / dimension that is not a field or submodular polymatroid rank and prove it drops below 3.5 on C7 while remaining multiplicative. |
| F4 | any degree-2 RLT/Shor LP | Degree-2 Shor lifts sum x_v^2 -> Tr(Y)=sum x_v (ratio 1.000); no degree-2 moment LP (even all RLT-2 + PSD + exact edge=0) can certify Phi_d<1 for d>=4: base RLT-2, +C x C and +edge=0 all saturate at 1.000000 (map Buckets 20, 25). | `degree-2 rlt`, `degree 2 rlt`, `rlt-2`, `rlt2`, `degree-2 shor`, `degree 2 shor` (+9 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: add genuine degree-3/4 moments or a non-SDP bound; a reweighted degree-2 RLT/Shor LP still saturates at 1.0 for d>=4. |
| F5 | any scalar 3-tensor functor | Only two non-trivial scalar 3-tensor functors exist: Clique3 (h2,h2,h2) gives F=7.000; P3 (h2,h2,h3) gives F=6.349 on C7 / 6.366 on C7bar; idempotence forces 0-1 scalar functors (no signed cancellation); off-diagonal edge entries cannot cancel the (i,i,i) diagonal; \|\|T\|\|_pi >= n (map Buckets 8, 14, 24). | `scalar 3-tensor`, `scalar three-tensor`, `3-tensor functor`, `three-tensor functor`, `strong-product 3-tensor`, `strong product 3-tensor` (+8 more core; full list in `bucket_audit.py`) | Name the closed assumption broken: exhibit a non-scalar 3-tensor functor (or a signed/phase cancellation of the (i,i,i) diagonal) that is strong-product multiplicative and yields F<7 on C7. |
