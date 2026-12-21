# qd-p4-w12 — Schrijver θ′ at Lasserre level 2 on C7^⊠3 (343 vertices)

**Agent:** `qd-pod4/qd-p4-w12` (Pod 4 upper frontiers)
**Status:** `partial (honest)` — exact level-1 result verified; Las_2^+ C7^2 reproduction verified; C7^3 Las_2^+ run was **interrupted by a harness restart at ADMM iteration 100** (no self-produced C7^3 certificate). The C7^3 Las_2^+ value quoted below is the **prior certified Stage-41 value**, extracted read-only with SHA-256 provenance, not a new independent solve.
**Corridor:** unchanged; no asymptotic claim; Bucket-27 kill applies.

---

## 1. Assignment and mechanism

Implement Schrijver's entrywise-nonnegative θ′ at Lasserre level 2 on `C7^⊠3` (`N=343`), exploiting translation `Z7^3` and the full automorphism group, compare to `θ(C7)^3`, level-1 `θ′`, Bucket-27 `θ_3`, and `α=33`.

Two levels are reported:

1. **Level 1 (exact, proved here).**
   `θ'(G)=max{<J,X>: Tr X=1, X⪰0, X≥0 entrywise, X_{ij}=0 for edges ij}`.
   The C7 optimum is the circulant `X1=circ(1/7,0,f2,f3,f3,f2,0)` with
   `f2=0.11456253`, `f3=0.05098512` (tiny LP, HiGHS, `out/level1_check.json`), satisfying
   `X1≥0`, zero on edges, Fourier eigenvalues `{0.47395246,0,0,0.26302377,0.26302377,0,0}≥0`,
   `<J,X1>=θ(C7)=3.3176672073940954`.
   The strong-product tensor `X1^{⊗3}` is entrywise nonnegative, PSD, zero on every edge of
   `C7^⊠3`, and has value `θ(C7)^3=36.51728326918374`; since `θ'(G)≤θ(G)` and
   `θ(G⊠H)≤θ(G)θ(H)` with equality `θ(C7^⊠d)=θ(C7)^d`, this proves
   **`θ'(C7^⊠3) = θ(C7)^3 = 36.51728326918374` exactly.**

2. **Level 2 / θ′ (nonnegative Lasserre level 2, `Las_2^+`).**
   This is the symmetric nonnegativity-strengthened level-2 relaxation: Lasserre level-2
   moment constraints on `C7^⊠n` with all higher moments (`y_{3}, y_{4}`) constrained nonnegative
   (`signed=False` mode of the Stage-41 engine). For `n=3` the symmetry reduction is:
   `N=343`, `159` states (`k1=1, k2=16, k3=406, k4=22248`, `22,671` orbit variables),
   exact lossless B3/stabilizer Artin–Wedderburn split into **60 blocks, max dimension 159**,
   full translation orbit compression (`pair_rep_orbs=665` vs `12,720` upper-triangle states).
   (Note: the brief's "D7 wr S3 order 2058" equals `|Z7^3 ⋊ S3|`; the full wreath product has
   order `|D7|^3·6 = 14^3·6 = 16464 = 343·48`, with stabilizer `B3={±1}^3⋊S3` of order 48.)

3. **3-point nonnegativity-strengthened `S3`-3pt (Lasserre-1.5) values (prior, read-only).**
   Stage-32 receipts (`out/comparison.json`) record the `B3`-block-diagonalized `S3`-3-point SDP
   with `p3≥0` and Boole–Fréchet constraints:
   `C7^3: L0+G = 35.12751009`, `L0+G+BF = 35.12750861`, `L0+L0bar+BF = 35.12730932`;
   removing `p3≥0` gives `35.243830`. Stage-32 audit reproduced `35.12750681 / 35.12730684`.
   The Bucket-27 map quotes `θ_3(C7^3)=35.127881` (close, slightly different variant/rounding;
   recorded as quoted, not re-derived).

---

## 2. Key numbers (upper bounds on `α(C7^⊠3)=33`)

| Bound | Value | Root | Ratio to `θ^3=36.517283269` | Source/status |
|---|---:|---:|---:|---|
| `α(C7^⊠3)` (known exact) | 33 | 3.20753433 | 0.903682 | prior ground truth |
| **`Las_2^+` (nonnegative level 2)** | **34.029026734** (LB_strict `33.968681306`; UB_l1 `34.029677282`) | 3.24053345 | 0.93186085 | **prior Stage-41 certified** (`m1_wp1_1_c7_results.json`, sha256 `ff6cdf82…`), not re-certified here |
| `S3`-3pt θ′ (`L0+L0bar+BF`, p3≥0) | 35.12730932 | 3.27502758 | 0.96193655 | prior Stage-32 receipt (audit `35.12730684`) |
| Bucket-27 `θ_3(C7^3)` | 35.127881 | 3.27504644 | 0.96195220 | map value (read-only reference) |
| **level-1 `θ'(C7^3)=θ(C7)^3`** | **36.517283269** | 3.31766721 | 1.0 | **proved here** + LP check (`f2,f3≥0`) |
| `θ(C7)^3` (brief prints `36.517666`, a typo: exact is `36.5172832692`, diff `3.8273e-4`) | 36.517283269 | 3.31766721 | 1.0 | exact formula `(7cos(π/7)/(1+cos(π/7)))^3` |

Gaps: `θ^3 − θ_3 = 1.389402269`; `θ^3 − S3-3pt = 1.389973949`;
`S3-3pt − Las_2^+ = 1.098282586`; `Las_2^+ − 33 = 1.029026734`.

### Submultiplicativity check
`Las_2^+(C7^2)` from our re-run: `UB_trace = 10.010863274` (LB_strict `10.001784583`, raw `P=10.013304282`, `D=10.010861740`, `min_eig_lb=6.087e-09`, 1500 iters, 39–61 s; prior Stage-41 ref `10.010978898`).
Product `Las_2^+(C7^2)·θ(C7) = 33.213096402`, whereas `Las_2^+(C7^3) = 34.029026734`:
**no submultiplicative gap**; the gap is `+0.815930332` and the step ratio is `3.399170759 > θ(C7)`.
This is consistent with Stage-41's proved **supermultiplicativity** of `Las_2^+` (`ℓ_{m+n} ≥ ℓ_m ℓ_n`).
Also `34.029026734 / 10.0085966 = 3.400 > θ(C7)` using Stage-39/41's CLARABEL `C7^2` value.
Hence the finite-d `Las_2^+` ceiling does **not** propagate to an asymptotic bound; the fixed-level
hierarchy collapses back to `θ(C7)^d` (Bucket 27; Stage-41 Cor. A41-4: `L_∞^+ ≥ 114.63^{1/4}=3.2721 > C23`).

---

## 3. What this seat actually produced vs. inherited

**Self-run captured outputs**
- `theta_prime_level1_check.py` → `out/level1_check.json`, `out/level1_check.log`:
  level-1 LP, `θ'(C7^3)=36.517283269183665`, `|diff|=7.8e-14`.
- `run_las2_c7_2_only.py` → `out/las2_n2_results.json`, `out/las2_n2.log`:
  full `Las_2^+(C7^2)` re-run with Certified Cholesky dual/primal certificates
  (`UB_trace=10.010863274`, `LB_strict=10.001784583`).
- `run_las2_c7_3.py` → `out/las2_run.log` (partial): `C7^3` positive-mode ADMM
  reached iteration 100: `P=34.23500`, `D=33.85262`, `r_p=1.22e-3`, `r_d=2.79e-3`
  (177 s), then the **harness restart killed the job** (the log is truncated at it=100;
  no polish, no certified bound). These raw values are **not valid bounds**.
- `compare_bounds.py` → `out/comparison.json`, `out/comparison.log`:
  read-only extraction of prior Stage-32/41 receipts with SHA-256 and ratio table.

**Inherited (read-only, not re-certified here)**
- `prior_engine/m1_c7_fft_wedderburn_engine.py`, `m1_cert_utils.py`,
  `m1_g27_tucker_engine.py` copied verbatim from Stage 41 (hashes in `prior_engine/SHA256SUMS.txt`;
  only one dead import line `t1_strike1a_g27_exact_and_alln` was removed from the copy).
- C7^3 `Las_2^+` numbers (`34.029026734` UB, `33.968681306` LB) are from
  `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_1_c7_results.json`
  (sha256 `ff6cdf82cf3729fbec548caf161a28d5f61900d9fa11289e6fcd0a3c3c8f5fa1`).
- 3-point values are from Stage-32 `s32_3_receipts.json`
  (sha256 `b1e2d7575541db7d9b496f66013ca9c13b6340e2316c70adf1338a50d53c3f75`).

No files outside this seat directory were written; no `__pycache__`/`.pyc` left.

---

## 4. Closed-bucket screening / asymptotic status

- **Bucket 10 (Schrijver θ′, Szegedy θ⁺):** `θ'=θ` on `C7`, `C7^2`; here level-1 extends this
  exactly to `C7^3` (`θ'=θ^3`). No new spectral point.
- **Bucket 27 (fixed-level Terwilliger / Lasserre kill):** applies. Any fixed level has
  `θ_k(C7^⊠d)/θ(C7)^d → 1` as `d→∞`; a finite-d drop (`34.029<36.517`) is **not** asymptotic.
- **Buckets 25–26 (degree-2/3 point cuts) and Stage-41 fixed-level-2 retirement:**
  `Las_2^+` is supermultiplicative and its `d=4` root already exceeds the certified `C23`
  lower bound; it cannot move the corridor. Breaking this requires genuinely growing-degree
  (`deg=c·n`) non-univariate SOS or a non-SDP asymptotic spectrum point, not a fixed-level θ′.
- **Assumption broken by the mechanism tried:** fixed-level entrywise-nonnegativity alone
  (Schrijver strengthening) does **not** break the hierarchy; it only changes finite-d constants.
  No closed mechanism is reintroduced as an asymptotic claim.

---

## 5. Reproduction

```bash
cd runs/round1/pod4_upper_frontiers/agents/qd-p4-w12
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error theta_prime_level1_check.py
$PY -B -W error run_las2_c7_2_only.py          # ~40-65 s, certified output
$PY -B -W error run_las2_c7_3.py               # ~25-30 min for 900 ADMM iters + polish (not completed here)
$PY -B -W error compare_bounds.py
```

## 6. Limitations / blockers

1. The `C7^3` `Las_2^+` self-run did not finish: harness restart at ADMM it=100; no checkpoint
   was saved by the engine. Its numbers are therefore prior-reference, not freshly certified.
2. `S3`-3pt nonnegativity-strengthened SDP (35.1273) was **not** re-implemented from scratch in
   this seat; values are quoted from Stage-32 receipts with hashes.
3. The brief's `θ(C7)^3=36.517666` is `3.8273e-4` above the exact `36.5172832692`; the exact
   formula is used here.
4. Single-solver (ADMM/certified Cholesky) for `Las_2^+`; no independent CLARABEL cross-check
   of the `C7^3` level-2 SDP was performed in this seat (prior audits are the only cross-check).
5. No `C5` calibration run was performed here; the level-1 theorem is graph-general and the
   `n=2` reproduction is the only fresh numerical calibration.
