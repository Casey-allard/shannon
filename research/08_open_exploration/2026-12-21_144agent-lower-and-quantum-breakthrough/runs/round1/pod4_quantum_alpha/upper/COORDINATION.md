# Pod 4 Upper (12 seats) — coordination note

Tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod4`; shared task `task-25`.
Lead: `lq-pod4-upper`. 11 direct workers: `lq-p4u-w01` … `lq-p4u-w11`.
Lead himself is the 12th seat. No further spawning by workers.

## Mission

Prove `alpha*(C7 ⊠²) ≤ 10` or produce a rigorous falsifier/obstruction.
Two contracted thrusts:

1. **Symmetry-reduced degree-4 NPA with explicit `2×2` clique localizers**
   (CLARABEL primal/dual, exact dual-eigenvalue + primal/dual residual receipt;
   **zero SCS-only claims**).
2. **Repair/prove the Gap Lemma** `sum_Q d(Q) ≥ 9` using operator inequalities
   valid for indefinite `R_Q`.

If no proof: record a precise partial bound, the numerical gap, and exactly
what would be needed. Do not re-propose closed upper-bound buckets (1–37).

## Hard rules

- **Write only** inside your own directory
  `runs/round1/pod4_quantum_alpha/upper/agents/<your-name>/`.
  Never modify any other path. No git operations.
- **Do not read** `runs/round1/pod4_quantum_alpha/lower/` or any other pod's
  Round-1 output. Upper-half workers may read other **upper** workers' outputs
  inside `.../upper/agents/` and the lead's `.../upper/` files.
- Read-only sources allowed: the new campaign's `COMMON_BRIEF.md`, `TARGETS.md`,
  `WITNESS_FORMAT.md`, `checks/README.md`; the full
  `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
  (Buckets 1–37); and the old campaign
  `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/`
  (README, notes, checks). No `ShannonC7/`, `papers/`, `RESULTS.md`, etc.
- Python exactly:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
  (add `PYTHONDONTWRITEBYTECODE=1`, `OPENBLAS_NUM_THREADS=1`,
  `OMP_NUM_THREADS=1`). No package installation. No GPU/wick. No OR-Tools.
  `cvxpy`, `clarabel 0.11.1`, `scs 3.4.0`, `numpy 2.5.4` installed.
  CLARABEL is required for any certificate; SCS is diagnostic only.
- No `__pycache__`/`.pyc`; keep temp files inside your own directory or `/tmp`.
- A claim needs a runnable script + captured output (or a written proof with an
  independently checkable numeric/algebraic witness). Prose alone is discarded.
- Write artifacts continuously. Do not stop on a numerical failure; record the
  status honestly and pursue the next formulation.

## Baseline state (commit bf58fc3d; old campaign `2026-12-20_alpha-star-c7-sq-close`)

Protocol (unrestricted ensemble / CLMW form): finite-dimensional PSD `H`,
`A_i^u ⪰ 0` for messages `i∈[m]`, sites `u∈V(C7⊠²)=Z7²`, with
`sum_u A_i^u = H` for all `i`, `Tr H = 1`, and
`A_i^u A_j^v = 0` whenever `i≠j` and `u≃v` (equal or adjacent in `C7⊠²`).
`alpha*(C7⊠²) ∈ {10,11}`; `m=10` is classically attained (Hales).

Degree-3 baseline SDP: moment functional `tau = Tr/d`, `tau(1)=1`;
parameters `p=tau(A_a)`, `M2: a_d,b_d` (10+10 orbit values), third moments
`T3` (371 real values) = **392 slots** (389 free after 3 closed-orbit b
zeros); 10 Hermitian localizing PSD blocks for `L_{a0}[b,c]=tau(A_b A_{a0} A_c)`
`(a0=(0,0))` with orders `21,10,6,3,12,6,12,6,24,12`, plus degree-2 blocks of
orders 50 and 49; `build_sum_constraints` 50 rows rank 24. Exact group
`S_m × Aut(C7²)` with `Aut = (D14×D14)⋊S2`; stabilizer `D4` has vertex
irreps `(A1,A2,B1,B2,E)` with multiplicities `(10,3,6,6,12)`. Legacy notes:
`notes/npa2_sdp.md`, `notes/gap_lemma.md` in the old campaign.
Results: m=10 feasible; m=11 CLARABEL `NumericalError`; SCS fixed
`p=0.0005` gives a positive-p near-feasible pseudo-moment (min eig
`-1.92e-9`); **not** a certificate or a code. Degree-3 clique localizers
(`B=A_i(Q)=sum_{u in Q} A_i^u`, `H-B`) are structurally redundant. A genuinely
new clique test needs degree-4 moments.

Gap Lemma state: `Q_{a,b}` = `n²` maximal `2×2` cliques; `A_i(Q)=sum_{u∈Q} A_i^u`,
`V_Q=sum_i A_i(Q)`, `R_Q=H-V_Q`, `d(Q)=Tr R_Q`;
`D := sum_Q d(Q) = n² - 4m`; target `D≥9` ⟺ `m≤(n²-9)/4`. Beigi/θ gives only
`D≥5`; `D≡1 mod 4`, so the whole gap is excluding `D=5` for `n≥7` (n=5 has
D=5 via Hales; Hales D=9 at n=7,9). Proved: `d(Q)≥0`,
`psi(Q):=||H^{1/2}-V_Q^{1/2}||_2² ≤ d(Q)` (valid for indefinite `R_Q`),
`Tr(R_Q)_+≤1`, `Tr(R_Q)_-≤1-d(Q)`. Refuted: `||R_Q||_1 ≤ 2 d(Q)`
(local witness ratio 16.97). Open: W1 `sum_Q d(Q)≥9`, W2 `sum_Q psi(Q)≥9`.
Scalar/fractional clique relaxation allows `m=12,D=1`; uniform-H general POVM
does not reduce to projective `alpha_q`. `alpha_q(C_n²)=floor(n(n-1)/4)` is
known/projective; the general-POVM uniform-H gap is open.

## Shared deliverable format (each worker directory)

`submission.json` following the campaign template, plus `README.md`,
runnable scripts, captured `outputs/*.json` (and `outputs/*.txt` logs as
useful). `submission.json` fields at minimum: `agent`, `pod`
(`"pod4_upper"`), `seat` (1..11), `claim`, `status` (one of
`proved (Lean)`, `proved (written proof)`, `computer-assisted (exact arithmetic)`,
`numerical`, `refuted`, `conjecture`, `killed`), `scripts`, `outputs`, `files`,
`falsifier`, `closed_bucket_check`, `evidence`, `verified_by`.
For any SDP certificate record: exact matrix/block/equality construction,
CLARABEL status, primal and dual objective, primal/dual residual, minimum
eigenvalues of all PSD blocks, dual minimum eigenvalue margin, verification
script. State plainly whether it is a certificate or only numerical.

## Seat assignments (distinct tasks)

| seat | dir | task |
|---:|---|---|
| 1 | `agents/lq-p4u-w01` | Degree-4 NPA exact formulation + orbit/block reduction counts for m=3, m=10, m=11; cost/structure report. |
| 2 | `agents/lq-p4u-w02` | Implement & run symmetry-reduced degree-4 NPA SDP with CLARABEL (m=10 calibration, m=11 max-p / fixed-p); save primal/dual data. |
| 3 | `agents/lq-p4u-w03` | Independent verification of degree-4 reduction + reconstructed full moments + PSD/equality/dual receipts; separate code path. |
| 4 | `agents/lq-p4u-w04` | CLARABEL dual extraction and exact dual-eigenvalue receipt; dual feasibility/residual/margins; exact-rational/interval certificate attempt. |
| 5 | `agents/lq-p4u-w05` | Numerical conditioning / phase-I / bisection at m=11; scaled variables, fixed-p feasibility, max-p; honest gap. |
| 6 | `agents/lq-p4u-w06` | Explicit `2×2` clique localizers at degree 4: exact new constraints, reduced blocks, minimal clique-localizer SDP, redundancy audit. |
| 7 | `agents/lq-p4u-w07` | Gap Lemma operator inequalities valid for indefinite `R_Q`; prove new local/global lemmas or provide explicit counterexamples. |
| 8 | `agents/lq-p4u-w08` | Falsifier / obstruction search: extract or rule out an actual m=11 operator/POVM tuple or global D=5 protocol; independent restricted-family search. |
| 9 | `agents/lq-p4u-w09` | Prior-art + independent baseline audit: re-derive degree-3 counts/blocks from scratch, literature on NPA degree 4 / `alpha*` / Gap Lemma, exact provenance. |
| 10 | `agents/lq-p4u-w10` | Alternative upper-bound certificates beyond θ: clique/Lovász/quantum LP/SOS/Delsarte routes; derive what a degree-4 dual certificate must contain. |
| 11 | `agents/lq-p4u-w11` | Upper-half reproducibility + certificate red team: generic CLARABEL receipt checker, run on all artifacts, list any SCS-only/overclaim, final evidence ledger. |
| 12 | lead `..` | Integration, independent checks, report `ROUPER_REPORT.md/json`, `ROSTER.json`. |

Workers should keep their own artifacts self-contained and return a concise
final message (status, key numbers, exact paths). The lead reruns the final
verification scripts before writing the half report.
