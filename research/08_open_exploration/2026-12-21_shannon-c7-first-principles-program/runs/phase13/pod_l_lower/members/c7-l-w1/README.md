# c7-l-w1 — Phase 13: exact alpha upper proofs for m=4 quotient graphs

**Task task-109, Pod L.** Target: prove exact `alpha(Q_H)` upper bounds for
`H=(1,1,1,3)` (deg78) and `H=(1,1,1,2)` (deg72), **without** assuming
`alpha(C7^4)=108`. All results finite; no Theta(C7) claim.

## Results

All four tested reps have **no independent set of size 16**:

| H rep | degree | allowed free (fix x0=1) | induced edges | HiGHS status | time | nodes | consequence |
|---|---:|---:|---:|---|---:|---:|---|
| (1,1,1,3) | 78 | 264 | 8640 | **HighsModelStatus.kInfeasible** | 148.4 s | 5629 | **alpha=15 exact** (15-set verified) |
| (1,1,1,2) | 72 | 270 | 8280 | **HighsModelStatus.kInfeasible** | 244.9 s | 26301 | **alpha=15 exact** (15-set verified) |
| (1,1,2,2) | 76 | 266 | 8434 | **HighsModelStatus.kInfeasible** | 85.2 s | 4649 | alpha<=15 (lower14 -> {14,15}) |
| (0,1,1,2) | 68 | 274 | 8094 | **HighsModelStatus.kInfeasible** | 149.0 s | 32594 | alpha<=15 (lower14 -> {14,15}) |

### Method (valid, no alpha(C7^4) assumption)

For `Q_H=Cay(F7^3,S_H)` (343 vertices) build the **no-16 feasibility MILP**
(`scripts/alpha16_infeas.py`):

* By vertex-transitivity (translations of F7^3), WLOG `x_0=1`; variables are
  the free non-neighbours of 0 (`degree` d => `343-1-d` variables = 264/270/266/274).
* Edge constraints `x_u+x_v<=1` for all induced edges among free vertices.
* Cardinality `sum(free x_i) >= 15` (would give total size >=16).
* Objective 0; HiGHS direct, 8 threads, presolve/symmetry on, time limit300 s.

All four returned genuine **`HighsModelStatus.kInfeasible`** (`has_x=False`,
primal=dual=0) — no 16-set exists. No optimal-objective timeout was misread as
a proof.

### Lower witnesses

Verified 15-point independent sets exist for `(1,1,1,3)` and `(1,1,1,2)`
(Phase-12 w4 witnesses re-verified in our explicit F7^3 coordinates:
`outputs/witness15_1113.json`, `outputs/witness15_1112.json`; ILS 15-sets
from phase12). Combined with the no-16 certificates:
**alpha((1,1,1,3))=15 and alpha((1,1,1,2))=15 exactly.**

`(1,1,2,2)` and `(0,1,1,2)` have verified14-sets (phase12); our no-16 proof
closes the upper to `alpha<=15` (exact 14 vs15 remains open from our side).

Flat 343-variable maximization MILPs (`scripts/alpha_exact_phase13.py`) were
also tried; both hit HiGHS kTimeLimit without closing the bound
(`outputs/log_1113_flat125s.txt`, `outputs/log_1112_flat40s.txt`). The
fixed-0 feasibility model above was decisive.

## Files

* `scripts/alpha16_infeas.py` (decisive model), `alpha_exact_phase13.py`
  (flat variant, timed out).
* `outputs/infeas_1113.txt`, `infeas_1112.txt`, `infeas_1122.txt`,
  `infeas_0112.txt` (full HiGHS logs).
* `outputs/no16_1113.json`, `no16_1112.json`, `no16_1122.json`,
  `no16_0112.json` (status kInfeasible records).
* `outputs/witness15_1113.json`, `witness15_1112.json` (verified 15-sets in
  our F7^3 coordinates).
* No binaries/scratch/pycache; all processes stopped.

## Scope

Exact finite values are `alpha(Q_H)=15` for H=(1,1,1,3),(1,1,1,2). These are
finite 343-vertex facts; `Theta(Q_H)=theta(Q_H)` and `Theta(C7)` remain open.
