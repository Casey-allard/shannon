# p2-w15 — hybrid envelope obstruction table (Pod 2, subteam `hybrid_envelope`, tree `c5f2cc0dd3e255de`)

## What this artifact contains

- `script.py` — deterministic, self-contained run (<15 s) that computes the exact
  obstruction ledger for all nine Species-2 gate graphs and searches hybrid
  formulas over the classical bounds.
- `output.json` — exact captured output (`script.py > output.json`).
- `candidates/` — five candidate/kill directories.  Three pass the current v5
  shared gate (`P2-W15-THETA-RATIO-T004`, `P2-W15-CHIBARF-RATIO-T016`,
  `P2-W15-THETA-REFLECT-T097`); two are retained as kill records
  (`P2-W15-THETA-REFLECT-T090`, `P2-W15-CHIF-CHIBARF-GEO-T025`).
- Each candidate directory has `manifest.json`, self-contained `evaluate.py`,
  captured `output.json`, and `gate_result.json` from
  `checks/verify_candidate.py`.

Status: **numerical / computer-assisted exact audit**.  The alpha, omega,
fractional-cover and small integral Haemers values are exact; theta-family
values are cross-checked by CLARABEL SDPs against exact trig/circulant
identities.  No new closed bucket is broken; no globally valid hybrid upper
bound was found.

## 1. Exact gate-graph data

All nine graphs are vertex-transitive (certified in `script.py` by explicit
circulant-shift permutations generating a transitive group), so
`chi_f = n/alpha`, `chi_bar_f = n/omega`, and
`theta(Gbar) = n/theta(G)`.  The theta reference values are
`theta(C7) = 7 cos(pi/7)/(1 + cos(pi/7)) = 3.3176672073940954...`,
`theta(Cbar7) = 1 + sec(pi/7) = 2.1099162641747424...`.

| graph | n | deg | alpha | omega | chi_f | chi_bar_f | theta | theta(Gbar) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Kbar_2 | 2 | 0 | 2 | 1 | 1 | 2 | 2 | 1 |
| Kbar_3 | 3 | 0 | 3 | 1 | 1 | 3 | 3 | 1 |
| Kbar_4 | 4 | 0 | 4 | 1 | 1 | 4 | 4 | 1 |
| C5 | 5 | 2 | 2 | 2 | 5/2 | 5/2 | sqrt(5)=2.2360679775 | sqrt(5) |
| C7 | 7 | 2 | 3 | 2 | 7/3 | 7/2 | 3.3176672074 | 2.1099162642 |
| Cbar7 | 7 | 4 | 2 | 3 | 7/2 | 7/3 | 2.1099162642 | 3.3176672074 |
| C5_sq | 25 | 8 | 5 | 4 | 5 | 25/4 | 5 | 5 |
| C7_sq | 49 | 8 | 10 | 4 | 49/10 | 49/4 | 11.0069156990 | 4.4517466420 |
| C7_x_Cbar7 | 49 | 14 | 7 | 6 | 7 | 49/6 | 7 | 7 |

`alpha(C7_sq)=10`, `alpha(C7_x_Cbar7)=7`, `omega(C7_sq)=4`,
`omega(C7_x_Cbar7)=6` were independently checked by exact HiGHS MILP witnesses
and by the small-graph branch-and-bound routines in `shared/graphlib.py`.

Schrijver `theta'` and Szegedy `theta+` were solved directly as SDPs on all
nine graphs; on every graph they agree with `theta` within `5e-6` (observed
deviation `< 3e-8`), so their representative values are recorded at the exact
theta reference and the raw SDP values/residuals are in `output.json`.

The Hoffman ratio `n(-lambda_min)/(lambda_max-lambda_min)` is `0/0` on the
three edgeless `Kbar_m` graphs.  For gate screening we use the natural
extension `Kbar_m -> m`; the table flags this.  On the other graphs:
Hoffman(C5)=sqrt(5), Hoffman(C7)=theta(C7),
Hoffman(Cbar7)=2.5178339332, Hoffman(C5_sq)=6.5737865167,
Hoffman(C7_sq)=14.6315606023, Hoffman(C7_x_Cbar7)=12.9131386325.
It fails submultiplicativity on all three products.

Fractional Haemers equals the fractional clique-cover row on all nine gate
graphs (5/2 at C5, 7/2 at C7, 7/3 at Cbar7), with product values
25/4, 49/4, 49/6.  Integral Haemers is exact for the small graphs by
`ceil(H_f) <= H <= clique_cover`: `H(Kbar_m)=m`, `H(C5)=3`, `H(C7)=4`,
`H(Cbar7)=3`; product rows are recorded as certified lower bounds
`ceil(H_f)` (7, 13, 9), enough to kill the row at C7.

## 2. Obstruction table for the classical single bounds

Margins are signed: positive means the inequality passes; for strict gate
inequalities `C7 < vartheta(C7)` and `Cbar7 > vartheta(Cbar7)` the gate now
requires a margin `> 1e-9`.  `sub5`, `sub7`, `subx` are
`phi(C5)^2 - phi(C5_sq)`, `phi(C7)^2 - phi(C7_sq)` and
`phi(C7)phi(Cbar7) - phi(C7_x_Cbar7)`; `dual` is
`phi(C7)phi(Cbar7)-7`.

| bound | failed gate checks | C5-sqrt5 | vartheta-C7 | Cbar7-varthetabar | sub5 | sub7 | subx | dual |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| alpha | gate0.C7, C5, sub5, sub7, subx, Cbar7, dual | -0.236068 | +0.317667 | -0.109916 | -1.0 | -1.0 | -1.0 | -1.0 |
| omega | gate0.C5_sq, gate0.C7, gate0.C7_sq, gate0.C7_x_Cbar7, Kbar x3, C5, dual | -0.236068 | +1.317667 | +0.890084 | 0 | 0 | 0 | -1.0 |
| chi_f (fractional chromatic) | gate0.C7, gate0.C7_sq, Kbar x3 | +0.263932 | +0.984334 | +1.390084 | +1.25 | +0.544444 | +1.166667 | +1.166667 |
| chi_bar_f | C7_below_vartheta only | +0.263932 | -0.182333 | +0.223417 | 0 | 0 | 0 | +1.166667 |
| theta | C7_below_vartheta, Cbar7_above_varthetabar (equality) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| theta_of_complement | gate0.C7, gate0.C7_sq, Kbar x3 | 0 | +1.207751 | +1.207751 | 0 | 0 | 0 | 0 |
| Schrijver theta' | C7_below_vartheta, Cbar7_above_varthetabar | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Szegedy theta+ | C7_below_vartheta, Cbar7_above_varthetabar | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Hoffman (extended at Kbar) | sub5, sub7, subx, C7_below_vartheta | 0 | 0 | +0.407918 | -1.573787 | -3.624645 | -4.559804 | +1.353335 |
| Haemers integral (lower) | C7_below_vartheta | +0.763932 | -0.682333 | +0.890084 | +2.0 | +3.0 | +3.0 | +5.0 |
| Haemers fractional | C7_below_vartheta | +0.263932 | -0.182333 | +0.223417 | 0 | 0 | 0 | +1.166667 |

Additional gate0 failures (introduced by the updated v3 checker):
`alpha` fails `gate0.C7` by `-0.258840`; `omega` fails all four known lower
bounds; `chi_f` fails `gate0.C7` by `-0.925507` and `gate0.C7_sq` by `-5.1`;
`theta_of_complement` fails `gate0.C7` by `-1.148924` and `gate0.C7_sq` by
`-5.548253`.  Full per-condition margins for every bound are in
`output.json` under `single_bound_table`.

Key readings:

- `theta`, `theta'`, `theta+` are exactly on the vartheta boundary: both
  strict Gate-3 inequalities fail with margin `0` (rounding-safe kill).
- `chi_bar_f` and fractional Haemers fail only `C7 < vartheta`, by
  `-0.182333`; they sit at `(7/2, 7/3)`.
- `chi_f` is not an upper bound on Theta; it fails normalization
  (`Kbar_m -> 1`) and the known lower bounds.
- Hoffman fails submultiplicativity on all three products by
  `-1.5738, -3.6246, -4.5598`.

## 3. Hybrid search

`script.py` tested 7,960 grid formulas over the gate values:
min/max pairs (120 each), pair geometric means (2,584), alpha-wrapped
geometric means (2,584), log-linear pairs (189), log-linear triples (1,260),
rank/alpha envelopes `max(alpha, X*(omega/alpha)^t)` (707), and explicit
complement-reflection scans (396).

Under the current v5 gate (including known lower bounds on all 14 required
keys, and strict margin `1e-9`), **24 distinct grid evaluations pass**.
Every passer is alpha-wrapped, so it automatically clears the extra v5
validity lower bounds `P3>=2, C4>=2, P6>=3, C9>=4, Pet>=4`.
Every passing value is a finite-graph artifact of the form

`phi(G) = max(alpha(G), X(G)^... )`,

which lowers a theta-like bound on hole-like graphs (`omega < alpha`, e.g.
C7) while `alpha` protects `Kbar_m`.  No globally valid hybrid was found:
each family is falsified on a small odd-cycle square outside the nine gate
graphs:

- `max(alpha, theta*(omega/alpha)^0.04)`: `phi(C9)=4.2408627 <
  sqrt(alpha(C9^2)) = sqrt(18) = 4.2426407`.
- `max(alpha, chi_bar_f*(omega/alpha)^0.16)`: `phi(C9)=4.0276128 <
  sqrt(18)`.
- `max(alpha, theta^0.97*theta(Gbar)^0.03)`: `phi(C13)=6.1871877 <
  sqrt(alpha(C13^2)) = sqrt(39) = 6.2449980`.
- The other passing representatives in `all_passers` are falsified by C9
  or are the same alpha-protected ratio family; none can be a globally
  valid Theta upper bound.

## 4. Candidate directories (shared gate results)

Command used for every directory:

```
cd <campaign root>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py --manifest <candidate>/manifest.json \
  --json-out <candidate>/gate_result.json
```

| candidate | formula | C7 (vartheta-C7) | Cbar7 (Cbar7-varthetabar) | C9 | Pet | gate v5 | status |
|---|---|---:|---:|---:|---:|---|---|
| P2-W15-THETA-RATIO-T004 | max(alpha, theta*(omega/alpha)^0.04) | 3.264293271 (0.053373936) | 2.144415167 (0.034498903) | 4.240862703 | 4.0 | PASS | provisional numeric only; C9 falsifier |
| P2-W15-CHIBARF-RATIO-T016 | max(alpha, chi_bar_f*(omega/alpha)^0.16) | 3.280148026 (0.037519182) | 2.489725038 (0.379808773) | 4.027612819 | 4.475125355 | PASS | provisional numeric only; C9 falsifier |
| P2-W15-THETA-REFLECT-T097 | max(alpha, theta^0.97*theta(Gbar)^0.03) | 3.272923031 (0.044744177) | 2.138760959 (0.028844695) | 4.263369391 | 4.0 | PASS | provisional numeric only; C13 falsifier |
| P2-W15-THETA-REFLECT-T090 | max(alpha, theta^0.9*theta(Gbar)^0.1) | 3.170852645 (0.146814562) | 2.207608105 (0.097691841) | 4.045950646 | 4.0 | FAIL `gate0.C7` | kill record: C7 < 3.258840066 |
| P2-W15-CHIF-CHIBARF-GEO-T025 | max(alpha, chi_f^0.25*chi_bar_f^0.75) | 3.162607013 (0.155060195) | 2.582257813 (0.472341548) | 4.0 | 4.204482076 | FAIL `gate0.C7` | kill record: C7 < 3.258840066 |

All three passing candidates have `C7` margins `> 0.03`, far above the
`1e-6` rounding-false-positive threshold, and clear `1e-9` strict margins.
They are nonetheless **not** globally valid upper bounds (C9/C13 squares
above), so they should be treated as finite-gate calibration artifacts, not
mechanisms entering the pool.

## 5. Reproduce

```
cd <campaign root>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  runs/round1/pod2_vrana/agents/p2-w15/script.py \
  > runs/round1/pod2_vrana/agents/p2-w15/output.json
```

No randomness, no `__pycache__` (run with `-B` and
`PYTHONDONTWRITEBYTECODE=1`), no writes outside this agent directory.
