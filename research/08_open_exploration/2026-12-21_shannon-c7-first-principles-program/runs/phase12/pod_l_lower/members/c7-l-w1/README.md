# c7-l-w1 — Phase 12: m=4 independent-line quotients Q_H

**Task task-106, Pod L.** Reproduce the independent-line quotient definition
in `F7^4`, classify line orbits under linear `Aut(D4)`, build the 343-vertex
Cayley graphs `Q_H`, compute Delsarte/theta values, and push exact alpha.

## Definitions and independent-line count

`D4={-1,0,1}^4`, `|D4|=81`; projective lines in `F7^4`:
`(7^4-1)/(7-1)=400`. A line `H=<h>` is **independent** iff no nonzero
multiple of `h` lies in `D4`. Exactly **40** lines meet `D4\{0}` (80 nonzero
D4 vectors = ± pairs), leaving **360 independent projective lines**.

Linear automorphisms of `D4` are exactly signed coordinate permutations
(`B4=(C2)^4 ⋊ S4`, order **384**): if `v,w∈D4\{0}` had overlapping support,
one of `v±w` would have a coordinate ±2 and leave `D4`; hence columns of a
linear D4-automorphism have pairwise disjoint supports, so each is a signed
coordinate vector. Under `B4`, the 360 lines split into **8 orbits** of
sizes `[32,96,32,48,48,48,32,24]` (`outputs/line_orbits.json`).

## Quotient graphs and theta (five Lovasz-tight types)

For `h` with pivot `h_p=1`, map `x -> (x_i - x_p h_i)_{i≠p}` identifies
`F7^4/H` with `F7^3` (343 vertices); connection set
`S_H = {image(x): x∈D4\{0}}`, `Q_H = Cay(F7^3,S_H)`. Built adjacency and
edge lists for all 8 orbit representatives (`outputs/qH_orbit{k}.json`,
`outputs/quotient_types.json`). Abelian-Cayley Delsarte LP theta values:

| orbit | rep | orbit size | |S| | edges | theta(Q_H) | theta-tight |
|---:|---|---:|---:|---:|---:|---|
| 0 | (1,2,5,5)  | 32 | 78 | 13377 | 17.30745617218456 | YES |
| 1 | (1,5,1,4)  | 96 | 80 | 13720 | 17.30745617218443 | YES |
| 2 | (0,1,5,4)  | 32 | 80 | 13720 | 17.30745617218459 | YES |
| 3 | (0,1,6,5)  | 48 | 68 | 11662 | 17.18019612758712 | no |
| 4 | (1,4,3,1)  | 48 | 76 | 13034 | 17.30745617218457 | YES |
| 5 | (1,0,4,6)  | 48 | 74 | 12691 | 15.36702498932377 | no |
| 6 | (1,1,6,5)  | 32 | 72 | 12348 | 17.30745617218455 | YES |
| 7 | (1,0,0,4)  | 24 | 62 | 10633 | 11.00691569901814 | no |

Target `theta(C7)^4/7 = 17.307456172184565`. **Exactly five orbits (0,1,2,4,6)
are Lovasz-theta-tight**; matches independent Phase-12 w5 computation (five
tight types with |S|=78,80,80,76,72). (Lead's message said "six"; our
enumeration finds five among the eight B4 line orbits.)

## Exact alpha status

Upper bound for any independent set `W` in `Q_H`: lifting `W` (union of `7`
H-cosets per vertex) gives an independent set of size `7|W|` in `C7^4`.
Using the retained exact `alpha(C7^4)=108`, `7|W|<=108` gives
**`alpha(Q_H)<=15`**. Our C++/Python bitset ILS results and lifts:

| orbit | lower alpha | lift in C7^4 | status |
|---:|---:|---|---|
| 0 | **15** | 105 words verified independent | **alpha=15 exact** |
| 1 | **15** | 105 words verified independent | **alpha=15 exact** |
| 2 | 14 | 98 words verified independent | `14<=alpha<=15` |
| 4 | 14 | 98 words verified independent | `14<=alpha<=15` |
| 6 | **15** | 105 words verified independent | **alpha=15 exact** |

* Type 0 new 15-set (105-word C7^4 lift verified, `outputs/lift_type0_15.json`);
  types 1,6 also have 15-sets (`outputs/alpha_lower_type{k}.json`).
* Types 2,4: ILS best 14 (68M+ C++ iterations over 4 seeds; Python/AIL 74k
  each) and w5 also 14; no 15-set found; 14 vs15 remains open from our side
  (MILP feasibility 15 would decide).
* Non-tight orbit7 (`theta=11.006915699=theta^2`): w4 HiGHS MILP proved
  alpha=10 optimal. Orbit3/5 exact alpha not computed here.
* MILP for type0 (0 fixed, 264 free vertices, 8640 induced edges, 60s):
  incumbent 14, dual bound 17, gap kTimeLimit; not exact
  (`outputs/alpha_q4_type0.txt/.json`). The 15-set is from ILS.

## Files

* `scripts/lines_quotients.py` -> `outputs/line_orbits.json/.txt`.
* `scripts/quotient_graphs.py` -> `outputs/qH_orbit0..7.json`
  (S, edges, adjacency, theta/eigen), `outputs/quotient_types.json/.txt`,
  `outputs/phase12_summary.json`.
* `scripts/ils_q4.py`, `ils_q4.cpp`, `alpha_q4_milp.py`,
  `verify_lifts.py`; outputs `alpha_lower_type*.json`,
  `ils_type*.txt`, `ils_long_k*.log`, `verify_lifts.txt`,
  `lift_type0_15.json`.
* No binaries/scratch/pycache remain; no running processes. (qH_orbit JSON
  edge lists/adjacency kept; temporary edge txt files deleted.)
