# c7-e-w1 — Phase 49: conditional support/probability patterns and prefix transitions of current Rphi minimizers

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 49 (`task-215`) |
| Target | Locate/verify current n6,n9,n12,n15,n18,n21 Rphi minimizers rows/orders; extract trie conditional supports/probability patterns & prefix transitions; define four-shape classification (search prior/root else infer); per-type Rphi contributions; closure test |
| Status | **All six minimizers located/verified and full trie extraction completed.** Values: n6 `.296847404341` (D11), n9 C1 `.429682791149` (D41), n12 D141 `.569253308209` (D141), n15 `.726530195490` (D451), n18 `.859365582298` (D1681), n21 `.604154186392`/Rphi `1.011856245252` (D5043). Extracted **33,277 states** and **30 distinct exact next-symbol probability patterns** (plus support assignments). No explicit prior/root four-shape KKT definition found; inferred four coarse classes S1 singleton, S2 equal-binary, S3 doubled-ternary, S4 asymmetric. Coarse classes cover all states by construction, but **exact-pattern finite-state closure FAILS**: 30 exact patterns, class-changing transitions 11,922/36,271; explicit counterexamples recorded. Per-type Eφ contributions tabulated. No proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase48.md](README_phase48.md), [README_phase47.md](README_phase47.md).
Natural logs; `u=u1`; `φ(C)=min entropy with collision C`.

---

## 0. Verified current minimizers

| n | rows / order source | D | R2 | Rphi | RJ | Rfull | H−L |
|---:|---|---:|---:|---:|---:|---:|---:|
| 6 | Phase27 `random_296` RREF `[[1,0,3,4,6,2],[0,1,0,3,2,0]]` | 11 | .171954789950 | **.296847404341** | .145891019450 | .048171111079 | .588069270741 |
| 9 | C1 Rphi-best rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` | 41 | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 | .882103906111 |
| 12 | Phase29 D141 base `[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]`, order `[0,1,8,4,5,2,3,6,7,9,10,11]` | 141 | .341589235681 | **.569253308209** | .268343230513 | −.047301849339 | 1.176138541482 |
| 15 | K6Rphi⊕K9C1 block6+9 | 451 | .433406277601 | **.726530195490** | .348520592588 | .001026668558 | 1.470173176852 |
| 18 | K9C1⊕K9C1 block9+9 | 1681 | .522902975303 | **.859365582298** | .405259146275 | −.094288885041 | 1.764207812223 |
| 21 | K9C1⊕K9C1⊕L3(1,2,3) block9+9+3 | 5043 | .604154186392 | **1.011856245252** | .486510357364 | −.013037673952 | 2.058242447593 |

Rphi values verify latest syntheses/brief (n6 `.296847404341` vs brief `.296847404346` differs ~5e−12 in printed last digits; exact D-trie value is `.296847404341358`; n18 exact `.859365582298`, brief `.859365582278` similarly rounding/orbit notation). n15 is current product `n6Rphi⊕n9C1`; n21 is `2*n9C1+L3`, D=41²·3=5043.

---

## 1. Extraction method

For each uniform-K⊥ minimizer, D=`K⊥∩{0,±1}^n`, weights `W_d=u^wt(d)`, `Z=ΣW`.
Trie prefixes p of length i with mass `M_p=Σ_{d:p≤d}W_d`; conditional
next-symbol masses `M_{p+z}` over `z∈{−1,0,1}`; probabilities
`q_z=M_{p+z}/M_p`, support `S={z:q_z>0}`; `C=Σq_z²`, `H=−Σq_z ln q_z`,
`φ(C)`. Atom weight `M_p/Z`; contributions
`Eφ_i=Σ_p weight·φ(C)`, `EL=Σweight·(−lnC)`, `EH=Σweight·H`,
`Rphi=Σ_{i,p}weight·φ(C)−target`.
All states (positive prefix mass) enumerated recursively; patterns
aggregated by support size and sorted probabilities rounded to12 decimals;
transitions recorded parent-pattern→child-pattern counts.

Artifacts: `outputs/rphi_trie_extract.json` (all per-n pattern groups,
transitions, depth stats, values), `scripts/rphi_trie_extract.py`;
`outputs/shape_classification.json` (union patterns30, four-class per-type
contributions, transition matrix, closure/counterexamples); uses copied
`trie21.py`, `phi_collision.py`, `entropy_lib.py`.

---

## 2. Observed state counts / pattern counts

| n | states extracted | distinct exact patterns | singleton states | non-singleton patterns |
|---:|---:|---:|---:|---:|
| 6 | 46 | 5 | 40 | 4 |
| 9 | 243 | 13 | 218 | 12 |
| 12 | 1090 | 28 | 1000 | 27 |
| 15 | 2719 | 16 | 2438 | 15 |
| 18 | 10206 | 13 | 9156 | 12 |
| 21 | 21973 | 14 | 19242 | 13 |
| **total** | **33277** | **30 union** | **32094** | — |

(Patterns shared across n; union distinct exact sorted probability patterns
=30. Top patterns by state count are singleton `[1]` 32094 states,
`[.745250679,.127374661,.127374661]` 1692, `[.643104132,.356895868]` 606,
`[.5,.5]` 196, `[.764538544,.235461456]` 196. Full union table in
`outputs/shape_classification.json`.)

Assigned support symbols are subsets of `{−1,0,1}`: support sizes1,2,3;
for size2/3 the sorted probability patterns above are the invariants;
assigned symbol choices and ordered q are in `rphi_trie_extract.json`
per-state sample/depth/pattern data.

---

## 3. Four-shape classification and closure

No explicit prior/root definition of "four KKT support shapes" was found in
the searched prior runs/roots. **Inferred coarse four classes** from observed
conditional distributions (reported explicitly as candidate, not a prior
theorem):

- **S1 singleton:** support size1, pattern `[1]`, φ=0 (deterministic next symbol).
- **S2 equal binary:** support size2 with both probabilities `.5`.
- **S3 doubled ternary:** support size3 with two equal probabilities
  (patterns `[p,q,q]`, including e.g. `[.719229,.140386,.140386]`,
  `[.618828,.190586,.190586]`, `[.745251,.127375,.127375]`).
- **S4 asymmetric:** unequal binary (`[.643104,.356896]`, `[.764539,.235461]`,
  etc.) or all-distinct ternary (`[.676181,.208249,.115570]`, etc.).

All 30 observed exact patterns fit these four coarse classes (so the coarse
class set is closed by definition), but **the observed probability patterns
are not a closed four-state set**: 30 distinct exact patterns occur, with
transitions generating patterns outside any four named exact patterns.

Transition matrix counts across all six minimizers (parent class → child class):

| parent\child | S1 | S2 | S3 | S4 |
|---|---:|---:|---:|---:|
| S1 singleton | 22948 | 0 | 1774 | 4 |
| S2 equal binary | 392 | 0 | 0 | 0 |
| S3 doubled ternary | 5760 | 0 | 199 | 596 |
| S4 asymmetric | 2994 | 196 | 206 | 1202 |

Total transitions **36,271**; same-class **24,349**; **class-changing 11,922**.
Explicit counterexamples (state→child):

- n6 S3 `[.719228915505,.140385542247,.140385542247]` → child
  S4 `[.676181113201,.208249264155,.115569622644]` count2.
- n6 S4 `[.643104132108,.356895867892]` → singleton `[1]` count4.
- n9 S3 `[.618828325808,.190585837096,.190585837096]` → S4
  `[.643104132108,.229521207374,.127374660519]` count2.
- n9 S4 `[.643104132108,.356895867892]` → singleton `[1]` count12.

Thus if "four KKT support shapes" means four exact probability patterns, the
set is **not closed**; it needs at least30 exact patterns (or the four coarse
classes if only equality type matters). Closure/counterexample data saved in
`outputs/shape_classification.json`.

---

## 4. Per-type Eφ contributions and Rphi

Raw `Eφ_type=Σ_{states of type} weight·φ(C)`; total raw Eφ = target + Rphi;
target is subtracted once globally. Shares are of raw Eφ. Table (`states`,
`Ephi_raw`, `share`):

| n | target | Rphi | raw Eφ total | S1 states/Eφ | S2 states/Eφ(share) | S3 states/Eφ(share) | S4 states/Eφ(share) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1.042517385830 | .296847404341 | 1.339364790172 | 40 / 0 | 0 / 0 | 2 / 1.041929167 (.7778) | 4 / .297435623 (.2221) |
| 9 | 1.708459928276 | .429682791149 | 2.138142719425 | 218 / 0 | 2 / .018604334 (.0087) | 5 / 1.389306124 (.6498) | 18 / .730232261 (.3415) |
| 12 | 2.244909977707 | .569253308209 | 2.814163285916 | 1000 / 0 | 4 / .021559328 (.0077) | 20 / 1.807459491 (.6423) | 66 / .985144467 (.3501) |
| 15 | 2.750977314106 | .726530195490 | 3.477507509597 | 2438 / 0 | 22 / .018604334 (.0054) | 57 / 2.431235292 (.6991) | 202 / 1.027667884 (.2955) |
| 18 | 3.416919856552 | .859365582298 | 4.276285438850 | 9156 / 0 | 84 / .037208668 (.0087) | 210 / 2.778612249 (.6498) | 756 / 1.460464522 (.3415) |
| 21 | 3.866956903558 | 1.011856245252 | 4.878813148810 | 19242 / 0 | 84 / .037208668 (.0076) | 1891 / 3.381139958 (.6930) | 756 / 1.460464522 (.2993) |

Key observations:
- Singleton deterministic states contribute exactly0 to Eφ; they are the
  majority of states (32094/33277) but carry zero raw Rphi.
- **S3 doubled-ternary dominates** raw Eφ contributions (~64–78% across n);
  S4 asymmetric carries most of remainder (~22–35%); S2 equal binary small
  (<1%); S1 zero.
- n18 is two n9C1 blocks: per-type contributions are scaling of n9C1 by
  outer product structure; n21=2*n9C1+L3 adds large S3 `[.745251,.127375,
  .127375]` (1681 states, Eφ .602528) from the line block / product.
- No per-state type produces negative raw contribution (φ(C)≥0) and no
  Rphi≤0; Rphi positive; target subtraction yields positive totals.

---

## 5. Handoff / caveats

- Located/verified current minimizers n6 `.296847404341`, n9C1
  `.429682791149`, n12D141 `.569253308209`, n15 `.726530195490`, n18
  `.859365582298`, n21 `1.011856245252`; K rows/orders and D values in §0.
- Extracted all conditional states/patterns/transitions (33,277 states;30
  exact probability patterns).
- No prior four-shape definition found; inferred four coarse classes S1
  singleton, S2 equal binary, S3 doubled ternary, S4 asymmetric. Coarse
  classes cover all states by construction, but exact probability-pattern
  finite-state closure fails (30 patterns; cross-class transitions11,922 of
  36,271; explicit counterexamples §3).
- Per-type contributions: singleton zero; S3 doubled ternary dominates
  raw Eφ (~64–78%); S4 ~22–35%; S2 <1%. Full tables in JSON.
- No proof; no KKT sufficiency theorem; no Rphi≤0; no below-n9 value; no
  unconditional Theta claim; EOH out of scope.
