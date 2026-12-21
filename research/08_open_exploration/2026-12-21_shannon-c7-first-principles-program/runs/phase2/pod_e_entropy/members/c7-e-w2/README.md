# c7-e-w2 — Phase 2: certified-global search / copositive certification for TRMI(1/8)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-60`) |
| Target | certified-global counterexample search / global certification for TRMI at n=2,3,4 via Parrilo copositive SDP, support/B&B, KKT enumeration |
| Status | **partial / negative** — K1 n=2 reproduced and certified by an exact rational PSD certificate; K1 n=3 SDP built but solve did not complete (no bound claimed); local KKT+SOSC scan finds no TRMI violation inside the window; **no global certificate and no global counterexample obtained** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim |
| Artifacts | `README.md`, `submission.json`, `scripts/01_k1_n2.py`, `02_k1_n3.py`, `02b_k1_n3_solve.py`, `03_local_kkt_scan.py`, `04_k1_n2_rational_cert.py`, `k1_lib.py`, `k1_n3_lib.py`, `outputs/01`–`04` |

---

## 0. Outcome in one screen

1. **Parrilo K1 at n=2 (fresh derivation + implementation).** Derived the
   sign-flip-averaged Parrilo level-1 copositive SDP from scratch:
   `(sum y_i)(y^T M y) = sum_i y_i (y^T H_i y) + nonnegative cubic`, with
   `H_i` PSD. Translation invariance sets `H_i[j,k]=H_0[j-i,k-i]`; `H_0` is
   symmetric PSD and invariant under the signed-permutation point group. At
   `n=2` this gives **181 H-orbit variables** (matches the Stage-30 receipt),
   9 nonzero-d orbits and 297 triple orbits; after exact deduplication only
   **73 unique linear inequalities**. Values reproduced:

   | `s` | `m_K1` (fresh, CLARABEL) | Stage-30 receipt | candidate `m_2(s)` | gap | rel. gap |
   | ---: | ---: | ---: | ---: | ---: | ---: |
   | `0.56` | `0.091080363` | `0.091080357` | `0.091162998` | `8.26e-5` | `0.091%` |
   | `0.58` | `0.091954596` | `0.091954625` | `0.092265388` | `3.11e-4` | `0.337%` |
   | `0.60` | `0.092765173` | `0.092765171` | `0.093257070` | `4.919e-4` | `0.527%` |

   `outputs/01_k1_n2.json`.

2. **Exact rational K1 n=2 certificate [finite exact certificate].**
   Rationalized the CLARABEL `H_0` orbit variables with denominator `10^9`,
   added the diagonal shift `1/10^9`, verified `H_0` positive definite by
   **exact rational LDL^T**, and evaluated the exact minimum `m_cert` over all
   K1 coefficient inequalities:
   `m_cert = 0.092765173` (rational string in `outputs/04_k1_n2_rational_cert.json`).
   This rigorously certifies `m_K1(0.60) >= m_cert`; the gap to the candidate
   `143104/1534511 = 0.093257070168` is `4.91897e-4` (`0.5275%`), so K1 does
   **not** certify the n=2 candidate global. The JSON now stores the full
   rational `h_orbit_rationals` array plus reconstruction instructions; `orb =
   orbit_maps(2)['orb_pair']` from `scripts/k1_lib.py` reconstructs
   `H_0[i,j]=Fraction(h_orbit_rationals[orb[i,j]])`. This addresses the w5
   audit caveat for the n=2 certificate.

3. **K1 at n=3 — constructed, solve incomplete (negative/incomplete status).**
   Orbit counts: `N=343`, point group order `48`, **Kh=1536** H-orbit
   variables, `Kd_nonzero=19`, `Ktr=2867`; raw constraints `2887`, exact
   deduplicated constraints **564**. The SDP was launched twice with SCS
   (`eps=1e-6,max_iters=30000` raw; `eps=1e-5,max_iters=20000` deduped) and
   stopped on the lead's wrap request before returning a value. **No K1 n=3
   bound is claimed**; `outputs/02_k1_n3_status.json` records this both as an
   incomplete/negative step and the exact reconstruction path
   (`scripts/02b_k1_n3_solve.py`, deterministic orbit/constraint builder).
   Prior DNN n=3 lower bound remains `vartheta^{-3}=0.0273842934` vs candidate
   `0.0284379907` (gap `3.705%`).

4. **Local KKT+SOSC scan inside the window (lab; not global).** Fresh FISTA
   + active-set polish at n=2 (24 starts/s) and n=3 (12 starts/s) for
   `s=14/25,29/50,3/5`; all distinct strict local KKT points (tangent
   curvature >0) had TRMI ratio `> 1/8`:

   | n | s | strict local KKT found | TRMI violations | min ratio |
   | ---: | ---: | ---: | ---: | ---: |
   | 2 | 14/25 | 23 | 0 | 0.19764613 |
   | 2 | 29/50 | 23 | 0 | 0.17910182 |
   | 2 | 3/5 | 23 | 0 | 0.16360081 |
   | 3 | 14/25 | 6 | 0 | 0.24119799 |
   | 3 | 29/50 | 11 | 0 | 0.19219047 |
   | 3 | 3/5 | 11 | 0 | 0.15492008 |

   These are local-KKT laboratory data, not global certificates. Phase-1
   exact strict-local KKT `S62` (`n=3,s=3/5`) remains the lowest known local
   TRMI ratio `0.1272978422 > 1/8` (and `S65`: `0.1371898634`); TRMI(1/7)
   fails at both, while TRMI(1/8) holds. Thus no local KKT+SOSC counterexample
   was found inside the window.

5. **KKT-MILP status (honest, not rerun here).** Prior record (Stage-30 /
   Phase-3 m1-global-cert): at `n=2,s=0.60` KKT-MILP without cuts reached
   incumbent `.09373481`, dual bound `.06449` (31% gap, 120 s); with cuts
   incumbent `.09408245`, dual bound `.07774234` (17.4% gap, 419 s) — **not
   closed**. Stage-30 *did* globally certify `n=2` at `s=0.70–0.95` (outside
   the TRMI window) via K1 + exhaustive 4-case symmetry-broken KKT-MILP. In
   this Phase-2 slot no new KKT-MILP was run; it is recorded as a weak-bound
   negative route for the window point `s=0.60`.

6. **No global certificate and no global counterexample.** Neither the n=2
   candidate nor the n=3 `p*` nor any n=4 candidate is proved global here;
   no certified-global TRMI-violating minimizer inside `[u1,3/5]` was found.
   The exact finite gaps are:
   - n=2: DNN `1/vartheta^2 = 0.0908519723`; K1 `>=0.092765173` (exact
     rational); prior K2 dual `<=0.093122280` (record); candidate
     `0.0932570702`; remaining gaps `2.405e-3` / `4.919e-4` / `1.348e-4`.
   - n=3: DNN `1/vartheta^3 = 0.0273842934`; recorded Lasserre-2
     `0.02751686`; K1 n=3 pending/incomplete; candidate
     `0.0284379907`; DNN/Lasserre-2 gaps `3.705%` / `3.239%`.
   - n=4: only product KKT candidates and numerical local search (Phase 1);
     no global certification attempted (2401 states, DNN/K1 SDP too large;
     symmetry-reduced K1 n=4 would have ~? H-orbits and 2401×2401 PSD).

---

## 1. K1 derivation and reconstruction (for audit)

Let `M=W_s^{tensor n}-mJ`. The K1 cone certificate used here is: there exist
`H_i ≽ 0` (`i=1..N`) and `c_{ijk}>=0` for distinct triples such that
`(sum_i y_i)( sum_{a,b} M_{ab} y_a y_b ) = sum_i y_i (y^T H_i y) + sum_{i<j<k} c_{ijk} y_i y_j y_k`.
We set `c=0` by requiring the residual coefficient on every distinct triple
to be nonnegative (any positive residual may be absorbed into `c`). By
translation invariance of `M` (state indices `V_n=Z_7^n`) we set
`H_i[j,k]=H_0[j-i,k-i]`; `H_0` is symmetric PSD and point-group invariant.
With `y_i` monomial comparisons one obtains the linear constraints in
`scripts/k1_lib.py::build_k1_constraints`:

- `y_i^3`: `1-m-H_0[0,0] >=0`;
- `y_i^2 y_j` (`d=j-i !=0`): `1+2w(d)-3m-2H_0[0,d]-H_0[d,d] >=0`,
  where `w(d)=s^{a(d)}` if every coordinate of `d` is `0,1,6`, else `0`;
- distinct triples (`d1=j-i,d2=k-i,d3=d2-d1`):
  `w(d1)+w(d2)+w(d3)-3m - [H_0[d1,d2]+H_0[-d1,d3]+H_0[-d2,-d3]] >=0`.

`H_0` is assembled from the `Kh` orbit variables via
`orbit_indicator_vectors(n,maps)`; the orbit map is deterministic from
`orbit_maps(n)` (point group = signed coordinate permutations). For n=2,
`Kh=181`, raw constraints `307`, unique constraints `73` (our count differs
from Stage-30's reported 172 inequalities because we deduplicate exact linear
rows; the resulting SDP optimum matches their receipt to 1e-8).

`04_k1_n2_rational_cert.py` re-solves, rationalizes, shifts, exact-LDL^T
verifies PSD, and stores the rational `h_orbit_rationals`. The certificate is
an exact witness that `m_K1(0.60) >= m_cert=0.092765173` (K1 relaxation lower
bound), not a global-optimality certificate for `m_2`.

---

## 2. Rigorous support-face B&B design (not run to completion)

A rigorous B&B that could prove/disprove a TRMI-violating global minimizer:

- **Problem.** At fixed n,s minimize `f(p)=p^T W p` over `p in Delta_{N}`.
  Any global minimizer is a KKT point on some support `S` (`W_SS p_S=m1`,
  `p_S>0`, `(Wp)_i>=m` off `S`); a TRMI counterexample must be a global
  minimizer with `8n Delta(p) < I_q(p)`.
- **Node.** A face `F_A={p in Delta: supp p subseteq A}` (some states excluded).
  Compute a certified lower bound `LB(A)` on `min_{F_A} p^T W_{A,A} p`, e.g.
  DNN (`vartheta_A^{-1}`-type SDP) or the K1 SDP restricted to `A`; both are
  valid lower bounds on the face because `F_A` is a principal face.
- **Prune.** If `LB(A) >= m_inc` (incumbent, e.g. candidate `m_2(3/5)` or
  `m_3(3/5)`), prune since no point of `F_A` beats the incumbent. If
  `LB(A)` is below `m_inc` and `|A|` is small, solve the face KKT system
  exactly/rational and evaluate TRMI at the unique face minimizer.
- **Branch.** On a state `i in A` (choose largest point-group-orbit
  contribution / largest off-support KKT slack) create a support decision:
  `i` forced zero (`A\{i}`) versus `i` included in support (then solve the
  affine KKT face or branch on the next state). Completeness follows by
  enumerating all supports; correctness by the certified face lower bound.
  Fixing the largest-weight state to a fixed orbit representative under
  `Aut(C7^n)` reduces branches by the symmetry orbit; tie cases need an
  orbit partition (as in Stage-30's 4-case n=2 reduction).
- **Stop.** If every leaf is pruned, the incumbent is globally optimal; if a
  leaf yields a KKT minimizer with `m<m_inc`, update the incumbent; if it
  yields a global minimizer with `8n Delta<I_q`, that is a certified TRMI
  counterexample; a branch can also be stopped at a face with `LB(A)=m_inc`
  only after checking all equality-face KKT points.
- **Complexity/status.** At `n=2` a face K1 SDP for arbitrary `A` loses the
  symmetry reduction; at `n=3` the full K1 SDP itself was not completed in
  the available time (1536 variables, 343² PSD). A face-level B&B therefore
  needs either symmetry-aware face reductions, or a cheaper certified face
  bound (e.g. a restricted K1 certificate with point-group invariance of the
  submatrix when `A` is an orbit-compatible set). No node count or pruning
  result is claimed here; this section is a design/negative-feasibility note.

---

## 3. TRMI boundary / sharp-constant observations (lab)

- At `n=3,s=3/5`, `p*`: exact ratio `0.145288329534` (`>1/8`, margin
  `+0.020288329534`; below `1/7=0.142857?` no: `0.145288>1/7` — it holds at
  p*; the empirical sharp beta at p* is `0.1452883295` if p* is global).
- Exact strict-local `S62` ratio `0.127297842165 is the smallest known local
  ratio; `S65` `0.137189863423`. Both are `>1/8` and `<1/7`; so TRMI(1/7)
  fails at S62/S65, TRMI(1/8) holds there. (Phase-1 correction remains:
  EOH fails at both, TRMI does not.)
- Outside the stated window: Phase-1 exact `n=2` candidates at `s=5/8,13/20`
  gave TRMI ratios `0.13945,0.13036` (still >1/8) while EOH failed; certified
  global crystals at `s=0.70–0.95` fail TRMI (`~0.0607–0.0616 <<1/8`) per
  Phase-1/Stage-30. The window endpoints are essential.
- No stronger beta is proved; `1/8` has margin `+0.02029` at p* and
  `+0.00230` at S62.

---

## 4. All-n proof attempt / negative steps

- The universal bounds from Phase 1 (`Delta >= Lambda/n`,
  `I_q/n >= c_I(s) >= log(vartheta u1)=0.610399`) are too weak for TRMI:
  at p*, `Lambda/n=0.0432` vs required `(1/8) I_q/n=0.1401`; at S62
  `Lambda/n=0.0561` vs `I_q/(8n)=0.1372`. A genuine global/spectral
  argument is still missing.
- Log-Sobolev/HGR/correlation route not completed; no new all-n inequality is
  claimed. The failure of S62/S65 for EOH and exact local scan (0 TRMI
  violations in the window) leave TRMI(1/8) as the only surviving entropy
  candidate in this track.

---

## 5. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_k1_n2.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_k1_n2_rational_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_local_kkt_scan.py
# K1 n=3 (was stopped before completion; deterministic setup, long SDP):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02b_k1_n3_solve.py
```

| file | content |
| :--- | :--- |
| `scripts/k1_lib.py`, `k1_n3_lib.py` | deterministic K1 orbit maps / constraint builders |
| `scripts/01_k1_n2.py` → `outputs/01_k1_n2.json` | fresh K1 n=2 values at s=.56,.58,.60 |
| `scripts/04_k1_n2_rational_cert.py` → `outputs/04_k1_n2_rational_cert.json` | exact rational PSD certificate (h_orbit_rationals saved) |
| `scripts/03_local_kkt_scan.py` → `outputs/03_local_kkt_scan.json` | local KKT+SOSC TRMI scan in window |
| `scripts/02_k1_n3.py`, `02b_k1_n3_solve.py` → `outputs/02_k1_n3_status.json` | n=3 orbit/constraint construction; solve incomplete/stopped, no bound claimed |

No installs/network/git; CPU only; writes only this member directory; no pycache.

---

## 6. Handoff to `c7-pod-e`

- **K1 n=2:** fresh values `.091080363/.091954596/.092765173` at
  s=.56/.58/.60 reproduce Stage-30; **exact rational certificate**
  `m_K1(0.60)>=0.092765173`, gap `4.91897e-4` (`0.5275%`) to candidate
  `143104/1534511`; saved `h_orbit_rationals` + reconstruction.
- **K1 n=3:** SDP constructed (1536 H-orbits, 564 deduped inequalities, 343
  PSD); solve did not finish; **no bound claimed**. Orbit counts are exact;
  script is deterministic and ready for a longer run/block diagonalization.
- **Local scan:** no TRMI violation among strict local KKT+SOSC in window at
  n=2 (23 each) and n=3 (6/11/11); min ratios listed. S62/S65 exact local
  ratios remain `.1272978422/.1371898634`, both above 1/8, below 1/7.
- **KKT-MILP:** not rerun; prior n=2 s=.60 status dual `.07774234` vs
  incumbent `.09408245` (17.4% gap) = negative; Stage-30 global
  certifications only at s=.70–.95.
- **Bottom line:** no global proof, no global counterexample; status
  `partial/negative`; corridor unchanged; no finite-only Theta claim.
