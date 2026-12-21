# p2-w09 — PO-1 Vrana P1–P4 audit of `P2-W04-CLOSEDWALK-FCC`

**Agent:** `p2-w09` · **Workstream:** PO-1 (`po1_closedwalk_fcc`) · **Subteam:** `coboundary_twist`  
**Status:** **REFUTED** — proof-level axiom refutation with exact witnesses on the minimal poset.  
**Gate context:** root checkpoint 19:20 EST also kills this object under gate v7; this contribution is the independent P1–P4/corner-axiom refutation.

**Files in this directory:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json), [`README.md`](README.md). Supporting probes: `probe_weights.py`, `probe_corner.py`, `probe_p3.py`, `probe_exact.py` (not required for the verdict).

Object audited (frozen Round-1 `P2-W04-CLOSEDWALK-FCC`):
```
N(G)=I+A_G,  c_j(v,G)=((N(G))^j)_{vv},
w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23),
C(G)=D_{w(G)} QSTAB(G)^circ  ∩  STAB(G)^circ,
F(G,P)=H_{C(G)}(P)=min_{b∈C(G)} -Σ_v P_v log2 b_v,
phi(G)=max_P 2^{F(G,P)} = 1 / max_{b∈C(G)} min_v b_v.
```
Here `QSTAB(G)^circ` is the downward closure of `conv{1_C: C clique}` and
`STAB(G)^circ={b≥0: Σ_{v∈I} b_v ≤1 for all independent sets I}`.
`script.py` is self-contained, deterministic, runtime ≈ 5 s, and prints the JSON in `output.json`.

---

## 1. Universal exact lemma: point masses

**Lemma.** For every finite graph `G` and vertex `v`,
```
max_{b∈C(G)} b_v = min(1, w_v(G)).
```
Consequently
```
F(G, δ_v) = max(0, -log2 w_v(G)),
```
which is `=0` iff `w_v(G)≥1`.

**Proof.** If `b∈C(G)` then `b∈STAB(G)^circ` gives `b_v≤1` from the independent set `{v}`.
Also `b=D_w q` with `q∈QSTAB(G)^circ`, and `QSTAB(G)^circ` is the downward closure of
`conv{1_C}`; hence `q_v≤Σ_{C∋v}α_C≤Σ_C α_C≤1` and `b_v≤w_v`. Conversely, for
`b=min(1,w_v)e_v`, `STAB(G)^circ` holds because independent sets containing `v` have sum
`≤1` and all others `0`; for `QSTAB`, `q_v=min(1,w_v)/w_v≤1` is realized by putting
weight `α_C=q_v` on any maximal clique `C∋v`. ∎

This exact lemma is verified in `output.json → normalization_and_point_mass_values`
against an independent LP (`max_formula_minus_LP = 0.0` for all vertices of
`K1,K2,Kbar2,P3,C4,P6,C5,C7,Cbar7,C9,Pet`). The sign of `w_v<1` is certified by exact
integer comparison `c4^300 < c5^223`.

### Normalisation / range failure (consequence of P1–P4)

A spectral point satisfies `0≤F(G,P)≤H(P)` (Vrana Prop. 3.3(i); follows from P1–P4 via
Theorem 1.2). For `P=δ_v`, `H(δ_v)=0`, so `F(G,δ_v)=0` is mandatory. It fails:

| graph `G` | `c4` | `c5` | `w_v` | `F(G,δ_v)` bits |
|---|---:|---:|---:|---:|
| `Cbar7` | 93 | 451 | 0.9696950022 | **0.0443970465** |
| `C5` | 19 | 53 | 0.9797733303 | **0.0294800733** |
| `C4` | 21 | 61 | 0.9668794996 | **0.0485919944** |
| `Pet` | 34 | 118 | 0.9421930033 | **0.0859054763** |
| `P6` endpoints | 9 | 21 | 0.8206887895 | **0.2850928485** |
| `P3` endpoints | 9 | 21 | 0.8206887895 | **0.2850928485** |
| `C7`, `C9`, `K2`, `Kbar2`, `K1` | — | — | `≥1` | 0 |

Exact integer certificates: for `Cbar7`, `93^300 < 451^223`; for `C5`, `19^300 < 53^223`;
for `P6` endpoint, `9^300 < 21^223`; for `C7`, `19^300 > 51^223`. Thus the upper
entropy/range inequality is violated already on `Cbar7`, `C5`, `C4`, `Pet`, `P6`, `P3`.

---

## 2. P1–P4 verdict table

| Vrana axiom | Verdict | Evidence |
|---|---|---|
| **P1** concavity of `P↦F(G,P)` | **HOLDS** | `F(G,P)=inf_{b∈C(G)} (-Σ P_v log2 b_v)` is an infimum of affine functions of `P`; automatic for any convex corner. It is not sufficient for a spectral point. |
| **P1/range consequence** `F(G,δ_v)=0` (`0≤F≤H`) | **FAILS** | `F(Cbar7,δ_v)=0.0443970465>0=H(δ_v)`; table above. |
| **P2** strong-product / probabilistic refinement | **VIOLATED** | `G=C5,H=K2,P=δ_{(0,0)}`; see §3. |
| **P3** disjoint union | **VIOLATED** | `G=C7,H=Cbar7,p=1/2,P=½δ_{0}+½δ_{0}`; see §4. |
| **P4** co-homomorphism monotonicity | **VIOLATED** | `H=P6,G=C7,φ:\bar P6→\bar C7, φ(i)=i`; see §5. |

Corner-language translations: P3 ↔ `C(G⊔H)=C(G)(+)C(H)`; P4 ↔ `φ^*(C(G))⊆C(H)`.
Both corner inclusions fail explicitly (§4–§5).

---

## 3. P2 violation (`G=C5`, `H=K2`, `P=δ_{(0,0)}`)

Strong-product vertex `(0,0)` has exact closed-walk counts `(c4,c5)=(152,848)` and
`w=152^3·848^-2.23 = w(C5)w(K2)=1.0356380857 > 1` (exact: `152^300 > 848^223`).
By the lemma `max_b b_{(0,0)}=1`, so `F(C5⊠K2,δ_{(0,0)})=0`.
For the marginals, `F(C5,δ_0)=0.0294800733` (`w(C5)=0.9797733303<1`) and
`F(K2,δ_0)=0` (`w(K2)=1.0570180406>1`). With `I(G:H)_P=0`, the second P2 inequality
requires
```
F(C5,δ_0)+F(K2,δ_0) <= F(C5⊠K2,δ_{(0,0)}) + 0,
0.0294800733 <= 0    — FAILS by +0.0294800733 bits.
```
The first P2 inequality `0 <= 0.0294800733` holds. `output.json` also records the
independent LP and CVXPY check `F(C5⊠K2,δ)=1.2e-10≈0`.

## 4. P3 / C3 violation (`G=C7`, `H=Cbar7`, `p=1/2`)

Let `u=0` in `C7`, `v=0` in `Cbar7`, `P=½δ_u+½δ_v` on `C7⊔Cbar7`.
- `F(C7,δ_u)=0` (`w(C7)=1.0675280867>1`), `F(Cbar7,δ_v)=0.0443970465`
  (`w(Cbar7)=0.9696950022<1`).
- Required P3 RHS: `½·0 + ½·0.0443970465 + h(1/2) = 1.0221985233` bits.
- **Actual** `F(C7⊔Cbar7,P)=1` (CVXPY: `0.99999999995`). Proof: `u,v` are nonadjacent in
  the disjoint union, so `{u,v}` is independent and `STAB^circ` gives `b_u+b_v≤1`;
  hence the objective `-½log2 b_u-½log2 b_v ≥ -log2((b_u+b_v)/2) ≥ 1`.
  Equality is attained by `b_u=b_v=1/2` (all other coordinates 0), which lies in
  `C(C7⊔Cbar7)` because `QSTAB^circ` allows weights
  `q_u=½/w(C7)`, `q_v=½/w(Cbar7)` with total
  `0.5/1.0675280867 + 0.5/0.9696950022 = 0.983996 < 1`; this last inequality is
  certified exactly by `w(C7)>53/50` and `w(Cbar7)>24/25`, each checked by exact
  integer powers: `(19^3·50)^100 > 53^100·51^223` and `(93^3·25)^100 > 24^100·451^223`.
- Residual `LHS-RHS = 1 - 1.0221985233 = -0.0221985233` bits. Exact form:
  `0.5·log2(w(Cbar7)) < 0` because `93^300 < 451^223`.

**Corner C3 witness:** the vector `b` with `b_u=b_v=1/2` lies in
`C(C7⊔Cbar7)` but NOT in `C(C7)(+)C(Cbar7)` (join corner). Its gauge in `C(C7)` is `1/2`,
in `C(Cbar7)` is `1/(2w(Cbar7))`, sum `= 0.5+0.5/0.9696950022 = 1.015625 > 1`.

Secondary minimal-poset witness `G=C5,H=C7`: same construction, actual `F=1`, RHS
`=1+½(−log2 w(C5))=1.0147400367`, residual **−0.0147400367** bits.

## 5. P4 / C4 violation (`H=P6`, `G=C7`, minimal poset)

Homomorphism `φ:\bar P6→\bar C7` given by `φ(i)=i` for `i=0..5` (identity inclusion).
This is verified edge-by-edge in `script.py`: every edge of `\bar P6` (a non-edge
`|i-j|≥2` of the path) maps to a pair `(i,j)` with cyclic distance `2..5`, which is an
edge of `\bar C7` (i.e. a non-edge of `C7`).

Take `P=δ_0` on `P6`. Then `φ_*P=δ_0` on `C7`, and
```
F(P6,δ_0) = -log2 w_0(P6) = 2.23·log2(21) - 3·log2(9) = 0.2850928485 bits,
F(C7,δ_0) = 0    (max_b b_0=1, attained by e_0).
```
P4 requires `F(H,P) ≤ F(G,φ_*P)`, i.e. `0.2850928485 ≤ 0` — **FAILS by
+0.2850928485 bits**.

**Corner C4 witness:** `e_0∈C(C7)` (as used above, `w(C7)>1` and `QSTAB`/`STAB`
constraints hold), but `φ^*(e_0)=e_0∉C(P6)` because `max_{b∈C(P6)} b_0=w_0(P6)
=9^3·21^-2.23=0.8206887895<1` (exact `9^300<21^223`). Thus
`φ^*(C(C7))⊄C(P6)`.

---

## 6. Closure alone vs the other axioms

- **Closure alone does not imply P3/P4/normalisation.** The box corner
  `C_box(G)=[0,1]^{V(G)}` is tensor-closed with equality
  `C_box(G)⊗C_box(H)=C_box(G⊠H)`, satisfies `C_box(K1)=[0,1]`, C4 pullback invariance,
  P1 (`F=0`), P2 (`0≤0≤0+I`) and P4 (`0≤0`), but fails C3/P3:
  `C_box(K1⊔K1)=[0,1]^2` is strictly larger than the join
  `C_box(K1)(+)C_box(K1)=` simplex; `F=0` on `\bar K2` while P3 requires
  `h(1/2)=1`. So none of P3, P4 or disjoint-union splitting follows from tensor closure.
- **All P1–P4 jointly do imply closure.** By Vrana's bijection (Theorem 1.2 and
  Theorem 5.10/Prop. 5.4), `P1–P4` are equivalent to the full corner system `C1–C4`,
  which includes both tensor inclusions. Here P1 holds only for the concave half and
  P2/P3/P4 fail, so nothing forces the object's C2 closure. The `D_w QSTAB(G)^circ`
  factor is tensor-closed by itself (clique indicators multiply to clique indicators
  in `G⊠H`; `N(G⊠H)=N(G)⊗N(H)` makes `w` tensor-multiplicative), but intersecting
  with `STAB(G)^circ` and the local weights breaks C3/C4 and normalisation as shown.

---

## 7. Reproduction

```bash
cd runs/round2/po1_closedwalk_fcc/contrib/p2-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```
`output.json` contains the complete certificate: exact integer walk counts, `w` values,
exact power comparisons, LP point-mass maxima, CVXPY cross-checks, all witness residuals,
the homomorphism verification `phi_is_homomorphism=true`, and the closure/axiom logic.
No Round-1 file was modified; no `__pycache__` is left behind.
