# POD_REPORT.md — Pod A: nonconic algebraic/combinatorial invariants for Θ(C₇)

| Field | Value |
| :--- | :--- |
| Pod | `pod_a_algebraic` (`c7-pod-a`) |
| Campaign / phase | `2026-12-21_shannon-c7-first-principles-program`, phase 0 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-50` (owned by `c7-pod-a`) |
| Headcount | **6** = lead `c7-pod-a` + 5 direct workers `c7-a-w1..w5` (no extras) |
| Roster | `ROSTER.json` (verified 6/6; every member dir has README, submission.json, scripts/, outputs/) |
| Status | **Phase 0 complete — no admissible all-n invariant with F(C7) < θ(C7) found; exact collapses and a sharp missing lemma recorded.** |
| Certified corridor (unchanged) | `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=7cos(π/7)/(1+cos(π/7))=3.3176672073940954` |

## 0. One-screen verdict

1. **No breakthrough.** No Pod A object produced a rigorous all-n upper bound
   `F(C7) < θ(C7)`, no all-n lower construction, and no collapse theorem that
   identifies Θ(C7) with a computable value.
2. **Strongest rigorous finite-level datum (lead L1).** The PSD box-secant rank
   `r_+(C7²) ∈ [9,10]` (α(C7²)=10 exact; verified rank-10 PSD sign witness
   with max non-edge dot −0.016348579 and λ_min=−2.66e-15). Hence
   `Φ_box(C7²)=1+r_+ ∈ [10,11]` and
   `Φ_box(C7²)^{1/2} ≤ √11 = 3.3166247903554 < θ(C7) = 3.3176672073940954`
   (gap `1.042417038696×10⁻³`). **Finite-level only.**
3. **Exact obstruction of the box-secant route.** `r_+(C7)=2` (regular polygon)
   but `α(C7²)=10` forces `r_+(C7²) ≥ 9 > 2²`; even
   `1+r_+(C7²) ≥ 10 > 3² = (1+r_+(C7))²`. The Kronecker product fails because
   on a pair non-adjacent in both coordinates `(X⊗Y)_{(u,u'),(v,v')}=X_uvY_u'v'>0`
   (product of two negatives). At `n=3`, α(C7³)=33 gives `r_+≥32`, and the
   prior rank-41 block witness gives `Φ_box(C7³)^{1/3}≤42^{1/3}=3.4760>θ`.
   The candidate all-n closure is
   `Θ_box(G)=liminf_n (1+r_+(G^{⊠n}))^{1/n} ≥ Θ(G)` (proved); its power law
   `r_+(C7^{⊠2k})≤11^k−1` is **open**.
4. **Integrality obstruction (meta).** Any integer-valued `F≥α` has
   `F(C7) ≥ 4 > θ(C7)` (since `α(C7)=3`), and on C5 either `2<√5` (invalid) or
   `≥3>√5`. Hence the strict branch **must** use a genuinely
   fractional/irrational nonconic invariant; integer minrank/rank/orthogonal-rank
   objects cannot work.
5. **Collapse map (all proved or exact finite calibration, see LEDGER):**
   - association-scheme/coherent-configuration Delsarte LP `≥ θ'(C7^n) ≥ θ(C7)^n`;
     translation/discrete LP `=θ^n` numerically to n=8;
   - semisimple-algebra inner rank `≥ H_f^C(C7)=7/2>θ`; group algebras `≥minrank_C=4`;
   - Q-valuation translate rank `τ_d=(q−2)^d` for all d and all rational weights:
     C7 `5^d`, C5 `3^d`;
   - fractional clique cover `θ_f`: C5 2.5, C7 3.5, G27 9;
   - `α`-weighted cover `κ≡α` (not submultiplicative: 9<10);
   - Gowers `U²`=Delsarte=θ; tropical rank integer `≥5` (C7);
   - sign-restricted theta (X_ij≥0 on non-edges) stays θ on C5,C7,G27;
     X_ij≤0 collapses to 1;
   - Schatten-p fitting `F_p→minrank_C(C7)=4` and fractional block `G_p→H_f=7/2`
     as p→0⁺; numeric C7 values ≥5.57 (F_p) / ≥3.55 (G_p) for tested p;
   - hard-core partition function is supermultiplicative (`C5²` λ² coefficient
     200>35) and not an upper bound; Shearerized clique-cover closure collapses
     to `θ_f=3.5`.
6. **Surviving sharp obligations** are in `BLOCKER.md`: box-secant power law;
   cyclotomic Fourier-support bound `|supp ĥ1_I|≥c^n` with `c>7/θ=2.109916`;
   Schatten-p infimum below θ; a non-fitting/non-polynomial tensor/hypergraph
   invariant `Q̃<pr̃`; a nonlinear tensorizing entropy defect.

## 1. Admissible-object frame and calibration anchors

An upper-bound invariant `F` needs (N) `F≥α` (or `F≥Θ`), (M) monotonicity
(induced-subgraph monotone suffices for all Pod A objects), (S)
`F(G⊠H)≤F(G)F(H)` (or a capacity-closure definition). Calibration quartet:
`C5`: `α=2`, `α(C5²)=5`, `Θ=θ=√5`; `C5²`: `α=5`; `G27=SRG(27,10,1,5)`:
`α=6`, `θ=9`, Haemers `minrank=7`; `C7`: `α=3`, `α(C7²)=10`, `α(C7³)=33`,
`θ=3.3176672073940954`.

All anchors were **independently re-derived** by `c7-a-w5`
(`agents/c7-a-w5/outputs/part_b_verification.json`): exact enumeration /
row-transfer / MILP for α(C5), α(C5²), α(C7), α(C7²); an explicit size-33
zero-conflict witness plus an exhaustive upper bound ≤33 for α(C7³) (slice
trap; 60,760-vertex `five_adj` graph with no closed odd walk of length 3/5/7
eliminates M=35; four dihedral profiles at M=34 have 0 valid transfer hits);
CLARABEL θ vs closed form to ≤1e-11; `minrank(G27)=7` by SVD, exact rational
rank/factorization, and rank mod p=2,3,5,7,11. `c7-a-w5` also rechecked
`c7-a-w1..w4` read-only: all PASS (`sibling_rechecks.json`).

## 2. Members and headline contributions

| member | topic | headline result | verdict |
|---|---|---|---|
| `c7-pod-a` (lead) | box-secant capacity; calibration map | `Θ_box` closure; exact `r_+(C5)=r_+(C7)=2`; `10≤Φ_box(C7²)≤11` with `√11<θ`; sign-θ collapse; `R_PSD(C5)=3, R_PSD(C7)=4`; integer obstruction | no all-n bound; MSL open |
| `c7-a-w1` | PSD sign-rank/box secant | `α≤1+r_+`; submultiplicativity fails at C7² (rank budget 9 vs tensor 4/affine 5/Schur 8); `Φ_op(C7)≥10/3>θ`; PSD rank-3 contraction escape falsified (`m*=−0.049515566` dual certificate); Schur-polynomial no-go; spectral box-θ variants =θ | exact obstruction, no sub-θ |
| `c7-a-w2` | association scheme / group algebra / cyclotomic | scheme LP `≥θ^n` (proved; LP=θ^n n≤8 numerically); semisimple inner rank `≥7/2`; `K_1=3, K_2=10` (M=11,12 MILP-infeasible, float caveat); full-support lemma `7\mid|I|`; `Λ_n=floor(θ^n)` n≤6 | collapses + finite-level arithmetic |
| `c7-a-w3` | hypergraph/Q-valuations/polynomial | all-d weighted Q-valuation floor `τ_d=(q−2)^d` (C7 5^d, C5 3^d); `θ_f` 2.5/3.5/9; `κ≡α` non-multiplicative; `U²`=θ; tropical rank ≥5 | valid all-n bounds all above θ |
| `c7-a-w4` | finite-field / Schatten rank families | new multiplicative `F_p,G_p,H_p`: `α≤`, monotone, submult; `F_p→4`, `G_p→3.5`; explicit odd-cycle fractional witness `H_f(C_q)≤q/2`; refutes anisotropic orthogonal rank (asymptotic closure `≥H_a≥H_f=7/2`), noncommutative rank, stable/effective rank | new objects, values above θ |
| `c7-a-w5` | combinatorial / entropy + verification | `θ_f=3.5` wall; `χ_f` fails normalization (7/3<3); Körner→θ_f; Marton=log θ; FI-4 θ-strength; N1 collapse, N2 refuted; **all anchor verifications PASS incl. α(C7³)=33** | no improvement; verification complete |

## 3. Lead object L1 in one place

```
r_+(G) = min{rank X : X ⪰ 0, X_ii>0, X_ij<0 ∀ non-edges ij (i≠j)}
Φ_box  = 1 + r_+
Θ_box(G) = liminf_{n→∞} (1 + r_+(G^{⊠n}))^{1/n}        (capacity closure)
```
- **Laws.** `α≤1+r_+` proved (PSD with strict negative off-diagonals has
  nullity ≤1; Perron–Frobenius on `I−B`). Induced-subgraph monotone.
  Submultiplicativity **fails** (C7²). `Θ_box≥Θ` proved termwise.
- **Values.** `r_+(C5)=r_+(C7)=2` exact; C5² `r_+=6` (w1 witness +
  prior exact pin); C7² `r_+∈[9,10]` ⇒ `Φ_box^{1/2}∈[√10,√11]`, upper end
  `<θ`; C7³ `r_+∈[32,41]` ⇒ `Φ_box^{1/3}≤3.4760>θ`; G27 numerical `r_+=8`.
- **Missing lemma (MSL).** `∃ c<θ(C7)` and infinitely many n with
  `1+r_+(C7^{⊠n})≤c^n` (sharp target `c=√11`, i.e. `r_+(C7^{⊠2k})≤11^k−1`).
  Falsifier: `liminf_n (1+r_+(C7^{⊠n}))^{1/n} ≥ θ(C7)`.
- **Why it is not enough:** the only finite-level beat is n=2; n=3 already
  exceeds θ; no sign-preserving tensor construction exists (Kronecker sign
  `(−)(−)>0`), and the natural closure `Φ_op` overkills (`≥10/3`).

## 4. Honesty / status

- All finite-level values are laboratory data; **none is claimed as a Θ bound**.
- The finite box-secant beat relies on a floating-point PSD sign witness
  (λ_min −2.66e-15, rank 10, integer-rounded Gram has max non-edge −15539 and
  rank 10 mod 1000003, per w1) — recorded as **computer-assisted**, not a
  formal proof.
- `K_2=10` (w2) is a floating-point MILP infeasibility of M=11,12; exact
  rational certificate pending; finite-level only.
- Numerical SDP/LP values are identified as such; exact MILP/LP/rank
  computations carry their receipt paths.
- All writes stayed under `runs/phase0/pod_a_algebraic/`; no git, no installs,
  no protected/old paths, no `__pycache__`; all runs used
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 5. Artifacts

Pod root: `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`.

Member dirs (each: `README.md`, `submission.json`, `scripts/`, `outputs/`):
`agents/lead/`, `agents/c7-a-w1/`, `agents/c7-a-w2/`, `agents/c7-a-w3/`,
`agents/c7-a-w4/`, `agents/c7-a-w5/`.

## 6. Reproduce

```
cd <repo root>
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
for s in agents/lead/scripts/*.py agents/c7-a-w5/scripts/part_b_verifier.py; do $PY -B -W error "$s"; done
# per-member deterministic scripts are listed in each member README.md
```
