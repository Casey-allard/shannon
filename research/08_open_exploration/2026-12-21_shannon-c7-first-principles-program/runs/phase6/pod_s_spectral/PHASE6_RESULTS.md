# Pod S — PHASE 6 RESULTS (task-80, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase6/pod_s_spectral/`. **Status:** Phase-6 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..5 inputs read-only.

**Targets:** (1) rigorous exact rational/interval PSD certificate
`ρ₂(Q)<4.0987803` to refute H3 with `C≤5/4`; (2) a general finite H3
constant; (3) continue Paley13 audit. `Q=Q_H=Q_{<(1,2,3)>}` (49v, 637 edges,
26-regular, `α=4`, `θ(Q)=5.216754752740535=θ(C7)³/7`, `α(Q²)≥21`).

---

## 1. Bottom line — H3 C≤5/4 is now RIGOROUSLY REFUTED

Two independent exact rational/interval dual certificates prove
`ρ₂(Q)≤U<4.0987803`:

- **w1 certificate:** `ρ₂(Q) ≤ U₁ = 6750619937254401339278936914885698946979039 /
  1661534994731144841129758825350430720000000 = 4.0628815876049171...`.
  All 25 Fourier blocks `Z_b=Zint_b/100000+10/100000·I` are **strictly positive
  definite over Q** by exact `Fraction LDL^T` (all pivots >0); coefficients
  rebuilt symbolically over `{1, cos(kθ), sin(kθ)}` with exact rational
  interval enclosures of `cos(2πk/7)` (120 bisection steps on
  `8c³+4c²−4c−1=0`, width 7.5e-39); exact Fraction interval residuals give
  `U₁ = D_hi + Σ|r_v|`; `03_verify_certificate.py` recomputes and reports
  `ALL_PASS: true`; `(5/4)U₁²=20.6337584936<21`; exact rational
  `C ≥ 21/U₁² = 1.272187033114287... > 5/4`.
- **w4 independent certificate:** `ρ₂(Q) ≤ U₂ = 200610879565423044961 /
  50000000000000000000 = 4.0122175913084609...`. Independent 25-block
  translation-Fourier rebuild; rational dual matrices `Z_b=N_b/100000+2/100000·I`;
  all blocks exact rational LDL PD (all 589 pivots positive, min ~6.67e-6);
  coefficients as exact integer combinations of cos/sin, rational interval
  enclosures via rational Machin π + Taylor remainder; dual objective exactly
  `[200001/50000,200001/50000]`; residual bound
  `609879565423044961/50000000000000000000=0.0121975913`; independent verifier
  reproduces `U₂` exactly; `(5/4)U₂²=20.1223625000<21`.
- **Pod V audit:** `c7-v-w1` independently PASSED both certificates (own code).
- **w5 independent audit:** `verify_phase6_audit.json` pass=True, discrepancies
  []; exact LDL, trig enclosures, residuals, U, contradiction chain all
  reproduced; anchors C5/G27 verified.
- **Exact contradiction:** verified 21-point independent set in Q²
  (`α(Q²)≥21`; 210 pairs, 0 conflicts; checked by lead/w1/w2/w4/w5/Pod V).
  If H3 held with `C≤5/4`:
  `21 ≤ α(Q²) ≤ ρ₂(Q²) ≤ (5/4)ρ₂(Q)² ≤ (5/4)U₁² = 20.63376 < 21`
  (or with `U₂`: 20.12236<21), contradiction.
  **Hence H3 with any `C≤5/4` is rigorously FALSE** (not merely numerically
  contraindicated). The Phase-5 caveat is removed for C≤5/4.

## 2. Stronger consequence from the sharper w4 certificate

Using `U₂=4.0122175913084609`:
`C ≥ 21/ρ₂(Q)² ≥ 21/U₂² = 52500000000000000000000000000000000000000 /
40244725000012669432668681210969027491521 = 1.3045187909715739...`,
which is **strictly greater than `θ(Q)/4=1.3041886881851337...`** (margin
0.0003301). Since `ρ₂(Q)≥4`, any H3 constant satisfies
`C·ρ₂(Q) ≥ 4C ≥ 5.21807516 > θ(Q)=5.21675475`. Therefore **no H3 constant
can yield `F₂(Q)≤Cρ₂(Q)<θ(Q)` from the n=1 Fekete bound** — the Phase-4
conditional route is rigorously dead for every H3 constant, not only C≤5/4.
(**H3 with some larger finite C remains OPEN**; this says nothing against
`F₂(Q)<θ(Q)` via n≥2 bounds.)

## 3. Paley13 audit (w2, w5) — rigorous H3 lower bound C≥1.4443934

- Definition verified: Paley(13)=Cay(F13, QR), QR={1,3,4,9,10,12}=±{1,3,4};
  13 vertices, 6-regular, 39 edges, SRG(13,6,2,3), self-complementary.
- **`α(P13)=3` exact:** independent triple `[0,2,7]`; exhaustive all 715
  4-subsets contain an edge (also w5 branch-and-bound: bnb_alpha=3, nodes=15,
  Hoffman upper floor 3).
- **`θ(P13)=√13` exact:** vertex-transitive + self-complementary + Lovász
  identity `θ(G)θ(Ḡ)=|V(G)|`; SDP CLARABEL 3.6055512991/SCS 3.6055598 vs
  √13=3.6055512755. Thus `θ(P13²)=13`.
- **`α(P13²)=13` exact:** explicit 13-set witness (w2:
  `[2,20,38,43,61,66,84,102,107,125,130,148,166]`); all **156 pairs
  0 conflicts**; upper bound `α≤θ(P13²)=13`; exact HiGHS MILP status 0 optimal
  (81 s). w5 independently verified a 13-set witness (78 pairs 0 conflicts) and
  alpha≤theta² sandwich. Hence `ρ₂(P13²)=13` exactly (α≤ρ₂≤θ).
- **Rigorous `ρ₂(P13)` upper:** w2 level-2 SDP (basis 53, 3 invariant
  variables/27 orbit dual variables); rounded dual over Q with orbit objective
  fixed to 3, 4 variables solved exactly over Q so stationarity `Ay=−c` holds
  with zero rational residual; add `δI, δ=1e-6`; exact rational LDL all 53
  pivots positive; weak duality + `|μ_U|≤1`:
  **`ρ₂(P13) ≤ 3000053/1000000 = 3.000053`** exact rational.
- Therefore rigorously:
  **`R(P13,P13)=ρ₂(P13²)/ρ₂(P13)² ≥ 13/(3000053/1000000)²
  = 13000000000000/9000318002809 = 1.4443934087598571...`**.
  (Numerical `ρ₂(P13)=3.0000000188` gives 13/9=1.4444444; conservative
  ρ₂≤3.01 gives 1.43486.) w5 audit agrees.

## 4. Paley family theorem and new (numeric) best lower bound (w3)

- **Theorem (w3):** for Paley `P_q`, prime `q≡1 mod 4`,
  `Θ(P_q)=θ(P_q)=√q` (self-complementary/vertex-transitive + non-square-slope
  line codes in `P_q²` give `α(P_q²)=q`; sandwich `q≤α≤ρ₂≤θ(P_q²)=q`).
  Verified line codes conflict-free for q=13,17,29,37; α(P_q) exact by HiGHS.
- Invariant SDP values (numerical SCS; not yet rational-certified):

| q | α(P_q) exact | α(P_q²)=ρ₂(P_q²) | ρ₂(P_q) numeric | R=q/ρ₂² numeric | conservative R | Θ/ρ₂ |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 3 | 13 | 2.99999999988 | 1.444444 | 1.443482 | 1.20185 |
| 17 | 3 | 17 | 3.000000000008 | **1.888889** | 1.887630 | 1.37437 |
| 29 | 4 | 29 | 4.003817240 | 1.809046 | 1.803471 | 1.34501 |
| 37 | 4 | 37 | 4.018854971 | **2.290852** | **2.289547** | **1.51356** |

- **Best rigorous certified lower bound: `C≥1.4443934` (Paley13, w2 exact
  rational LDL).** Best numeric: `C≥2.290852` (Paley37; conservative 2.289547
  with ρ₂≤4.02), pending independent rational dual certification of
  ρ₂(P37)≤4.02 (and P17≤3.001, P29≤4.02). If certified, Paley37 supersedes
  Paley13/Q/C5² as the best H3 lower-bound witness.
- Note Paley37 has `Θ/ρ₂=1.51356`, beating G27's 1.5 (but both ≤ C lower
  bounds still small).

## 5. General finite H3 constant: still OPEN (w3 + Phase5)

- Phase-5 proved size-dependent bound stands:
  `R(G,H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))≤min(|G|,|H|)`.
- Necessary condition: constant H3 ⇒ `Θ(G)≤Cρ₂(G)` for all G ⇒
  `C≥sup_G Θ(G)/ρ₂(G)`. Current lower bounds: exact `5/4` (C5²), exact
  `1.4443934` (Paley13 certified), numeric `2.290852` (Paley37), etc.
- **Paley conditional falsifier:** if `ρ₂(P_q)=o(√q)` along a Paley sequence,
  then `Θ(P_q)/ρ₂(P_q)=√q/ρ₂(P_q)→∞`, refuting every finite constant. Numeric
  `ρ₂(P_q)/√q=0.832,0.728,0.743,0.661` for q=13,17,29,37 — not a proof.
  Known clique bound `α(P_q)≤√(q/2)+1` gives only `q/α²≳2`.
- **α=2 complements/Mycielski:** for `G=H̄`, H triangle-free (α(G)=2),
  `α(G²)=ω(H∨H)≤R(3,3)−1=5`; Mycielski complements `M_k` attain 5 exactly
  for all k with `ρ₂(M_k)=2`, so `R(M_k,M_k)≥5/4` but n=2 cannot improve
  further. Higher powers relate to multicolor triangle Ramsey `R_n(3)` (grows
  superexponentially), no fixed-H growing lower bound proved; whether
  `sup{Θ(G):α(G)≤2}<∞` is a known open question (Alon ISIT 2009;
  Xu–Radziszowski). Other α=2 vertex-transitive complements (Clebsch,
  Hoffman–Singleton, Gewirtz) similarly capped at R=5/4 at n=2.
- **Universal finite C remains OPEN** — no proof, no unbounded family.
  Exact missing lemma: universal rounding/conditioning from G⊠H degree-4
  pseudoexpectations to factor pseudoexpectations with product objective ≥O/C,
  or a family with `Θ(G)/ρ₂(G)→∞`.

## 6. Calibration and files

C5: α=2, θ=√5, ρ₂=2, ρ₂(C5²)=5 ⇒ C≥5/4. G27: α=6, θ=9, H_f≤7. Q:
α=4, ρ₂∈[4,4.0122176], θ=5.21675475. Q²: α≥21. Corridor unchanged.
Files: `lead/(PHASE6_STATUS_NOTES.md,scripts/phase6_corollaries.py,
outputs/phase6_corollaries.json)`, `w1_rho2_interval_cert/`,
`w2_paley13_audit/`, `w3_h3_general/`, `w4_independent_cert/`,
`w5_phase6_audit/`. **No finite-level number is claimed as a Θ(C7) bound.**
