# ROUND 5 NOTE — char7_probe (H22-026): the missing 0.034% cut, exact target, minimal missing lemma

2026-12-16 18:50 ET · seat dir `wave1/char7_probe/` · no commits · CPU only · no running jobs.

## 0. Cross-pollination read first
- `wave1/rep_tracial_quantum/ROUND5_TRAcial.md`: SCS eps=1e-4 n=4 point is INFEASIBLE (22/38 blocks
  negative, min eig −3.28e−4); 121.5245 is NOT a bound; tight SCS + CLARABEL still running. So no
  n=4 tracial number is usable yet.
- `wave1/spectral_architect/ROUND4_FOLLOWUP.md`: G27 control for mixed-LM PASSES; affineness needs
  (L) k↦logΨ_{d,k} convex (fails numerically at d=6) + (E) Ψ_{d,d}^{1/d}→Θ; falsifier: Θ_lo>3.2787 ⇒
  affineness dead. No new corridor move.
Nothing in either changes the char-7 picture: corridor unchanged.

## 1. The missing cut, restated exactly (three equivalent targets)

Current char-free proof (Round 4): take the optimal H_f(C7)=7/2 rep (s=2,d=7; C_v ↔ edge {v,v+1},
ΣC_v=2I, C_uC_v=0 for ±2,±3); the tensor construction gives O_idem(C7³) ≤ O_idem(C7)·H_f(C7)² =3·(7/2)²
= 36.75 (⇔ H_f(C̄7³) ≥ 28/3), and after two tensor steps the blocks are the 2×2 box sums
  T_{a,i,j}=P_{a,i,j}+P_{a,i−1,j}+P_{a,i,j−1}+P_{a,i−1,j−1},
with Σ_{a,i,j} rk T_{a,i,j} = 4 Σ_x rk P_x ≤ 147D (per-(i,j) C7-family bound Σ_a rk T_{a,i,j} ≤ 3D).

**Target (T-form).** Σ_{a,i,j} rk T_{a,i,j} ≤ (147 − 49/979) D = 146.949944 D.
Equivalently, with S_{i,j}:=Σ_a rk T_{a,i,j}≤3D the tube sums, the **deficiency form**:
  Σ_{(i,j)∈Z7²} (3D − S_{i,j}) ≥ (49/979) D = 0.050051 D   (avg 1/979 ≈ 0.00102 D per tube).

**Target (n=2 h.f. form).**  H_f^F(C7²) ≤ 35966/2937 = 12.245829  (tube 12.25; relative 1/2937).
Then O_idem(C7³) ≤ O_idem(C7)·H_f(C7²) = 3·35966/2937 = 35966/979. [product bound]
**Target (n=2 O_idem form).** O_idem^F(C7²) ≤ 10276/979 = 10.496425 (tube 10.5 = 3·7/2); then
O_idem(C7³) ≤ O_idem(C7²)·H_f(C7) = (10276/979)·(7/2) = 35966/979. Dual: H_f^F(C̄7²) ≥ 6853/1468.

**New structural inference this round (from the C5 analogue).** The C5³ pair factors identically:
O_idem(C5³) ≤ 3725/299 = O_idem(C5)·[3725/598] = 2·6.229097 (tube 2·6.25), i.e. a cut of H_f(C5²) from
6.25 to 6.229097. But O_idem(C5²)=5=α(C5²) is already EXACT (record), so the C5 improvement cannot
live in O_idem(C5²). **Hence the Step-1 cut is most plausibly a theorem of the form**
  **H_f^F(C_q²) ≤ (q/2)²·(1−1/N_q)**,  q=5: 6.229097 (6.25→, rel 1/299), q=7: 12.245829 (12.25→, rel 1/2937),
and the n=3 bounds follow by multiplying by O_idem(C_q). This is exactly where the title's
'2×2 box operator B on Z_q²' lives (the n=2 box IS 2×2 on Z_q²).

## 2. Minimal missing lemma (precise)

**M2 (n=2 fractional-Haemers improvement).** There exist s<d and matrices A_x∈F^{s×d}, B_x∈F^{d×s}
(x∈X=C7²) with A_xB_x=I_s and A_xB_y=0 whenever y−x∈{−1,0,1}²\{0} (non-adjacent in C7²) with
  d/s ≤ 35966/2937 = 12.245829  (equivalently a b-fold fitting of rank ≤ b·35966/2937; e.g. b=4 rank ≤48
  would already give 12 < 12.245829),  OR the dual rank inequality O_idem(C7²) ≤ 10276/979.
If M2 is proved with 7-integral weights, H_f^{F7}(C̄7³) ≥ 6853/734 = 9.33651 and D1 is closed at n=3
in the negative (no char-7 rise). NB: the reduced target constants carry no 7 in the denominator:
  10276/979 (979=11·89), 35966/2937 (2937=3·979), 6853/1468 (1468=4·367)
so the *values* are 7-adic integers; certificate weights are still unknown.

Everything else is routine; this is the only missing step. We could NOT derive it: no lower/upper
bound argument tried (rank subadditivity on box sums; rk P+rk Q≤D+rk(PQ); trace/tr-square consequences
of the inverse-box identity; adjacent-tube coupling; deficiency bounds) produced any positive deficit.

## 3. What the inverse-box identity gives (new, char-free; verified)

Repertoire from Round 4: W_y:=I−Σ_{Δ∈{0,−1}ⁿ}P_{y+Δ}, 2ⁿP_x=I−Σ_yσ(x−y)W_y (valid over Z, F7; verified
on n=1,2,3 colouring families). New consequences this round (`r5_polymatroid_check.py`):
1. **One-line char-free proof of O_idem(C7)≤3.** With A=Σ_{σ=+}W_y, B=Σ_{σ=−}W_y: M_x=A−B=I−2ⁿP_x has
   rank D ⇒ D ≤ rkA+rkB ≤ Σ_y rk W_y = qⁿD−2ⁿΣ_x r_x ⇒
   **Σ_x r_x ≤ ((qⁿ−1)/2ⁿ)·D**  (the 'polymatroid' consequence).
   n=1: 3D exactly → recovers O_idem(C7)≤3 without the record's H_f(C̄7)=7/3 route;
   n=2: 12D (vs tube 10.5D); n=3: 42.75D (vs tube 36.75D). So the identity alone is WEAKER than
   the tensor/tube bound for n≥2; it does not by itself give a new better bound.
2. Verified numerically on valid colouring families n=1,2,3 (D=3,8,20): identity exact, D≤Σ rk W_y, bound holds.
3. No other char-free consequence beyond 28/3 was obtained.

## 4. 7-adic status (unchanged)

The Step-1 certificate is irrecoverable (Round 4 search). The new n=2 reading explains the number but
does not give the proof. **H22-026: still UNRESOLVED.** Char-free floor stays 28/3=9.3333; the char-0
9.33651 and the threshold ϑ̄³=9.39281 remain unverified over F7.

## 5. Next
1. Prove M2: try a direct construction of a FracHaemersRep of C7² with d/s<12.25 (e.g. b=4 rank≤48), or
   the rank inequality O_idem(C7²)≤10276/979 via the 2×2-box inverse identity (where 'matrix-Fourier'
   lives). Then check the denominators for 7.
2. If no construction: record H22-026 as open with M2 as the exact missing lemma (this note fixes it).

Files: ROUND5_NOTE.md, r5_polymatroid_check.py (new); ROUND4.md, README.md, r4_*.py, results_r4.json (Round 4).