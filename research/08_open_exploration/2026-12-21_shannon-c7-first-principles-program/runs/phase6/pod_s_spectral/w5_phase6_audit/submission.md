# w5_phase6_audit — Phase 6 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-80** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only
`runs/phase6/pod_s_spectral/w5_phase6_audit/`; prior dirs read-only.

## Deliverables
`README.md`, `submission.md`;
scripts `paley13_cert.py`, `rho2_cert_verify.py`, `phase6_audit.py` (+ copied
read-only helpers);
outputs `paley13_cert.json`, `rho2_cert_verify.json`, `verify_phase6_audit.json`
+ logs.

## 1. Paley13 independently certified
- P13=Cay(F13,QR), QR={1,3,4,9,10,12}; 13 vertices, 39 edges, degree6,
  SRG(13,6,2,3); self-complementary via x→2x; vertex-transitive.
- **α(P13)=3:** B&B exact; witness {0,2,7}; Hoffman √13<4.
- **θ(P13)=√13 exact:** vertex-transitive self-complementary identity
  θ(P13)θ(P13bar)=13 with θ equal ⇒ θ²=13; SDP check CLARABEL
  `3.6055512991`, SCS `3.6055598129` vs √13=`3.6055512755`.
- **α(P13²)=13 exact:** 13-set `{(x,2x mod13)}` has 0 conflicts among 78 pairs;
  θ(P13²)=θ(P13)²=13 by vertex-transitive strong-product multiplicativity
  ⇒ 13≤α≤θ=13. w2's separate 13-vertex index witness
  `[2,20,38,43,61,66,84,102,107,125,130,148,166]` independently checked:
  13 distinct, **0 conflicts**; w2 MILP status0 alpha13.
- **ρ₂(P13):** w2 SCS numeric `3.00000000006216`; w2 rigorous P13 certificate
  reported U=`3000053/1000000=3.000053`, C_lower=`1.4443934088` (their
  `exact_LDL_ok=true`; rational matrices not persisted, so we did not
  independently re-run the 53×53 LDL). Numeric ratio 13/3²=1.44444444;
  conservative **R≥1.4443934>5/4**.

## 2. w1 rigorous ρ₂(Q)<4.0987803 certificate — independently fully verified
`outputs/rho2_cert_verify.json` **PASS**:
- **Exact rational LDL^T PD** independently recomputed for all 25 integer dual
  blocks (D=100000, eps=10), 13×13 + 24×24×24 over Q.
- **Trig enclosures independently checked:** each cos interval contains a root
  of `8x³+4x²−4x−1` (sign change, disjoint roots); sin positive and exact
  squared bounds `s_lo²≤1−c²_hi`, `s_hi²≥1−c²_lo`.
- **Wc and all 55 Wv rows recomputed** from Zints + Q orbit incidence, exact
  match with certificate.
- **Interval re-eval exact:** D=40001/10000; residual abs-sum exact; **U_hi =
  6750619937254401339278936914885698946979039/
  1661534994731144841129758825350430720000000 = 4.062881587604917**;
  matches certificate; <4.0987803.
- **Weak duality checked:** PSD gives D+Σx_vT_v≥0; r=c+T; c·x≤D_hi+
  Σ|x_v|max(|r_lo|,|r_hi|)=U_hi. **|x_v|≤1 justified:** moment matrix PSD;
  |U|=1,2 via [[1,μ_U],[μ_U,μ_U]]⇒0≤μ_U≤1; |U|=3,4 split U=A∪B with
  |A|,|B|≤2, principal minor [[μ_A,μ_U],[μ_U,μ_B]] PSD ⇒ |μ_U|≤1.
- Exact corollary: `(5/4)U²=20.637…<21`; **C_lower=21/U² =
  57974669313040735814451949243127013800589315366231247063365203479914086400000000000000/
  45570869537256617474936505525012259545677920679611752711857670147371070537744305363521
  = 1.272187033114287 > 5/4**.

## 3. w4 independent certificate cross-check
- Exact rational LDL PD independently confirmed on its 25 blocks (D=100000,
  shift2).
- Objective hi + residual sum exact = U_hi=`200610879565423044961/
  50000000000000000000`=`4.012217591308461`<4.0987803.
- `(5/4)U²=20.1223625<21`; **C_lower=1.304518790971574 >5/4**, and also
  **>θ(Q)/4=1.304188688185** (exact bracket), so even the old sufficient
  theta-separation window C<θ(Q)/4 is below H3's necessary lower bound (using
  w4's reported residual enclosure; w4 verification.json verified=true; our
  LDL+final arithmetic checked; w4 residual intervals not re-derived from
  scratch).
- **Pod V c7-v-w1 independently PASSED both w1 and w4 certificates**
  (`rho2_certificate_audit.json`, verdict=true), matching our numbers and
  residual re-evaluations.
- **Stronger exact w4 consequence:** `C>=21/U2²=1.304518790971574>θ(Q)/4`;
  with ρ₂(Q)≥4, `C·ρ₂(Q)≥4C≥5.218075163886295>θ(Q)=5.216754752740532`.
  Since H3 gives `F2(Q)<=C·ρ₂(Q)`, this upper bound is already >θ(Q), so H3
  with this certificate cannot yield `F2(Q)<θ(Q)`. H3 itself stays open.

## 4. H3 correction rigorous
`(4.0987803)²=1679999994766809/100000000000000=16.79999994766809<84/5=16.8`.
Both w1 U=4.06288159 and w4 U=4.01221759 <4.0987803. If H3 held with C≤5/4:
`21≤α(Q²)≤ρ₂(Q²)≤Cρ₂(Q)²≤(5/4)U²<21` — contradiction. **H3 C≤5/4 is
rigorously FALSE**; any H3 C must be ≥1.272187 (w1 fully checked) or ≥1.304519
(w4 reported). H3 finite C remains open; no all-n Theta bound; no finite-only
C7 claim.

## 5. Anchors re-run
C5 α=2, θ=√5; C7 α=3, θ=3.317667207…; G27 α=6, rank_Q(I−A)=7 mod-prime,
θ=9, H_f≤7; Q α=4 (735 independent 4-sets, no 5-extension, witness), ω=8,
θ(Q)=θ(C7)^3/7=5.216754752740532…; all pass, discrepancies list empty.

## Discrepancies / tolerances
- w2 P13 rho2 SCS `3.000000000062` numerical; theta SCS +8.5e-6 over √13
  (CLARABEL +2.4e-8). w2's reported exact P13 dual U=3.000053; not re-LDL'd by us.
- w1 numerical primal 3.9999999895 below α=4 is prior tolerance noise; rigorous
  certificate uses PSD/dual only, U=4.06288 (weaker than w4's 4.01222; both valid).
- w2 min_eig_float −2.2e-7 is float noise; exact LDL reported true.
- No contradictions; no finite-only C7 claim.
