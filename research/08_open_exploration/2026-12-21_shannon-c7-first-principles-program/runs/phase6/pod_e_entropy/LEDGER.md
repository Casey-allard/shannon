# LEDGER (Phase 6) — Pod E, task-78

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `refuted`, `proved`, `exact`, `candidate`, `obstruction`, `lab`, `open`.
No finite/lab is a Theta bound. **EOH out of scope.** Phase-6 **refutes** prior
closed-window TRMI/RENYI status.

| ID | Item | Phase-6 results | Status |
| :--- | :--- | :--- | :--- |
| R1 | **TRMI(1/8) on closed `[u1,3/5]`** | **REFUTED** at n=3,s=u1: H={x0+2x1+3x2=0 mod7}, |H|=49, p=1/49 uniform on H, m=theta^{-3}; p in ker R_3∩Δ=Argmin_3(u1) (Fourier support {0}∪span(1,2,3), nonzero freqs have coordinate 3/4 zero-mode); exact Q(u1) check W^{⊗3}p=theta^{-3}1 all343; Delta=.0980115451, Lambda=.2547493210, I_q=3.1477486157, TRMI ratio .09341109195<1/8 (w5 interval [.09341085963,.09341112149], G<0); 8 stable lines same; 8/14 sampled rational n=3 face points violate; independent lead/w2/w5 verification | **refuted (exact global counterexample)** |
| R2 | **RENYI(3/2), RENYI-LP, S8, face floors on closed window** | at same counterexample: D_{3/2}=3.2740858587, 8nDelta=2.3522770830, ratio .7184530841<1; RENYI-LP fails (B_LP>=D_{3/2}>8nDelta); S8/alpha=2 fails; stronger H>=(9/8)(-lnm) fails; u1 face floors Delta=.09801<.1499077359, H=ln49<4.04751, q_x=.745251>.637805 all fail | **refuted on closed window** |
| R3 | **Prior status corrections** | phase2-5 "no certified-global in-window counterexample" overturned; conditional Theta<=3.3093664483 and phase4 conditional numbers not assertable on closed [u1,3/5]; phase5 u1-face entropy floor and "no face violation" false (sampling missed hyperplane vertices); w1/w3/w4 preliminary phase6 "no u1 violation" corrected in docs; w2 03 JSON stats fixed (Lambda .254749, I_q 3.147748) | **retracted/updated** |
| P1 | **Stationary class s∈(u1,1]** | phase-5 theorem stands: W_s invertible; unique uniform stationary p=7^{-n}1, m=(1+2s)^n/7^n; TRMI(1/8), RENYI(3/2), RENYI-LP proved all n with huge margins (TRMI ratio min .8394096; RENYI min 6.55574) | **proved (unaffected)** |
| P2 | **s=u1 face structure** | ker R_n = span(uniform)+tensors with ≥1 zero-mode factor (Fourier support {0} or some coordinate ±3); affine dim 7^n−5^n (2,24,218), kernel dim 7^n−5^n+1 (3,25,219); all face points global minimizers at u1; passing known points p1 .309380, p2 .206456, p1⊗p2 .240263, uniform .839410; hyperplane vertices n>=3 fail (.09341109); full-face floors false; no all-n classification/proof | **proved structure; full-face statement refuted; classification open** |
| K1 | **Boundary KKT n=1** | exhaustive all 127 supports ×11 rational s∈[u1,.6]: 15 exact KKT each, 0 violations; min TRMI .29152725 at s=3/5 (saddle support {0,1,2,3,4,5}, m=83/270 exact); s=u1 9 second-order KKT min .309380; s=1 15 KKT 14 violations outside window | **exact exhaustive** |
| K2 | **Boundary KKT n=2** | 40/40/40/39/39 distinct exact rational KKT at s=.56/.57/.58/.59/.60, 0 violations; min TRMI .19764613/.18488532/.17910182/.17210966/.16360081; S20 s=.6 .16360084 (RENYI 1.29770193, LP .66632711); anneal/support-swap/local searches no TRMI<1/8 (best .163601); S65 start .13532328; random supports s=.6 20000 trials → 3256 positive stationary, only 1 KKT (support40 m=.098182 offslack .001264 ratio .698015 passes); best positive-stationary ratio ~0 fails coverage; search missed p_H which is exact KKT at s=.6 with ratio .116945<1/8 | **exact/scanned subclass only; class refuted by p_H** |
| K3 | **Boundary KKT n=3** | 7/11/12 distinct exact rational KKT at s=.56/.58/.60, 0 violations; min TRMI .24356170/.17839816/.15331925; p* s=.6 .14528833 (RENYI 1.15320286, LP .51585673); S62 .1272978422 tightest among enumerated subclass excluding missed p_H (margin +.00229784; RENYI 1.00438962; LP .01176522); S65 .13718986; S62/S65 KKT only near s=.6 (off-slack negative at .598/.595/.59; weights negative .602/.605); 4000 random support-stationary tries → 163 positive stationary, 0 KKT, best ratio .049791 fails coverage; anneal/support-swap 5000 proposals around S62/S65/p* → 0 new KKT; random small supports 2500 size2-15 → 0 KKT; search missed p_H which is exact KKT at s=.6 with ratio .116945<1/8 | **exact/scanned subclass only; class refuted by p_H** |
| K4 | **Boundary KKT n=4** | random small supports 600 size2-10 → 0 KKT; products pass; no exact rational counterexample in searched set; p_H tensor-square products are KKT? (not claimed); global open | **negative search; class refuted via n=3 p_H** |
| K5 | **Independent-set Δ=0 KKT barrier** | proved uniform on independent S, |S|=k: Delta=0, I_q=ln k>0; KKT coverage sum => k(1+2s)^n>=7^n. Window: n1 k>=3.182>alpha1=3; n2 k>=10.124>alpha2=10; n3 s=.6 k>=32.213 ⇒ only k=33 possible, all 1016 Aut(C7^3)-orbits of 33-codes fail coverage (best min coverage .6<1); n4 k>=102.495 ⇒ only k∈{107,108} possible unresolved; no independent-set KKT in window n<=3 | **proved barrier; n=4 open** |
| K7 | **All-KKT/SOSC refutation for s>u1 (hyperplane p_H)** | uniform p_H=1/49 on H is boundary KKT for all s∈[u1,.6], m_H(s)=(1+2s^3)/49; at s=3/5 exact rational m=179/6125, Wp=m on all 49 H states, off-support min Wp=192/6125 (slack 13/6125), strict SOSC (tangent min eig .6108); TRMI ratio .116944948<1/8, RENYI D=3.1805392, 8nDelta=2.8725765, ratio .903173<1, RENYI-LP fails; along s=.556→.6 TRMI ratios .093924,.095906,.098416,.116945, RENYI .72245,.737922,.818171,.903173; all-KKT/SOSC TRMI fails on (u1,~.614], RENYI/LP through ~.626 | **refuted (all-KKT/SOSC)** |
| G1 | **Global certification** | unchanged phase5: K1 n=2 exact rational m>=92765173/10^9=.092765173 (gap .000491897, .52746%); K1 n=3/KKT-MILP incomplete; KKT-MILP 20s B1a incumbent .093257070168 dual .09276517 gap .0052747; case A H40 not ruled out (DNN .101101859, FISTA .103866731, threshold .102848412); p*, n=2 s<1, n=4 OPEN; outside-window n2 crystals s=.70-.95 fail TRMI .0607-.0616/RENYI .486-.492, s=1 crystals fail | **partial/unchanged** |
| A1 | **Audit (w5)** | phase-6 PTC harness PASS 10/10 checks; independently exact-verified counterexample over Q(u1) + rigorous intervals; verified Fourier/zero-mode characterization, independent-pair failure example, face dim correction; phase-5/K1 consistency | **audit PASS** |
| A2 | **Other proof-route obstructions (carried)** | S62 blocks S8/alpha=2, H>=(9/8)(-lnm), waterfill, conditional-Rényi, cap+collision; PSD W_{s^{3/2}} weak; spectral gap0/reducible; no MTP2 (0/5040); non-crystallinity product-vs-code closed; product induction fails; symmetry averaging invalid | **negative results** |

## Verdict

- **TRMI(1/8) is refuted on the closed stated window `[u1,3/5]`** by an exact
  rational/algebraic global minimizer at n=3,s=u1 (ratio .0934110919<1/8);
  RENYI(3/2), RENYI-LP, S8 and u1-face floors refuted there too. Conditional
  Theta numbers from the closed-window framework cannot be asserted.
- **Narrowed open target:** TRMI(1/8)/RENYI(3/2) on `(u1,3/5]` for **global
  minimizers only**, or weakened beta at u1 (<=.0934110919). All-KKT/SOSC
  strengthening is refuted for s>u1 by hyperplane p_H (exact rational at s=.6:
  TRMI .116944948<1/8; strict SOSC; non-global). Global minimizers on (u1,3/5]
  remain open; all known global candidates pass (p* .145288 at .6 etc.). S62
  `.1272978422` is tightest among enumerated local/global-candidate KKT
  excluding p_H; no proof.
- Stationary class s∈(u1,1] remains proved; global certification unchanged; no
  Theta(C7) bound; corridor unchanged; EOH out of scope.
