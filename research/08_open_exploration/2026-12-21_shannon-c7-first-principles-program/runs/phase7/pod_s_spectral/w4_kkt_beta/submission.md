# Submission — c7-pod-s/c7-s-w4, Phase 7 (task-85)

**Scope:** `runs/phase7/pod_s_spectral/w4_kkt_beta/` only. Prior dirs read-only.

## KKT analysis and hyperplane family

- Stationary class: for `s∈(u1,1]` W_s invertible ⇒ unique full-support stationary = uniform with ratio ≥.8394 on window.
- Exact boundary-KKT hyperplane family `p_H` uniform on `H={x0+2x1+3x2=0}` (|H|=49,n=3):
  `m_H(s)=(1+2s³)/49`, `E_q[a]=6s³/(1+2s³)`, `Λ=2s³/(1+2s³)`, `nΔ=log(1+2s³)`, `I_q=E_q[a] log s + log(49/(1+2s³))`.
  Exact KKT verified at rational s=.56,.57,.58,.59,.6 with off-support slacks `.0002364,.0007063,.0011773,.0016494,.0021224` and ratios `.0959062,.1009607,.1061538,.1114829,.1169449`. At `u1` it is exact global/stationary (`W^{⊗3}p=θ^{-3}1`, residual 1.4e-17), ratio **.0934110919470124**. Grid confirms KKT on [u1,.6], ratio increasing.

## KKT constant cap vs targets

- Minimum recorded KKT/window ratio: **.0934110919** (p_H, u1; inf as s→u1+). Other minima: n1 .291527, n2 .163601, n3 scanned .153319, p* .145288, S65 .137190, S62 .127298.
- Outer-window n2 crystals at s=.70-.95: ratios .0607058-.0616311 (<1/16) but outside `[u1,3/5]`.
- Any KKT-universal β on closed window or `(u1,.6]` ≤ **.0934110919**. Thus KKT-only TRMI(1/8) refuted; **β=1/16=.0625 is not contradicted by known points** (margin .0309111).
- KKT-only proof assessment: not logically excluded for β=1/16 (or β<.093411), but blocked by possible code-supported KKT points: independent support S with coverage `Σ_{y∈S}s^{a(z,y)}≥1` gives uniform p exact KKT with Δ=0, ratio=0 ⇒ any β>0 fails. Averaging requires `|S|≥(7/(1+2s))^n`; at u1 RHS=θ^n impossible since α(C7^n)<θ^n, but for s up to .6 RHS rate falls to 3.1818^n, compatible with known code rates >3.2588^n; outside-window crystals confirm such KKT exist above window. No KKT-only proof found; global optimality not formally necessary for 1/16 but a covering/no-crystal theorem beyond stationarity is required.

## Entropy/stationarity bounds

Universal: `H≥L` (m≥Σp²≥e^{-H}), `I_q≤L`, `I_q≤H`, `I_q≤n logθ`; hence
`R=(H-L)/I_q ≥ H/L−1`. Sufficient KKT lemma: **`H≥(17/16)L ⇒ R≥1/16`**.
All known window KKT/global candidates satisfy it; min H/L=1.0817266 at p_H(u1), margin .0192266 over 17/16. Outside crystal H/L=1.06044 fails, consistent with window obstruction. No all-KKT proof of H≥(17/16)L.

## u1 face

Verified `W_{u1}` eigenvalues `[0,0,.75302×2,1.69202×2,2.109916]` rank5; `R=W−θ^{-1}J` PSD rank4; kernel dims 7^n−5^n+1=3,25,219. Stationary=`ker R_n∩Δ`=global at u1. Face formula: `m=θ^{-n}`, `Δ=H/n-logθ`, `R≥Δ/logθ`. Entropy floor `H≥(2/3)n log7` ⇒ `Δ≥.0980115451`, `R≥.0817265571>1/16` (unproved for nonlinear face points). Known face min .0934111 at p_H; convex mixing cannot lower H below component min; ratio→0 requires H/n→logθ=1.19926, far below linear-subspace value1.29727; nonlinear open.

No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`;
scripts: `01_kkt_analysis.py`, `02_entropy_stationarity.py`, `03_face_analysis.py`;
outputs: `01_kkt_analysis.json`, `02_entropy_stationarity.json`, `03_face_analysis.json`.

## Closing

KKT-only can at best prove β≤.093411; β=1/16 is below all recorded window KKT ratios, but stationarity alone leaves code-supported Δ=0 KKT unexcluded (coverage/coding obstruction). Clean sufficient lemmas: KKT `H≥(17/16)L`; u1-face entropy floor `H≥(2/3)nlog7`. No global weak-TRMI proof obtained; no finite-only Theta claim.
