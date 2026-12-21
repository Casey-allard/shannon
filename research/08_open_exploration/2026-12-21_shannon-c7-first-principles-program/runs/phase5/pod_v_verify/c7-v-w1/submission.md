# c7-v-w1 — Phase-5 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 5. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-77. **Write scope:** only
`runs/phase5/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase4_baseline.md`, `submission_phase4_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried finite interval **21 ≤ α(Q_H²) ≤ 22** (Phase 4 fully audited; phase5
no new exact value/22-set; exact open in {21,22}). Q_H theta-tightness OPEN.

## 1. Independently verified Phase-5 exact results

* **E77_17_rank(7,7,7)_sz32 Krawczyk64 accepted.** Own exact-rational Fraction
  interval audit on all 64 D4 equations (64 free/20 fixed, general maps):
  strict K(X)⊂int(X) holds at rational center den1e6, B den1e8, radius
  1/500000; **min exact margin≈2.183927373258343e-7**. (r=1e-6 failed; r=5e-7
  passes.) Hence Q(T)≥4 for E77_17; with phase-4 accepted E77_8,9,20,30,
  five hard 77-escape tensors now have Q(T)≥4 accepted computer-assisted
  exact. Receipt `outputs/krawczyk64_exact_audit.json`.
* **All 11 Pod T w2 A=B block-ansatz certificates independently verified
  exactly over Q** by own contraction: P3rec6, P3rec8, P3rec10, P3rec11,
  P3rec13, P3rec15, E77_2, coordblock_p3_23_ones (phase5_exact_scan) plus new
  P3rec9 ([0,1,2]), E77_7 ([0,2,1]), E77_17 ([0,1,2]) from
  all_certificates_phase5.json. A=B block rows, rational C, (A⊗B⊗C)T=D4 exact;
  all valid. Receipt `outputs/phase5_block_cert_audit.json`. Remaining 9
  certificate-less hard tensors per w2: E77_0,E77_6,E77_10,E77_11,E77_13,
  E77_16,E77_24,E77_28,F567_O34_allones. No Q(T)=3, no Q~<θ, no new H<θ.
* Baseline re-verified (`selftest_phase5`): Q_H all8 exact facts; N7 G_p d=2
  baseline values >θ. Exact α(Q_H²)≤22 chain from Phase 4 (0/1 row-fibre
  supports unique 147 orbit + hom UNSAT) is carried in phase4 baseline audit.

## 2. Caveats / falsifications in Phase-5 claims

* **Pod S H3 "C=5/4 dead": only conditional/numerical.** h3_cert.json's exact
  Fraction arithmetic `21/r_upper²≈1.30820158 > θ(Q)/4≈1.30418869` is correct
  for `r_upper=4.0065661058`, and α(Q²)≥21 is exact; but r_upper is a
  numerical SDP dual upper bound (min eig ~8.24e-6, stationarity residual
  ~0.00656), not an exact rational PSD/interval certificate. Hence
  incompatibility is rigorous only **if ρ₂(Q)≤4.0065661058** is granted. H3
  remains open; no Θ(Q_H)/C7 bound proved. No new spectral point <θ from S.
* **Pod A pinching:** w5 `pinching_dp_verify.json` shows general arbitrary
  unequal-rank orthogonal projection pinching inequality is **numerically
  false** (max ratios 2.217 at p=.01, 1.521 at .05, 1.085 at .10). Lead's
  closed-form G_p lower bound B(p)=2^{p-1}(5+2^p), threshold p≈0.1238182,
  uses block-structured pinching on block matrices; that version has 0
  violations in lead numeric tests (2000) and is a **lower-bound** improvement
  only. No subtheta G_p upper witness, no G_p≥θ proof for all p, no Θ change;
  do not cite the false arbitrary-projection version.
* **Pod L α(Q²):** ILS seeds no22 found; 22-supports sampled UNSAT; search22
  tested272/3388 candidates found=false; orbits22=12 orbit reps of3381
  candidates. No complete proof of α≤21 (non-binary row-fibre patterns m_x≥2
  also need exclusion); no 22-set. Interval stays [21,22].
* **Pod E:** stationary/KKT exact n=1 and local KKT n=2/n=3 scans; no all-n
  TRMI/RENYI proof, no certified-global in-window counterexample seen. No Θ
  improvement. **Pod T extra:** no rank64 beyond E77_17; remaining hard nine
  numeric-only. **Pod L w2:** no new strict multiplicative bound; θ(G') SDP
  unsolved.

## 3. Files/receipts

`outputs/selftest_phase5.json`, `outputs/phase5_claim_audit.json`,
`outputs/krawczyk64_exact_audit.json`, `outputs/phase5_block_cert_audit.json`,
`outputs/phase4_hashes_baseline.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

**Final:** no complete proof, no equality, no strict asymptotic bound. New
exact seals: E77_17 Krawczyk64 + 11 block-ansatz tensors verified exact; five
E77 tensors total exact Q≥4. Carried α(Q_H²)∈{21,22}. H3 and G_p remain open;
pinching general statement false; lower-bound B(p) requires block-structured
proof.
