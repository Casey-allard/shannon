# Pod T — Phase 5 brief (`task-76`, tree `tree-6be26c8968d658d3`)

**Same 6 roster: lead `c7-pod-t` + `c7-t-w1`..`c7-t-w5`; no new agents.**
**ALL Phase-5 writes under `runs/phase5/pod_t_tensor/`** (phases 0–4 read-only).

Read first: campaign `PHASE4_SYNTHESIS.md`; Pod V Phase-4 ledger
`runs/phase4/pod_v_verify/CLAIM_LEDGER.md` entries `P4-RESULT-T`, `P4-T1`,
`P4-CORR`; Phase-4 Pod T `runs/phase4/pod_t_tensor/PHASE4_RESULTS.md`,
`BLOCKER.md`, `LEDGER.md`; Phase-3/2 docs as needed.

## 0. Mission (task-76)

Continue the only unsealed tensor route: sparse sound pattern-fitting C7 tensors.
**Continue the remaining hard candidates**:
- **F567 O34_allones** (general non-symmetric maps-only rank max ~59, symmetric
  37–39; numeric-only; no rank-64 point found);
- **hard P3** escape candidates `P3rec6, P3rec8, P3rec9, P3rec10, P3rec11,
  P3rec13, P3rec15` (rank `(7,6,7)`, numeric residual `~1e-16`, maps-only ranks
  51–59; no coordinate/block certificate);
- **hard 77** escape candidates `E77_0, E77_2, E77_6, E77_7, E77_10, E77_11,
  E77_13, E77_16, E77_17, E77_24, E77_28` (numeric-only; ranks
  `(7,7,6)/(7,7,5)/(7,7,7)`; maps-only ranks 56–61; includes four rank-`(7,7,5)`
  supports E77_6,13,16,28);
- **new hard** `coordblock_p3_23_ones` (7 offdiag; ranks `(7,7,7)`; no
  coordinate/block cert; LS RMS `~3e-16`).

Seek:
1. **full-rank exact `D4`/Krawczyk64 sealing** of remaining hard candidates
   (general non-symmetric maps; maps-only rank 64; exact-rational Fraction
   interval audit by w1/Pod V), or **new subrank spectral points** `H` with
   `H(T)<theta` (weaker `<3.5`);
2. exact `Q(T)=3` witness + certified `Q~(T)<theta`; or
3. extended lower bounds/seals (all-`T` coordinate/block strata, support-size
   thresholds, new exact rational certificates).

**No finite-level-only Θ claim.** Every claim exact/rational or certified
interval; numerical residuals only diagnostic.

## 1. Carried facts / valid criteria / errata (must honor)

- Capacity implication & all-`H` seal: `(M1)` monotone, `(M2)` submultiplicative,
  `(M3)` `H(⟨m⟩)≥m` ⇒ `H(T)≥Q~(T)≥Q(T)`; exact `Q(T)≥4` seals every admissible
  `H` at `≥4>theta`.
- **Dominance criterion (correct):** maps-only Jacobian rank **64** at an exact
  rational point `(T0,A,B,C)` with `(A⊗B⊗C)T0=D4` ⇒ submersion ⇒ `Q(T)≥4` on a
  nonempty Zariski-open dense subset of the linear stratum through `T0`.
  Combined `[δT|maps]` rank 64 is NOT sufficient; containment
  `im(L_T)⊆im(J_maps)` is tangent-only (retracted).
- **Phase-4 accepted exact seals (Pod V exact-rational audit):**
  `E77_9` (idx9, 33 offdiag, ranks `(7,7,7)`), `E77_20` (idx20, 34 offdiag,
  ranks `(7,7,6)`), `E77_8` (idx8, 34 offdiag, `(7,7,6)`), `E77_30` (idx30, 34
  offdiag, `(7,7,6)`) all have `Q(T)≥4` (64-equation Krawczyk64, maps-only rank
  64, exact margins ~3.06e-7/3.58e-7/4.45e-7/4.79e-9). `O34_allones` F357/F367
  accepted via repaired 40×40 Krawczyk; **F567 numeric-only**. `T_cover`,
  `T_Q4`, 16 Phase-1 exact points, O7, 11 coordinate-sealed strata, w1 special
  points accepted earlier.
- **New all-`T` support-size threshold (Phase 4):** min coordinate-blocking
  set = 7 in both P3-offdiag (56) and F357-offdiag (70); every tensor with
  **≤6 nonzero off-diagonal triples (support ≤13)** is coordinate-sealed ⇒
  `Q(T)≥4` for all `T` on that stratum with nonzero diagonal (P3 and all 3 77
  families); sharp at 7 (O7 blocks all W).
- **Hard candidate coordinates (valid):** w2 complete coordinate screen of 26
  hard candidates: only P3rec0 (W=[1,3,4,6]) and P3rec1 (W=[1,3,5,6])
  coordinate-certified; w3 persisted maps for P3rec2,3,4 exact block A=B
  (Pod V verified); coordinate certs P3rec5,7,12,14; E77_9,20,8,30 accepted;
  O34 F567 numeric-only; list above is the remaining live set.
- **Errata kept retracted:** w2 phase-4 exhaustive A=B block / random general
  AB partition-pair "no certificate" scan INVALID (code bug eval_M loops over
  0/1 row vectors instead of vertex lists); do not cite. w3 original 36×36
  Krawczyk invalid; w5 containment tangent-only; combined-rank criterion
  invalid; w4 border-rank LBs do not lower-bound subrank; PHASE2 combined-rank
  wording invalid; w4 rank-count erratum fixed (10 `(7,6,7)` + 2 `(7,7,6)`).
- Arithmetic-paper geometric functionals: cut ranks/cut integral ≥4; CVZ
  `F_theta`, Strassen `rho^theta`, asymptotic slice rank ≥`H_f(C7)=7/2`;
  integer ranks ≥4; flattening/Rényi entropies fail M1; F2 analytic rank fails
  M3 (`ar(<2>)=0.830`); Koszul-ratio fails M2; no new `H`.

## 2. Suggested assignments (all in own dirs; message lead with exact results)

- **w1** — Full-rank point search + exact-rational Krawczyk64 audits: push
  remaining hard candidates (esp. near-rank ones: E77_17 max61, E77_2/7/11 max
  60, P3rec15 max59, E77_13 max59, E77_16/6 max58, E77_24/28, E77_0/10, F567
  O34) with many seeds / nullspace-perturbation / homotopy / multi-start;
  exact-rational Fraction interval Krawczyk64 for any rank-64 pass; report max
  numeric maps-only ranks. Also audit any w3/w5 Krawczyk64 passes.
- **w2** — Fixed exact ansatz search (coordinate / A=B block partition / general
  A,B partition pairs / symmetry-reduced C-linear solving) for the remaining
  hard candidates; fix the Phase-4 eval_M bug and genuinely run exhaustive
  scans; rational reconstruction; persist all exact maps; identify any
  candidate with a new exact certificate.
- **w3** — More rank search + Krawczyk64 for any candidate reaching rank 64;
  attempt rectangular/cokernel interval-Newton certificate for rank r<64
  candidates (e.g. Krawczyk on r independent equations + exact/interval
  treatment of remaining 64−r equations; honest only if all 64 certified);
  continue F567 O34 attempts; exact rational audits for passed cases.
- **w4** — Constructive candidates / lower bounds: extend all-`T` threshold
  beyond ≤6 offdiag using coordinate + block ansatz classes; new sparse escape
  candidates/algebraic families; hunt Q(T)=3 / numerical D4 failure; new
  monotone multiplicative functional attempts; exact Koszul/rank checks.
- **w5** — Audit + obductions: independently verify all Phase-5 certificates
  and claims (exact rational interval arithmetic), reconcile errata, try to
  prove `Q(T)≥4` for a larger class (support-size/block-sealed/all-T), maintain
  claim ledger and blocker; audit w1–w4.

## 3. Rules (same)

- Write ONLY under `runs/phase5/pod_t_tensor/agents/<your-name>/`; lead owns
  root `PHASE5_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
- Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs/git/network/
  protected paths/pycache/binaries (.npy/.npz forbidden).
- Deliver in own dir: `README.md`, `submission.json`, `scripts/`, `outputs/`.
- Calibration: C5=√5, G27 rank 7<9, K2/edgeless, C7 corridor. No finite-only Θ.
