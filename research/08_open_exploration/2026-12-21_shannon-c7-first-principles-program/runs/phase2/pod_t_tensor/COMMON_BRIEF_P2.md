# Pod T — Phase 2 brief (`task-59`, tree `tree-6be26c8968d658d3`)

**Same 6 roster: lead `c7-pod-t` + `c7-t-w1`..`c7-t-w5`; no new agents.**
Read first: campaign `PHASE1_SYNTHESIS.md`; Pod V Phase-1 ledger
`runs/phase1/pod_v_verify/CLAIM_LEDGER.md` (Pod T entries around lines 85, 110–130,
688–840); Phase-1 Pod T `runs/phase1/pod_t_tensor/PHASE1_RESULTS.md`,
`BLOCKER.md`, `LEDGER.md`; Phase-0 `OBJECT.md`, `CALIBRATION.md`, `ADDENDUM_T_FITTING.md`.
**ALL Phase-2 writes under `runs/phase2/pod_t_tensor/`** (Phase 0/1 read-only).

## 0. Phase-2 mission (`task-59`)

Attack the remaining sparse escape of sound pattern-fitting C7 tensors:
- `P3`-star escape locus: **≤20 nonzero off-diagonal triples** (support ≤27);
- 77-support maximal families `F357={3,5,7}`, `F367={3,6,7}`, `F567={5,6,7}`
  escape locus: **≤34 nonzero off-diagonal triples** (support ≤41).

Seek:
1. an **exact sound tensor with `Q(T)=3`** (necessary for `Q~<theta` since
   `Q` is integer and `3=alpha(C7) ≤ Q(T) < theta < 4`), and certified
   `Q~(T) < theta(C7)=3.3176672073940954` (equivalently explicit monotone
   multiplicative normalised `H` with `H(T)<theta`, weaker `<3.5`); or
2. a **new non-additive spectral point** `H` in the window; or
3. **extend lower bounds/seals**: e.g. prove `Q(T) ≥ 4` (then `Q~≥4`, every
   admissible `H≥4`) on a class, e.g. all sound C7-fitting tensors, or all
   sparse escape tensors; or a generic/dominance theorem on sparse support
   strata; exact `D4 ≤ T` certificates for the remaining candidates
   (`O34_allones` three tensors, dense all-ones); border-rank/degeneration
   certificates (monomial or non-monomial); algebraic-geometry elimination.

**Use concrete algebraic geometry / subrank / border rank / exact
certificates, not numerical speculation.** Every claimed number exact/rational
or certified interval. **No finite-level-only Θ claim.**

## 1. Carried facts / Pod-V corrections

- Phase-1: three maximal 77-support families verified; generic `Q(T)≥4` on a
  Zariski-open dense subset of each 77-support space (two exact maps-only
  Jacobian rank-64 witnesses; lead `Phase1 agents/c7-pod-t/outputs/dominance_lift.json`,
  w5 `exact_dominance_witness.json`); caveat sparse special points singular
  (maps-only rank 40 at `T_cover`, w4 `T_Q4`).
- 16 exact rational `D4 ≤ T` certificates (w3 `phase1 agents/c7-t-w3/outputs/p1_d4_certificates.json`)
  via coordinate projection / block ansatz; 3 `O34_allones` numeric-only
  (D4 residual ~1e-16, NO exact certificate). **Do not repeat the errata:**
  `PHASE1_RESULTS` sentence "all tested sparse candidates exact Q≥4" must read
  "all except the three O34_allones (numeric only)"; and the "combined
  [δT|maps] Jacobian" criterion is insufficient — dominance needs **maps-only**
  rank 64.
- P3 dense seal: ≥21 nonzero off-diagonal triples ⇒ monomial `⟨4⟩≤_deg T`
  (`8,470` matchings, min hitting 36/56). 77 dense seal: ≥35 nonzero off-diag
  ⇒ sealed (`3,864` feasible `D`, `3,752` hyperedges, min hitting 36/70).
  P4 generic sealed; S30-3C.1 only all-ones/dense clique.
- All additive known H: cut ranks/cut integral ≥4; CVZ `F_theta`, Strassen
  `rho^theta`, asymptotic slice rank ≥`H_f(C7)=7/2`; integers ≥4. Any `(M1)`
  monotone, `(M2)` submultiplicative, `(M3)` `H(⟨m⟩)≥m` obeys
  `H(T)≥Q~(T)≥Q(T)`. `Q~ = inf_phi phi(T)` (Strassen duality; dual part only).
- `Q(T)=3` is necessary for a winner; no such sound tensor is known; all tested
  sparse candidates have `Q≥4` except the three O34 numeric-only.

## 2. Phase-2 assignments (work in your own dir; message lead with exact results)

- **w1** — Algebraic geometry / generic strata: for sparse support lattices `L`
  (lead O20 support, the three O34 supports, sparse candidates from w2/w4), compute
  Jacobian ranks (maps-only and combined with δT∈L) at exact rational D4 solution
  points; if full rank 64, prove `Q(T)≥4` on a Zariski-open dense subset of each
  sparse stratum `L`. Try to prove `Q(T)≥4` for ALL sound C7 tensors / all
  closure; elimination/resultant or structural theorem; also arithmetic-geometry
  check if any new evaluable point.
- **w2** — Exact certificates for the remaining candidates: find exact rational
  maps `A,B,C` with `(A⊗B⊗C)T=D4` for the three `O34_allones` (and dense
  all-ones if useful) using new ansätze: symmetry-reduced (`O34` has mode swap
  (0↔1) symmetry), rational solving, C-linear solving with parameterized A,B,
  homotopy/rational reconstruction; also attempt a **covering theorem**: does
  every sparse escape support admit a coordinate/block certificate or a
  finite list of ansätze? exact enumeration/classification.
- **w3** — `Q(T)`/border subrank/algebraic geometry: exact `D4≤T` or certified
  **inf**easibility for sparse candidates; border-subrank degenerations
  (monomial/non-monomial, e.g. Laurent 1-PS `A_i(t)=t^{w_i}` beyond 4-minimizer
  matchings, 2-parameter); decide plain `Q(T)=3` vs `≥4` where possible;
  certified spectral-point bounds.
- **w4** — Constructive sparse tensors + search for `Q(T)=3`/new `H`: build
  additional sparse escape supports (P3 ≤20 offdiag, 77 ≤34 offdiag), algebraic
  families (symmetry, incidence, determinants), compute exact ranks/Koszul/
  subrank; test whether any candidate escapes all certificates; attempt new
  non-additive monotone multiplicative functionals.
- **w5** — Obstruction / audit / lower-bound theorems: verify all Phase-2 claims;
  try to prove a clean lower bound (`Q(T)≥4` for a sparse class, or generic on
  strata; or a general structural inequality); audit `O34` certificates and any
  `Q=3` claims; produce updated claim ledger + blocker; fix Phase-1 errata notes.

## 3. Rules

- Write only under `runs/phase2/pod_t_tensor/agents/<your-name>/`.
- Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`; no
  installs/git/network/protected paths/pycache/binaries (no .npy/.npz).
- Deliver in your dir: `README.md`, `submission.json`, runnable `scripts/`,
  captured `outputs/`. Lead owns `runs/phase2/pod_t_tensor/PHASE2_RESULTS.md`,
  `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
- Calibrate: C5=√5, G27 Haemers 7<9, K2/edgeless, C7 corridor. No finite-only
  Θ claims.
