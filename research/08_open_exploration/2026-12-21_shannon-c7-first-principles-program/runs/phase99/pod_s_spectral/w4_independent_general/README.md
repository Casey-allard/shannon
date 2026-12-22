# Phase 99 / W4 — general rank≥2/multi-coset gain-penalty inequalities and n63 outer-A audit

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase99, tree-6be26c8968d658d3)
**Write scope:** `runs/phase99/pod_s_spectral/w4_independent_general/` only.
Recurrence-only; no Θ overclaim; no Phase92 exact_dp bug used.

## 0. Bottom line — no verified candidate below gamma21

- **Independent gain/penalty inequality for any multi-coset/rank≥2 map with
  outer A∈{n21,n12}.**
  Let R0=R_A(0), Rmin=R_A(t*)<R0, δ=R0−Rmin, μ=minimum loss R_A(t)−R0
  over cosets outside {0,±t*}. For target distribution P_c=Pr(−Uy∈c):
  `E[R_A] >= R0 − δ Q + μ O`, where Q=P_{±t*}, O=Pr(target outside
  {0,±t*}), P0=1−Q−O.
  Beat rate gamma requires gain `δQ − μO > δ p*`, i.e.
  **`Q − (μ/δ) O > p*`**. Any O>0 costs (μ/δ)O extra Q, and O=0 requires
  `Q<=1−P0`, so P0 <1−p*=0.4739524581991565.
  - **n21:** δ=.000595336259905821, μ=.05588606702368182,
    **μ/δ=93.8731113615**, required gain `.000313175176068`; only ±t*
    cosets are below R0. Even tiny probability outside ±t* destroys gain.
  - **n12:** δ=.0035518952554372, μ=.0485472183476685,
    μ/δ=13.6679757865, required gain .001868465767857; rate already above
    gamma anyway.
- **n63 outer-A thresholds (using current exact n42/n21 coset data):**
  - Target R63*=gamma*63=`2.839753904976156`.
  - Current nested A=n21 outer on B=n42new: R=`2.840086430178989`,
    R/63=.045080736987 >gamma by `.000332525203`; even p=1 on outer A21
    from baseline R42_0+R21_0 requires gain `.000643730627` > δ21
    `.000595336260` → **single A21 outer coset reduction cannot reach target
    from B coset0**.
  - Alternative A=n42 outer on B=n21 with single-column min coset:
    R=R21_0+R42_0−δ42*pmax21=`2.840101840701965`, R/63=.045080981598
    >gamma by .000347936 (not lower than current nested).
  - Ideal both-min lower bound R42min+R21min=`2.839206963083339`,
    R/63=.045066777192 <gamma; unconfirmed/ideal-only. After full B=n42
    coset reduction, remaining required outer gain `.000048394367`, so
    hypothetical p_outer requirement `.08128913` IF B were always in its
    minimum coset (unproven achievable simultaneously).
  - No explicit n63 rank2 candidate constructed/validated; no candidate
    below gamma.


## 0b. Phase99 w2 actual n63 structured coset minima (incorporated; no lower)

- **Current nested min:** R=**2.8394910939225**, only delta21,
  effective rate **.04507576595 > gamma21**, required p=.55855.
- **Blockdiag min sum:** R=**2.83920696308904**, delta .0011906725,
  effective rate **.04507573469 > gamma21**, required p=.54064.
- Both structured minima require effective low-coset mass p >p*=.52604754
  (required .55855/.54064), so **no feasible rate lower**; the ideal
  both-min bound is unachievable under actual structured maps.

## 1. Coverage / honest limitations

- Independently completed: gain/penalty inequality, numerical μ/δ and
  thresholds, n63 structured outer variants/required-p inequalities, audit
  of current values.
- **Not completed here:** independent exhaustive explicit rank≥2/multi-coset
  U map search on B=n21,n24new,n30new; no explicit improved n63 outer map
  constructed; alternative improved A spectra n30..n60 still uncomputed.
- Phase98 peers report rank1 multi-column best coordinate / no lower,
  rank≥2 Hmax bound negative, random targeted rank2 all far negative, n63
  only ideal bound; our audit agrees **no verified candidate below gamma**.
- No Rphi≤0/counterexample; finite candidate/inequality analysis not global
  proof; no finite-only Θ(C7) claim.

## 2. Files

- [scripts/01_general_bound_audit.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase99/pod_s_spectral/w4_independent_general/scripts/01_general_bound_audit.py>)
- [outputs/01_general_bound_audit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase99/pod_s_spectral/w4_independent_general/outputs/01_general_bound_audit.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase99/pod_s_spectral/w4_independent_general/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase99/pod_s_spectral/w4_independent_general/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths; no binary.
