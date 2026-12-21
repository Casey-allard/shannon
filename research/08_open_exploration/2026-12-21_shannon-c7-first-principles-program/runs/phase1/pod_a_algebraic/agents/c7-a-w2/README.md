# c7-a-w2 — Phase 1: PSD box-secant `Θ_box` power law

| Field | Value |
| :--- | :--- |
| Agent | `c7-a-w2` (Pod A, lead `c7-pod-a`), Phase 1, task-54 |
| Timeline | tree `tree-6be26c8968d658d3` |
| Write dir | `runs/phase1/pod_a_algebraic/agents/c7-a-w2/` |
| Target | `Θ_box(G)=liminf_n (1+r_+(G^{⊠n}))^{1/n}`, `r_+(G)=min{rank X: X⪰0, X_ii>0, X_ij<0 ∀ non-edges}` |
| Status | **prior-art audit done; exact structured C7^4 bounds + lift-rate theorem; no sub-θ power law; no overclaim** |

All scripts are standalone/deterministic; evidence is in `outputs/`. Prior work was read-only; all writes
are under this Phase-1 agent directory. Runs use
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

---

## 0. Verdict

`Θ_box` is **not new**: Stage 27 explicitly defined the same closure and the exact identity
`Φ_Box=1+r_+^{neg}`, and Stage 18 already established the finite beats (`Φ_Box(C7²)≤11<θ²`,
`Φ_Box(C7³)≤42<42.875=barχ_f³`, `Φ_Box(C5²)=7>6.25`), the block-simplex lift, and the symmetry-breaking
circulant floors. The Phase-0 Pod A "new asymptotic closure" and surrounding formulas are a re-derivation
of that prior record; Phase 0's genuinely checked box datum was only a re-verification of the prior
rank-10 witness. **New in Phase 1 (this agent):**
1. An exact MILP computation of the symmetry-structured floors for `C7^4`: the `Aut(C7^n)=D7 wr S_n`
   (type-symmetric) minimal rank is `n=2: 16`, `n=3: 74`, `n=4: 448`; a translation+sign-flip
   symmetric ansatz on `C7^4` reaches an incumbent rank `312` (not proven optimal, MILP hit its time
   limit). No structured ansatz reached the `r_+≤120` target.
2. An explicit verified `D7 wr S2`-invariant rank-16 strict sign matrix on `C7^2`, which contradicts the
   recorded "D7×D7-symmetric circulant floor 24" if that phrase denotes the natural coordinatewise
   symmetry (value 24 is the Lovász/canonical rank, not a floor in the full coordinatewise symmetry
   class).
3. An all-`n` theorem on the block-simplex lift family: the clique-cover growth rate is
   `ρ=lim_k barχ(C7^k)^{1/k}`, exists, and satisfies `ρ≥7/2>θ(C7)` (and `ρ≤√14`); the lift only gives
   `limsup_n Φ_Box(C7^n)^{1/n}≤ρ` (explicit DP upper bounds: `r_+(C7^4)≤153`, `U_n^{1/n}` table).
   Hence iterated clique-cover lifts can never certify `Θ_box<θ`.
4. Lower-bound audit: only `r_+(G)≥α(G)-1` is proved in general (tight at `C7`: `r_+=2=α-1`); for
   `C7^4` this is `107`. Candidate stronger bounds `n/χ-1`, `n/χ_f-1`, `ω_f(\bar G)-1` are weaker or
   false. No rigorous improvement beyond `α-1` was found.

**Missing lemma (unchanged target):** an all-`n` power law `r_+(C7^{2k})≤11^k−1` (equivalently
`Θ_box(C7)≤√11<θ`), or any proof of `Θ_box(C7)<θ`; the only structural lower bound remains
`Θ_box(C7)≥Θ(C7)`. All finite values are laboratory data.

---

## 1. Prior-art audit (paths and line numbers)

### 1.1 Stage 27 already contains `Θ_box`, the `Φ_Box=1+r_+` identity and the whole mechanism

All paths are relative to the repository root
`research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/`.

- `round1_proposals/spectrum_proposals.md`:
  - **L266–272** §3 "Mechanism 3 — Twistor / Projective Incidence Geometry & Asymptotic Multi-Power
    PSD Sign-Rank Capacity `Θ_Box(G)`"; **L277–284** Theorem 3.1:
    `rank_+^{neg}(G)=min{rank(X):X⪰0, X_uv<0 ∀ nonedges}`, exact identity
    `Φ_Box(G)=1+rank_+^{neg}(G) ≥ ind_{Z2}(Box(\bar G))+2 ≥ α(G)`, co-homomorphism monotonicity,
    continuous-torus Law-4 invariance; **L287–292** Theorem 3.2: "exact `D7×D7`-symmetric circulant
    floor 24", `Z7²`-circulant asymmetric drop `24→14` (explicit `X_2^{circ}`), "spontaneous
    translation-symmetry breaking `14→10`", and "Factorized-Bundle Haemers Wall (`≥3.5`)" saying any
    all-`n` `Θ_box<θ` construction must be genuinely non-factorized; **L309** the exact multi-power
    sandwich `Θ(C7)≤Θ_{Z2}(C7)≤Θ_Box(C7):=liminf_n Φ_Box(C7^{⊠n})^{1/n}`; **L339–345** gates
    `Φ_Box(C7³)≤36` and `H7²≤121`; **L342–345** Sub-Lemma 3.2 "tropical/min-kernel PSD-rank
    submultiplicativity" (exactly the still-open compression).
- `GRAND_THEORY_BLUEPRINT.md` **L43** barrier B1 (conic hierarchies), **L54** "NEW Stage 27 — Chair 1
  Thm 3.2(4) Factorized-Bundle Haemers Wall for Φ_Box" (`rank(B)≥H_f^R(C7)=3.5>θ`), **L170–171**
  Gate 4A/4B.
- `round2_adversarial_repair/ROUND2_FORMAL_VERIFICATION_NOTES.md` **L25, L125–127**: S3
  `Thm 3.1`–`3.2` certified exact; `X_2^{circ}` rank 14 verified; **L27** of
  `REPAIR_SPECTRUM.md`: exact `Z7²/Z5²`-circulant PSD sign-rank on `H7` (14), `H5` (8), and honest
  downgrade of direct `Θ_Box<θ` to Tier-2.
- `round3_blueprint/PROGRAM1Q_TRACIAL_AND_PROGRAM3_TENT_HOLEVO.md` **L229, L233–234**: Gate 4A
  (`∃X PSD_343 rank≤35` on `C7³`) and Gate 4B (`H7²`); `round3_blueprint/EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md`
  **L118** D7 kill-switch.

### 1.2 Stage 18 already has the finite beats, the lift, the fractional collapses and the circulant MILPs

All paths relative to `research/02_discovery_stages/stage18/`.

- `STAGE18_DOSSIER.md` **L37** (positive milestone: explicit `49×10` strict vector coloring of
  `\overline{C7^2}`, `10≤Φ_Box(C7^2)≤11<11.006916=θ²`; analytic Block-Simplex Lift `V_41` certifies
  `33≤Φ_Box(C7³)≤42<42.875<49`); **L38** (negative closures: `Φ_Box(C5²)=7>6.25`, Thm 3B.1, Thms
  4B.1–4B.3 fractional collapse); **L56** Open Question 2 (`lim_{d→∞} Φ_Box(C7^d)^{1/d}<θ?`);
  **L132** Box-complex C5 calibration; **L133** blow-up fractional collapse.
- `round4/geometry_r4b.md` **L44–48**: exact circulant MILPs — on `\overline{C7^2}` (24 Fourier pairs,
  20 edge-pair constraints) Lovász uses 12 pairs (rank 24), **minimum circulant rank is 12 (6 pairs,
  max_dot −0.029607)**; on `\overline{C7^3}` (171 pairs, 158 constraints) Lovász 62 pairs (rank 124),
  reweighted-L1+greedy compresses to **circulant rank 72 (36 pairs)**; and the `49×10` certified witness
  is strongly non-circulant. **L50–66** Theorem G4B.1 Block-Simplex Strict Vector-Coloring Lift:
  `d_svc(\overline{G⊠H})+1 ≤ \barχ(H)(d_svc(\overline G)+1)`; clique-cover bounds `\barχ(C7²)=14`,
  `\barχ(C7³)≥49`; `V_41` dimension `14×2+13=41`. **L76–87** table: rank 41 certified, searches for
  rank≤35/40 stalled no beat. **L21** summary `barχ(C7²)=14`, `d_svc(\overline{G⊠H})+1` bound.
- `round3/geometry_r3.md` **L17, L31–33, L86–88, L100, L115**: `Φ_Box(C7²)≤11`, canonical Lovász rank
  `(n−2)^d−1` baseline (`24` for C7², `124` for C7³), `C5²` kill-switch `Φ_Box(C5²)=7`, linear sphere
  maps stall at ≤7 on C5² / ≥16 on C5³.
- Stage-27 `round1_proposals/spectrum_proposals.md` L270–272 also cites `Stage18UB.lean` as the source
  of the machine-checked `49×10` beat.

### 1.3 What Phase 0 added vs. duplicated (Pod A lead)

`runs/phase0/pod_a_algebraic/POD_REPORT.md` §3 (lead object L1) and
`runs/phase0/pod_a_algebraic/agents/lead/README.md` L10–26 state
`r_+`, `Φ_box=1+r_+`, `r_+(C7²)≥9>2²` non-submultiplicativity, "**New asymptotic closure**
`Θ_box(G)=liminf_n (1+r_+(G^{⊠n}))^{1/n}`", `Θ_box≥Θ`, and `Φ_box(C7²)≤11`, `Φ_box(C7³)≤42`,
`Φ_box(C5²)=7`, `r_+(C5)=r_+(C7)=2`. Every one of these definitions/values is already in Stage 27
(Theorem 3.1 L277–284, sandwich L309, Theorem 3.2 L287–292) and Stage 18 (L37–38, L47–48, L50–66). The
"new asymptotic closure" label is a duplicate; Phase 0's only box-secant work not already in the record
was re-verifying the read-only rank-10 witness (`lead_boxsecant.py`, `outputs/lead_boxsecant.json`), and
its formulas are restatements. The genuine new Phase-1 items are §2–§4 below (C7⁴ structured ranks,
the rank-16 symmetry counterexample, the lift-rate theorem, and the explicit lower-bound audit).

### 1.4 One discrepancy to flag: "D7×D7-symmetric circulant floor 24"

Stage-27 `round1_proposals/spectrum_proposals.md` L287 claims every `D7×D7`-invariant PSD sign matrix
on `C7^2` has rank ≥24. Under the natural coordinatewise dihedral action (translations and sign flips
per coordinate, and even the full `Aut(C7²)=D7 wr S2` including coordinate swap) we find a **rank-16**
strict sign matrix: see `outputs/symmetric_bounds_c7_4.json` (`wreath_n2.w`) and
`outputs/verify_wreath_rank16.json` (rank 16, `λ_min=−2.3e-15`, max non-edge entry `−1e-5`, min edge
entry `+0.3887`, invariance differences `≤5.6e-17` under translation `(1,0)`, coordinate sign flip and
coordinate swap). It is a nonnegative combination of 4 Fourier types (weights
`[0,0,0.02690,0,0,0.08731,0,0.02690,0.10889,0]`), hence exactly PSD. The number 24 is the
Lovász/canonical rank attained by `M_2` (`5²−1`), **not** a floor of the full symmetry class. This does
not affect downstream no-go conclusions (both 16 and 24 are far above the target 10), but the recorded
"floor 24" should be qualified/corrected in the ledger.

---

## 2. Structure-controlled upper bounds for `r_+(C7^4)` (new computations)

Setting: `X` translation-invariant (`X_{xy}=f(x-y)` on `Z7^n`); `f(g)=Σ_y w_y ζ^{y·g}` with
`w_y=w_{-y}≥0` (PSD), `f(0)=Σ_y w_y>0` (normalized to 1), `f(g)<0` on all non-box differences; rank
= `# {y: w_y≠0}`. Symmetry-invariant `f` forces `\hat f` constant on the dual orbits. MILPs maximize
the minimum margin `δ` or minimize `Σ_r N_r z_r`; all are floating-point HiGHS (computer-assisted).

| symmetry class on C7^n | n=2 | n=3 | n=4 | evidence |
|---|---:|---:|---:|---|
| `Aut(C7^n)=D7 wr S_n` (types `t=(t0,t1,t2,t3)`, 4-part counts) | **16** | **74** | **448** | exact MILP optimum (status 0), `wreath_n2`, `n3`, `n4` |
| translation + coordinate sign flips (`C2^n`), no permutations | — | — | incumbent **312** (MILP time limit; not optimal) | `sign_flip_n4`, status 1, margin 1e-5 |
| full `Z7^n`-circulant (all `(7^n−1)/2` conjugate Fourier pairs) | prior 12 (6 pairs) | prior 72 (36 pairs) | not solved here | Stage18 `geometry_r4b.md` L47–48; C7⁴ has 1200 pairs / 1160 non-box difference pairs |

- The full-symmetry floor `448` for `C7^4` is much larger than the target `120` (`Φ_Box(C7^4)≤121` to
  beat `θ^4=121.152`), and even the sign-flip-only ansatz gives a feasible rank `312`, not ≤120. The
  wreath floor grows `16,74,448` (ratios ~4.6, ~6.1); the canonical Lovász baseline is `24,124,624`.
- **No structured ansatz computed here gives `r_+(C7^4)≤120`.** The full `Z7^4`-circulant optimum is
  left open (MILP size 1200 binaries; not attempted to completion); its minimum could be below 312
  (prior n=2: 12<16; n=3 prior 72<74), but it must still beat the known lower bound `r_+≥107` to matter.
- A rigorous **non-circulant** upper bound `r_+(C7^4)≤153` follows from the block-simplex lift:
  `Φ_Box(C7^4)≤\barχ(C7²)·Φ_Box(C7²)≤14·11=154` (`r_+=Φ_Box−1`). This improves on the canonical
  Lovász rank `624` and is the best explicit all-symmetry-free bound obtained here; it is still `>120`.

---

## 3. Rigorous lower bounds for `r_+(C7^{2k})` (audit; only `α−1` survives)

**Proved lemma (`α−1` bound).** For any independent set `I` of `G`, the principal Gram submatrix
`X[I,I]` is PSD with positive diagonal and strictly negative off-diagonals. Normalize `D^{-1/2}X[I,I]D^{-1/2}`
with positive diagonal 1 and negative off-diagonals: it is an irreducible singular/nonnegative M-matrix
if singular, so its nullity is at most 1; hence `rank X ≥ |I|−1`. Therefore `r_+(G) ≥ α(G)−1`.
Sharp: `r_+(C7)=2=α(C7)−1` (regular heptagon, `max non-edge dot = cos(4π/7)=−0.22252`, edges positive
`0.62349`; `outputs/lower_bounds_and_lift_rate.json`). Consequences: `r_+(C7^2)≥9`,
`r_+(C7^3)≥32`, **`r_+(C7^4)≥107`** (using certified `α(C7^4)=108`). Induced-subgraph monotonicity
gives `r_+(C7^4)≥r_+(C7^3)≥32` too, dominated by 107.

**Candidate improvements audited (all fail or weaker):**
- `n/χ(G)−1`: `χ(C7^4)≤3^4` gives `≤28.64`.
- `n/χ_f(G)−1`: fractional coloring `χ_f(C7)≤7/3` gives `≤80`.
- `ω_f(\overline{G})−1 = θ_f(G)−1 = 11.25` at `n=2`: **invalid**, contradicted by the certified
  `r_+(C7^2)≤10<12.25` (so no general inequality `r_++1≥θ_f`).
- No spectral/rank argument gives anything beyond `α−1` for `C7^4`. **Missing lemma:** a genuine
  improvement `r_+(C7^{2k}) > α(C7^{2k})−1` (or at least `r_+(C7^4)≥108`) requires ruling out the
  extremal "maximum independent set is a tight positive-dependence simplex" configuration; not proved.

---

## 4. Block-simplex lift rate (all-`n` theorem)

Let `q_b = \barχ(C7^b)=χ(\overline{C7^b})` (integer clique cover number).

- **Submultiplicativity:** coloring pairs from colorings of `\overline{C7^a}`, `\overline{C7^b}` gives
  `q_{a+b}≤q_a q_b`. So `ρ:=lim_b q_b^{1/b}=inf_b q_b^{1/b}` exists (Fekete).
- **Lower bounds:** fractional clique cover of vertex-transitive `C7^b` is `7^b/ω(C7^b)=7^b/2^b=(7/2)^b`
  (`ω(C7^b)=2^b`, products of edges are maximum cliques), so `q_b≥(7/2)^b`. The slice recurrence
  `q_{b+1}≥ceil(7 q_b/2)` with `q_1=4` gives `q_b≥ceil(4(7/2)^{b−1})`:
  `b=1..7: 4,14,49,172,601,2101,7354`. Hence **`ρ≥7/2=3.5>θ(C7)=3.317667`**.
- **Upper bounds:** `q_2=14` verified exactly by set-cover MILP here (`outputs/lower_bounds_and_lift_rate.json`),
  so `ρ≤14^{1/2}=3.741657`; `q_3` MILP timed out at 60 s (only the rigorous lower bound `49` is used).
- **Lift theorem** (`Stage18 Thm G4B.1(2)`): `Φ_Box(G⊠H)≤\barχ(H) Φ_Box(G)`. Hence for every `b`,
  `limsup_n Φ_Box(C7^n)^{1/n}≤q_b^{1/b}`; taking the infimum,
  **`limsup_n Φ_Box(C7^n)^{1/n} ≤ ρ ∈ [3.5, 14^{1/2}]`**. In particular the iterated clique-cover
  lift family has growth rate at least `3.5>θ`, so it can never prove `Θ_box(C7)<θ`; it only yields an
  upper bound on `Θ_box` (at best rate `3.5` if `ρ=3.5`, no below-θ rate).
- **Explicit DP upper bounds from the lift** using base values `U_1=3`, `U_2≤11`, `U_3≤42` and
  `q_1=4`, `q_2=14` (`U_n≤U_a q_b` for `a+b=n`; `outputs/lower_bounds_and_lift_rate.json`):

| n | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `U_n` (Φ upper) | 3 | 11 | 42 | 154 | 588 | 2156 | 30184 | 422576 | 5916064 |
| `r_+` upper `U_n−1` | 2 | 10 | 41 | 153 | 587 | 2155 | 30183 | 422575 | 5916063 |
| `U_n^{1/n}` | 3.0 | 3.3166 | 3.4760 | 3.5227 | 3.5799 | 3.5942 | 3.6305 | 3.6525 | 3.6672 |

(`U_5=4·U_4`? DP picks split minimizing; values from JSON; roots increase/fluctuate toward `14^{1/2}`;
the `n=2` base beat `U_2≤11<θ²` is prior Stage18.) In particular `r_+(C7^4)≤153` rigorously from the lift.

---

## 5. Status table

| Item | Status | Evidence |
|---|---|---|
| `Θ_box` definition, `Φ_Box=1+r_+` identity, monotonicity, block-simplex lift, finite beats, circulant MILP floors 12/72, factorized Haemers wall ≥3.5 | **prior art (Stage 27/18)** | §1 quotes: Stage27 `spectrum_proposals.md` L266–292, L309, L342–345; Stage18 dossier L37–38, L56; `geometry_r4b.md` L44–66; `geometry_r3.md` L17, L31–33, L86–100 |
| Phase 0 "new asymptotic closure", `Φ_box` calibration | **duplicate/re-derivation** (only rank-10 witness re-verified) | Phase0 Pod A `POD_REPORT.md` §3, lead README L10–26 vs. Stage27 L277–292, L309 |
| `D7 wr S_n`-symmetric minimal ranks `C7²:16, C7³:74, C7⁴:448`; sign-flip C7⁴ incumbent 312; explicit rank-16 `D7 wr S2` matrix | **new, computer-assisted MILP** (HiGHS floating point; exact Fourier-weight reconstruction/verification in `verify_wreath_rank16.json`) | `scripts/symmetric_bounds_c7_4.py`, `scripts/verify_wreath_rank16.py`; `outputs/symmetric_bounds_c7_4.json`, `outputs/verify_wreath_rank16.json` |
| Discrepancy with recorded "D7×D7 symmetric floor 24" | **new counterexample** (rank-16, `λ_min=−2.3e-15`, max nonedge −1e-5, invariance diff ≤5.6e-17) | `outputs/verify_wreath_rank16.json`; qualifies Stage27 L287 |
| `r_+(C7^4)≤153` | **proved** given prior `Φ(C7²)≤11` (Stage18 Lean-certified rank-10 witness) and `q_2=14` | `outputs/lower_bounds_and_lift_rate.json` DP |
| `α−1` lower bound; `r_+(C7^4)≥107`; `r_+(C7)=2=α−1` tight | **proved** (`α−1` standard obtuse-set argument) + verified heptagon | §3, `outputs/lower_bounds_and_lift_rate.json` |
| `ρ=lim q_b^{1/b}` exists, `3.5≤ρ≤14^{1/2}`, lift rate `≤ρ`; clique-cover iteration cannot reach `<θ` | **proved** (submultiplicativity, fractional clique cover of C7^b, Fekete, lift theorem) + `q_2=14` MILP | §4; `outputs/lower_bounds_and_lift_rate.json` |
| `q_3` exact / full `Z7^4`-circulant optimum / `r_+(C7^4)≤120` | **open / not reached** | `q_3` MILP timed out; full-circulant 1200-pair MILP not completed; no structured ansatz ≤120 |

---

## 6. Sharp missing lemma / what would move `Θ_box(C7)`

Prove an all-`n` power law for the **non-factorized** box-secant ranks, e.g.
`r_+(C7^{2k})≤11^k−1` for all `k` (then `Θ_box(C7)≤√11<θ(C7)`), or any sequence
`1+r_+(C7^n)≤c^n` with `c<θ(C7)`. The block-simplex lift is provably insufficient (`ρ≥3.5`), the
factorized-bundle wall is `≥3.5` (Stage27 Thm 3.2(4)), and all symmetry-structured classes checked give
floors `448`/`312` or target `>120`; a genuine escape needs a non-factorized, symmetry-breaking
construction (Stage27 Sub-Lemma 3.2 tropical/min-kernel compression) and simultaneously a lower bound
beyond `α−1` (at least `r_+(C7^4)>107` would already rule out the trivial extremal simplex scenario).

---

## 7. Reproduce and artifacts

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/prior_art_audit.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/symmetric_bounds_c7_4.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_wreath_rank16.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/lower_bounds_and_lift_rate.py
```

- `scripts/prior_art_audit.py`, `outputs/prior_art_audit.json` (+ `.log`): file/line quotes from Stage
  18, Stage 27 and Phase 0.
- `scripts/symmetric_bounds_c7_4.py`, `outputs/symmetric_bounds_c7_4.json` (+ `.log`): type-kernel and
  sign-flip MILPs; explicit weights for wreath `n=2,3,4` and sign-flip incumbent.
- `scripts/verify_wreath_rank16.py`, `outputs/verify_wreath_rank16.json`: explicit rank-16 matrix
  reconstruction, PSD/eigenvalue, sign and invariance checks.
- `scripts/lower_bounds_and_lift_rate.py`, `outputs/lower_bounds_and_lift_rate.json` (+ `.log`):
  `q_2=14` set-cover MILP, `q_1=4`; recurrence bounds; `ρ` interval; lift DP table; heptagon check;
  candidate lower-bound audit.
- `submission.json`: machine-readable ledger.
