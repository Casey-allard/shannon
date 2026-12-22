# c7-e-w1 — Phase 33: worst-case support-conditioned barG; distribution-free collapse to G2

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 33 (`task-167`) |
| Target | Worst-case `barG` over admissible support≤3 `Y` distributions given global `μ,v,m3` at n9 levels; compare with `−R_J=.0208225701`, base `G2=.019878462866`; determine whether barG can be distribution-free/all-n or quantify obstruction |
| Status | **Worst-case `barG` collapses to base `G2`.** Actual crystal `ΣbarG=.027110716433` (residual `2.612e−6`), `R_J+ΣbarG=+.006288146333>0`; but an adversary putting all prefixes in support class `s=3` keeps the same global moments and yields **`barG=G2` exactly**, independent of `m3`. Hence distribution-free worst-case `ΣbarG=.019878462866`, `R_J+ΣbarG=−.000944107234<0`, short `.000944107234` from `−R_J`. Explicit positive Gauss two-point moment-matched adversaries constructed for levels 1,2,3,5 (moment residuals `≤1e−16`). **barG's gain is crystal-specific; it cannot be made distribution-free positive by these moments.** No proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase32.md](README_phase32.md), [README_phase31.md](README_phase31.md).
Natural logs. `Y=−ln C∈[0,ln3]`, `g=μ+ln E[e^{−Y}]≥G2(μ,v;ln3)`.
Base:
`G(μ,v;L)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`.

---

## 0. Outcome in one screen

1. **Actual support-conditioned barG computed** from the exact Phase-32
   prefix atoms: partition each level's prefixes by support size
   `s∈{1,2,3}`, class mass `w_s`, conditional `(μ_s,v_s)`,
   `G_s=G(μ_s,v_s;ln s)`, and recompose
   ```
   barG_i = μ_i + ln Σ_s w_s exp(G_s − μ_s) ≤ g_i.
   ```
   Sum **`ΣbarG_actual=.02711071643322`** vs actual `Σg=.02711332886684`
   (residual `2.6124e−6`); `R_J+ΣbarG=+.00628814633349>0`. Confirms
   Phase-32 synthesis.
2. **Worst-case over admissible support≤3 distributions with same global
   moments is exactly base G2.**
   Reasoning: every `Y∈(0,ln3]` is achievable by a 3-symbol `q` with
   `C=Σq²=e^{−Y}` (and `Y=ln3` by uniform q). So an adversary may assign
   **every prefix to support class s=3**; then the only class has
   `(μ_3,v_3)=(μ,v)` (global), `G_3=G(μ,v;ln3)=G2`, and
   ```
   barG = μ+ln exp(G2−μ) = G2,
   ```
   independent of the third moment `m3`. The adversary's distribution still
   must match global `m3`; explicit two-point Gauss quadrature distributions
   matching `m1,m2,m3` exist with positive nodes in `(0,ln3]` for all active
   levels (table), so this is admissible. Thus `barG` cannot be distribution-free
   improved beyond `G2`; its `.0271107` value relies on crystal-specific
   support-class masses and conditional moments.
3. **Per-level actual vs worst:**

   | i | support actual (w1,w2,w3) | μ | v | actual g | base G2 | actual barG | worst barG | G3? |
   |---:|---|---:|---:|---:|---:|---:|---:|---|
   | 0 | (0,0,1) | .430449407 | 0 | 0 | 0 | 0 | 0 | — |
   | 1 | (0,.207041,.792959) | .201015804 | .00479871 | .002319437 | .001819287 | .002319437 | .001819287 | — |
   | 2 | (.100206,.171278,.728516) | .510114941 | .02992228 | .017281464 | .012555849 | .017281464 | .012555849 | — |
   | 3 | (0,.463994,.536006) | .200706920 | .00145749 | .000726528 | .000552130 | .000723916 | .000552130 | — |
   | 4 | (1,0,0) | 0 | 0 | 0 | 0 | 0 | 0 | — |
   | 5 | (.100206,.145621,.754173) | .313551502 | .01261325 | .006785900 | .004951196 | .006785900 | .004951196 | — |
   | 6 | (1,0,0) | 0 | 0 | 0 | 0 | 0 | 0 | — |
   | 7 | (1,0,0) | 0 | 0 | 0 | 0 | 0 | 0 | — |
   | 8 | (1,0,0) | 0 | 0 | 0 | 0 | 0 | 0 | — |

   Totals: `Σg=.027113328867`, `ΣG2=.019878462866`,
   `ΣbarG_actual=.027110716433`, `ΣbarG_worst=.019878462866`.
   `R_J=−.020822570100`.
   - `R_J+ΣbarG_actual=+.006288146333` (positive certificate at actual class
     data);
   - `R_J+ΣbarG_worst=−.000944107234<0` (short `.000944107234` from `−R_J`);
   - `R_J+ΣG2` identical to worst-case.
4. **Explicit adversarial moment-matched positive distributions** (Gauss
   two-point, all tagged support3; nodes in `(0,ln3]`; moment residuals
   `≤1e−16` in `m1,m2,m3`):
   - level1: masses `.79296/.20704` at `Y=.165619/.336584`;
   - level2: `.10971/.89029` at `.017353/.570839`;
   - level3: `.55499/.44501` at `.166521/.243341`;
   - level5: `.15208/.84792` at `.048367/.361116`.
   Each Y value is realizable by a 3-symbol q; hence all class s=3 and
   `barG=G2` per active level. Levels4,6,7,8 have μ=v=0 and contribute zero
   (deterministic class1, barG=G2=0). Level0 has v=0, μ=.430449>0; it already
   has support3, barG=G2=0.
5. **Conclusion / obstruction:** barG is a valid crystal-specific lower bound
   and works at the actual n9 prefix ensemble (sum margin `+.00628815`), but
   it is **not distribution-free**: with only global `(μ,v,m3)` an adversary
   can force all mass into the s=3 class, making barG equal `G2` and restoring
   the `.000944107234` shortfall. So support conditioning cannot yield an
   all-n uniform positive c n bound unless class masses/conditional moments
   are themselves bounded from below/above or additional structure beyond the
   three global moments is proved. `m3` alone does not help barG because its
   formula uses only class first two moments.
6. **No new R2/Rphi counterexample; no proof; no unconditional Theta claim.**
   Full G3/three-moment envelope verification against this worst-case remains
   w2; here barG worst-case exactly G2.

---

## 1. Formulas / derivation

For class `s` with range `Y∈[0,ln s]` and conditional first two moments
`(μ_s,v_s)`, sharp mean+variance bound:
```
G_s = ln[(d_s² e^{v_s/d_s}+v_s e^{−d_s})/(d_s²+v_s)],
d_s=ln s−μ_s;  G_1=0 (Y=0).
```
Two-stage Jensen:
`ln E[e^{−Y}] = ln Σ_s w_s E_s[e^{−Y}] ≥ ln Σ_s w_s exp(G_s−μ_s)`.
Thus `g=μ+lnE[e^{−Y}] ≥ barG=μ+lnΣ_s w_s exp(G_s−μ_s)`.
Adversarial all-s=3 tagging: `w_3=1, μ_3=μ,v_3=v`, giving
`barG=μ+ln exp(G(μ,v;ln3)−μ)=G2`. The Gauss two-point quadrature matches
`m0..m3` and lies in `(0,ln3]`, so global moment constraints do not prevent
the adversary. `barG` cannot be below `G2` because the constructed class
mixture is an admissible distribution with global `(μ,v)` and G2 is sharp
minimum over such distributions; hence worst-case exactly `G2`.

---

## 2. Status / missing

**Verified:** actual barG and residual; worst-case barG=G2; explicit
moment-matched positive adversaries; per-level sums and shortfall; no
R2/Rphi counterexample.

**Open:** distribution-free G3/three-moment envelope or any uniform
all-n lower bound; barG cannot provide one without class-specific
information. No unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase33/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/barG_worstcase.py
```
New script `scripts/barG_worstcase.py` -> `outputs/barG_worstcase.json`. Uses
copied `outputs/envelope_n9.json` from Phase32; no pycache/network/installs/
git; writes only this member directory.

---

## 4. Handoff to lead

- Actual barG reproduced: `ΣbarG=.027110716433` (vs actual gap
  `.027113328867`, residual `2.612e−6`), `R_J+ΣbarG=.006288146333`.
- **Worst-case distribution-free barG = base G2 = `.019878462866`**; adversary
  all support class `s=3`; `barG` uses only class μ,v so independent of m3.
  `R_J+ΣbarG_worst=−.000944107234` short `.000944107234`; no positive
  certificate distribution-free.
- Explicit Gauss two-point adversaries with same m1,m2,m3 and positive nodes
  in `(0,ln3]` for levels1,2,3,5 (residuals≤1e−16); nodes listed above/JSON.
- Support conditioning is crystal-specific; no all-n proof via barG; no
  unconditional Theta claim.
