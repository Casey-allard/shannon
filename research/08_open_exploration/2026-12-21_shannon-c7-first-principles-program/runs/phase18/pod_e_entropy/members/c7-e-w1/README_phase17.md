# c7-e-w1 — Phase 17: coordinate-mean collision bound `R_J` and per-coordinate margins

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 17 (`task-120`) |
| Target | Compute valid `R_J=Σ_i −ln(E C_i)−target ≤ R2` (per-level Jensen) at all candidates; verify pilot; find min/negative; compare R_J/Rrep/R2/Rphi; per-coordinate table |
| Status | **All computed candidates `R_J>0`; no negative R_J, no violation of `R_J≤R2`.** Minimum `R_J=.08125121` at H u1 (also per n `.02708374`). `R_J` vs `R_rep` is not ordered. **Additional candidate `R_full=−ln C_full−target` (old full-row candidate) is also positive on all rows and ≤R2 in aggregate, but per-x inequality fails at p2 for 11/21 x; candidate only, not proved.** Uniform proof of `R_J≥c n>0` remains open; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase16.md](README_phase16.md),
[README_phase15.md](README_phase15.md), [README_phase14.md](README_phase14.md).
Natural logs. `C_i` sequential conditional collisions,
`R2=Σ_i E[−ln C_i]−target`,
`R_rep=−ln E_q[∏C_i]−target`, `Rphi=Σ_i Eφ(C_i)−target`,
`target=nΛ_n ln(1/s)`. Define
```
R_J := Σ_i −ln(E C_i) − target,   target = n Lambda ln(1/s).
```
Per-level Jensen `−ln(E C_i)≤E[−ln C_i]` (strict unless `C_i` constant) gives
`R_J≤R2`. Also `R2≤Rphi≤H−L`; `R_J` is valid but not ordered against
`R_rep` (both are Jensen collapses of R2 in different directions).

---

## 0. Outcome in one screen

1. **`R_J` implemented from the exact per-level mean collisions `E C_i`**
   (already computed in Phase 14 from full sequential conditional rows).
   Checked `R_J≤R2` on every direct/branch/product row (zero violations).
2. **Lead pilot reproduced exactly to displayed digits:**

   | point | n | `E C_i` | `R_J` | `R_rep` | `R2` | `Rphi` |
   |---|---:|---|---:|---:|---:|---:|
   | p1 | 1 | [.709737] | **.20499990** | .20499990 | .26396303 | .32795693 |
   | p2 | 2 | [.739722,.850667] | **.23469653** | .25355816 | .31146875 | .43168535 |
   | H u1 | 3 | [.587847,1,1] | **.08125121** | .08125121 | .08125121 | .15249066 |
   | H s=.6 | 3 | [.533161,1,1] | .16662106 | .16662106 | .16662106 | .19729846 |
   | S62 s=.6 | 3 | [.770136,.874110,.929762] | **.21074461** | .23303594 | .28790137 | .40748063 |
   | p* s=.6 | 3 | [.831871,.859100,.890986] | **.25273391** | .22822529 | .34380106 | .48309750 |
   | n2 S20 s=.6 | 2 | [.803039,.880569] | **.19338871** | .20374654 | .26209752 | .35922273 |
   | uniform n1 | 1 | [.362994] | .70359941 | .70359941 | .70359941 | .73993289 |
   | uniform n2 | 2 | [.362994,.362994] | 1.40719882 | 1.40719882 | 1.40719882 | 1.47986578 |
   | uniform n3 | 3 | [.362994]×3 | 2.11079823 | 2.11079823 | 2.11079823 | 2.21979867 |

3. **All candidates positive; minimum `R_J=.08125121` at H u1**, also minimum
   per n `.02708374` (H u1 and all H^m). No negative `R_J` found among 23 direct
   + BranchA rows and 9 scaled product rows. Other values: p1² `.40999981`;
   p1³ `.61499971`; p1⊗p2 `.43969643`; p2² `.46939306`; p1²⊗p2 `.64469634`;
   p1⁴ `.81999961`; S65 `.23244166`; BranchA n1 s=.56 `.20559500`,
   s=.58 `.20745468`, s=.60 `.20850467`, s=.625 `.12999149`.
4. **Comparison / hierarchy:**
   - `R_J≤R2` on all rows (Jensen; verified zero violations).
   - `R_rep≤R2` on all rows.
   - `R_J` vs `R_rep` is **not ordered**: p1 equal; p2 `R_J=.234697<R_rep=.253558`;
     p* `R_J=.252734>R_rep=.228225`; S62 `.210745<.233036`; S20
     `.193389<.203747`; H/uniform equal. Both remain ≤R2.
   - `R2≤Rphi≤H−L`; e.g. p2 `.234697<.253558<.311469<.431685<.448010`.
5. **Per-coordinate target allocation exposes the obstacle.** Taking equal
   target share `target/n=Λln(1/s)` per coordinate, margins
   `−ln(E C_i)−target/n` are negative at some later coordinates:
   H u1 share `.150012`, margins `[+.381276,−.150012,−.150012]` (C=[.5878,1,1])
   total `.081251`; S62 share `.085940`, margins
   `[+.175248,+.048609,−.013113]` total `.210745`;
   S65 margins `[+.185883,+.065926,−.019367]`.
   p* margins `[+.117865,+.085656,+.049213]` all positive;
   p2 margins `[+.187221,+.047476]`; p1 `+.205`.
   Thus no pointwise-in-coordinate proof is possible: deterministic late rows
   lose against the equal target share; positivity is global/cross-coordinate.
6. **Product scaling:** per-level `E C_i` concatenate and `R_J`, target add, so
   `R_J(p⊗r)=R_J(p)+R_J(r)` (verified on p1²,p1³,p1⁴,p1⊗p2,p2²,p1²⊗p2,p1⊗p2⊗p1
   to `≤1e-12`). Scaled: H² n6 `.16250242`; H³ `.24375363`; H⁴ `.32500484`;
   p1⁵ `1.02499952`; p1⁶ `1.22999942`; p2³ `.70408959`;
   p1²⊗p2² `.87939287`; H⊗p1 `.28625111`; H⊗p2 `.31594774`. All positive.
7. **No proof of uniform `R_J≥c n>0`.** `R_J` is the weakest/simplest
   coordinate-mean bound; p* shows it can be above R_rep, p2 below. It only
   uses `E C_i`; a proof requires relating mean conditional collisions to the
   energy target `nΛln(1/s)`, including late deterministic rows (H, S62/S65
   negative local margins). No counterexample found; if a negative `R_J`
   appeared it would kill only this intermediate relaxation, not R2/Rphi/Rrep.

---

## 1. Per-coordinate table (key points)

`target share = target/n`; margin `m_i=−ln(E C_i)−target/n`; sum of margins
equals `R_J`. Artifacts: `outputs/rj_bound.json`, `scripts/rj_bound.py`.

| point | n | `[E C_i]` | `[−ln E C_i]` | target/n | `[m_i]` | `R_J` |
|---|---:|---|---|---:|---|---:|
| p1 | 1 | [.709737] | [.342860] | .137860 | [+.205000] | .20499990 |
| p2 | 2 | [.739722,.850667] | [.301480,.161735] | .114259 | [+.187221,+.047476] | .23469653 |
| p1³ | 3 | [.709737]×3 | [.342860]×3 | .137860 | [+.205000]×3 | .61499971 |
| p1⊗p2 | 3 | [.709737,.739722,.850667] | [.342860,.301480,.161735] | .122126 | [+.220734,+.179354,+.039608] | .43969643 |
| H u1 | 3 | [.587847,1,1] | [.531288,0,0] | .150012 | [+.381276,−.150012,−.150012] | .08125121 |
| H s=.6 | 3 | [.533161,1,1] | [.628933,0,0] | .154104 | [+.474829,−.154104,−.154104] | .16662106 |
| uniform n3 | 3 | [.362994]×3 | [1.013369]×3 | .309770 | [+.703599]×3 | 2.11079823 |
| S62 | 3 | [.770136,.874110,.929762] | [.261188,.134549,.072827] | .085940 | [+.175248,+.048609,−.013113] | .21074461 |
| S65 | 3 | [.759284,.856054,.932274] | [.275379,.155421,.070129] | .089496 | [+.185883,+.065926,−.019367] | .23244166 |
| p* | 3 | [.831871,.859100,.890986] | [.184078,.151870,.115427] | .066213 | [+.117865,+.085656,+.049213] | .25273391 |
| n2 S20 | 2 | [.803039,.880569] | [.219352,.127187] | .076575 | [+.142777,+.050612] | .19338871 |
| uniform n1 | 1 | [.362994] | [1.013369] | .309770 | [+.703599] | .70359941 |
| uniform n2 | 2 | [.362994]×2 | [1.013369]×2 | .309770 | [+.703599]×2 | 1.40719882 |

BranchA n1 exact rational grid: s=.56 `R_J=.20559500` (EC[.710950]);
s=.58 `.20745468` (EC[.716110]); s=.60 `.20850467` (EC[.721824]);
s=.625 `.12999149` (EC[.819668]).

---

## 2. R_J vs R_rep / R2 / Rphi and scaling

Artifacts: `outputs/rj_bound.json`, `outputs/sequential_chain.json`,
`outputs/rep_scaling.json`.

- `R_J≤R2` all rows (checked; zero violations). Per-level Jensen gap
  `R2−R_J=Σ_i(E[−ln C_i]+ln E C_i)≥0`; equality at p1 (C_i values? E[−lnC]=−lnEC?
  since C_i deterministic given x? p1 row collision C=ΣK² same for both x? yes),
  H, uniform; positive at p2,S62,S65,p*,S20,products.
- `R_J` is **not comparable** to `R_rep`: p2 `.234697<.253558`, p*
  `.252734>.228225`, S62 `.210745<.233036`, S20 `.193389<.203747`; p1/H/
  uniform equal (where Z constant or E Z=exp(E lnZ)). Both ≤R2.
- Product additivity: `R_J(p⊗r)=R_J(p)+R_J(r)`. Scaled values:
  H² n6 `.16250242` (=2H); H³ `.24375363`; H⁴ `.32500484`;
  p1⁵ `1.02499952`; p1⁶ `1.22999942`; p2³ `.70408959`;
  p1²⊗p2² `.87939287`; H⊗p1 `.28625111`; H⊗p2 `.31594774`.
  Product check diffs ≤1e-12 for p1²,p1³,p1⁴,p1⊗p2,p2xp1,p2²,p1²⊗p2,
  p1⊗p2⊗p1.
- Minimum `R_J=.08125121` absolute and `.02708374/n` at H u1; no negative.

---

## 2b. Additional candidate `R_full` (old full-row collision formula)

`C_full:=E_q[Σ_y K_x(y)²]=m^{-2}Σp_xp_y²W_xy²` (the old closed-form
candidate, **not** `E[Z]`); `R_full:=−ln C_full−target`. Artifacts:
`outputs/rfull_bound.json`, `scripts/rfull_bound.py`.

- **Values positive; no negative R_full.** p1 `.20499990`; p2
  `C_full=.612973525`, **R_full=.26091468**; H u1 `.08125121`; H s=.6
  `.16662106`; uniform n1 `.70359941`, n2 `1.40719882`, n3 `2.11079823`;
  S62 `C_full=.606900915`, R_full `.24157123`; S65 `.25948500`; p*
  `C_full=.645978919`, R_full `.23834819`; n2 S20 `C_full=.695283936`,
  R_full `.21028498`; p1⊗p2 `.46591458`; p2² `.52182935`; p1⁴ `.81999961`.
- **Aggregate check `R_full≤R2`:** holds on all 32 rows within tolerance
  (no violation >1e-12; uniform diff +2.6e-14 rounding). It is **not proved**
  and is not a consequence of per-level Jensen, because
  `C_full≠E[Z]`; `R_full` can be above `R_rep` and `R_J` (e.g. p2
  `.260915>.253558>.234697`; S62 `.241571>.233036>.210745`;
  S20 `.210285>.203747>.193389`), while for p* `R_full=.238348 > R_rep=.228225` but `< R_J=.252734`.
  So `R_full` is a **separate candidate**, not ordered relative to
  R_rep/R_J; only empirical `R_full≤R2`.
- **Per-x inequality fails at p2 for 11/21 x:** comparing
  `Σ_i E[−ln C_i|X=x]` with `−ln R_x`, `R_x=Σ_yK_x(y)²`, at p2 n2 the
  inequality fails for 11 of 21 support states (e.g. x indexed 4:
  lhs=.9101 < −lnR=.9889; x=5: .4855<.4964; x=17: .9986<1.0234;
  x=44:.7876<.8483; x=48:1.4846<1.5259). Hence no pointwise per-x Jensen
  proof of `R_full≤R2` exists; aggregate `R_full≤R2` is empirical only.
- **Products:** `C_full` multiplicative, `R_full` additive; scaled
  H² `.16250242`; p1⁵ `1.02499952`; p2³ `C_full=.23031655`, R_full
  `.78274403`; H³ `.24375363`; all positive; aggregate ≤R2 holds.
- **Status:** `R_full` is a candidate lower bound only; cannot replace actual
  `E[Z]`/Rrep/R2; if a negative or `R_full>R2` appears it kills only this
  candidate. No negative found; H u1 remains min `.08125121`.

## 3. Status / missing lemma

**Valid:** `R_J=Σ_i−ln(E C_i)−target≤R2`, all probabilities `C_i`; all tested
points positive; no negative found.

**Missing proof:** uniform `R_J≥c n>0` for all window global minimizers. It
would imply `R2≥c n`, hence `H−L≥c n`, TRMI(`c/lnθ`) and conditional
`Theta<θ` via Phase-7. No proof; no counterexample. The per-coordinate table
shows local margins can be negative at deterministic later coordinates (H,
S62/S65), so a pointwise per-coordinate proof is impossible; a global/inductive
argument across coordinates is needed. If a negative `R_J` were found it would
falsify only this intermediate Jensen collapse, not R2/R_phi/R_rep. No
unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase17/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-17 script:
- `rj_bound.py` -> `outputs/rj_bound.json`
Uses copied `sequential_chain.py`/`sequential_chain.json` (Phase 14-16, with
`EC_levels,R2,Rphi,Rrep,EZ`) and `brancha_rep.json`. Copied Phase-0..16
scripts/outputs remain; no pycache/network/installs/git; writes only this
member directory.

---

## 5. Handoff to lead

- Verified `R_J` pilots exactly: p1 `.20499990`; p2 `.23469653`; p1²
  `.40999981`; p1³ `.61499971`; p1⊗p2 `.43969643`; H u1 `.08125121` (min);
  H s=.6 `.16662106`; uniform `.70359941/1.40719882/2.11079823`; S62
  `.21074461`; S65 `.23244166`; p* `.25273391`; S20 `.19338871`.
- All 23 direct+BranchA rows and 9 scaled products positive; no negative R_J;
  `R_J≤R2` holds everywhere; `R_J`/`R_rep` unordered; hierarchy
  `R_J≤R2≤Rphi≤H−L` (R_rep also ≤R2).
- Per-coordinate mean collision/entropy-margin table in `rj_bound.json`;
  H/S62/S65 late-coordinate margins negative vs equal target share, so proof
  must be global/cross-coordinate.
- Additional candidate `R_full=-ln C_full-target`: positive all rows, min H u1
  .08125121; p2 .26091468; aggregate R_full<=R2 holds all rows empirically,
  but per-x inequality fails 11/21 at p2; `R_full` can exceed R_rep/R_J;
  candidate only, not proved.
- Missing lemma: uniform `R_J≥c n>0`; no proof/counterexample. Only this
  relaxation dies if negative; R2/Rphi/Rrep remain.
