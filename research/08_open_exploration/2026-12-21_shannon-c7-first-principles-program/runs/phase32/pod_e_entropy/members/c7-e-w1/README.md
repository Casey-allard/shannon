# c7-e-w1 — Phase 32: per-level collision moments and support-sharpened envelope at n9 best-R2 shear

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 32 (`task-164`) |
| Target | Exact per-level `C_i/Y_i=−ln C_i` distributions, `μ_i,v_i`, support sizes at n9 best-R2 shear; recompute `ΣG` with `L=ln3` and independent moment check; verify root; test per-level `L_i=ln s_i` and support-class refinement |
| Status | **Reproduced exactly:** `D0=39`, target `1.649547815037`, `R_J=−.020822570100`, `R2=.006290758767`, gap `.027113328867`. Per-level **`ΣG(L=ln3)=.019878462866`**, so `R_J+ΣG=−.000944107234`, short by `.000944`. Per-level max support is `3` at every non-deterministic level (levels4,6,7,8 deterministic `s=1,C=1,Y=0`), so `L_i=ln(smax_i)` gives **no change**. Support-class-split envelope is weaker (`ΣG_class=.00001720`), because it drops between-class mean variation; does not close gap. Two-point extremal formula validated to `≤2.7e−16` at all levels. No proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase31.md](README_phase31.md), [README_phase30.md](README_phase30.md).
Natural logs. Plane K rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),
(0,0,0,0,0,0,1,2,3)`; baseline uniform `H=K⊥` row support `D0=39` offsets;
`Z=2.41597735261586`; `Y_i=−ln C_i∈[0,ln3]`.

---

## 0. Outcome in one screen

1. **Exact per-level distribution extracted** (`scripts/envelope_n9.py`)
   from the complete 39-leaf D0 trie: at each level all prefix weights/C/Y/
   support atoms are stored in `outputs/envelope_n9.json` (`levels[i].atoms`,
   plus grouped `hist` by exact C,Y,s). Node counts per level
   `[1,3,7,11,23,23,39,39,39]`.
2. **Exact values:**
   ```
   D0=39, Z=2.41597735261586, E[a]=2.80124395554572
   target=E[a]ln(1/u)=1.64954781503681
   R_J=-.02082257009973   R2=.00629075876710   gap=.02711332886684
   Σg_i = Σ[μ_i+ln E C_i] = .02711332886684 (identity verified)
   ```
3. **Per-level μ, v, EC, support and envelopes:**

   | i | nodes | EC_i | μ_i=E Y | v_i=Var Y | s_max / support mass s=1,2,3 | g_i actual | G_i(L=ln3) | g_i−G_i |
   |---:|---:|---:|---:|---:|---|---:|---:|---:|
   | 0 | 1 | .650216817 | .430449407 | 0 | 3 / (0,0,1) | 0 | 0 | 0 |
   | 1 | 3 | .819798773 | .201015804 | .00479871 | 3 / (0,.207041,.792959) | .002319437 | .001819287 | .000500149 |
   | 2 | 7 | .610892988 | .510114941 | .02992228 | 3 / (.100206,.171278,.728516) | .017281464 | .012555849 | .004725615 |
   | 3 | 11 | .818746807 | .200706920 | .00145749 | 3 / (0,.463994,.536006) | .000726528 | .000552130 | .000174398 |
   | 4 | 23 | 1.000000 | 0 | 0 | 1 / (1,0,0) | 0 | 0 | 0 |
   | 5 | 23 | .735823056 | .313551502 | .01261325 | 3 / (.100206,.145621,.754173) | .006785900 | .004951196 | .001834704 |
   | 6 | 39 | 1.000000 | 0 | 0 | 1 / (1,0,0) | 0 | 0 | 0 |
   | 7 | 39 | 1.000000 | 0 | 0 | 1 / (1,0,0) | 0 | 0 | 0 |
   | 8 | 39 | 1.000000 | 0 | 0 | 1 / (1,0,0) | 0 | 0 | 0 |

   Levels4,6,7,8 deterministic `C=1,Y=0,s=1`; level0 has `s=3` but C constant
   (v=0) so g=G=0. All non-deterministic levels have `s_max=3`.
4. **Sharp mean+variance envelope** for `Y∈[0,L]`:
   ```
   G(μ,v;L)=ln[(d² e^{v/d}+v e^{-d})/(d²+v)],  d=L−μ
   ```
   derived from two-point extremal: mass `v/(d²+v)` at `Y=L`,
   mass `d²/(d²+v)` at `Y=μ−v/d`. Independent two-point check reproduces G at
   every level with residual `≤2.7e−16`; actual g_i≥G_i at all levels
   (totals: actual `.027113328867` vs G `.019878462866`).
5. **Root check:** with `L=ln3`,
   **`ΣG=.01987846286595`**, **`R_J+ΣG=−.00094410723378<0`**; shortfall
   from `−R_J=.02082257009973` is **`.00094410723378`**. Equivalently
   `R_J+ΣG` misses positivity of R2 by `.000944`; R2 itself is
   `.006290758767` positive. Shortfall levels: mostly level2 `.004725615`,
   level5 `.001834704`, level1 `.000500149`, level3 `.000174398`.
6. **Per-level `L_i=ln s_i` refinement:** since every non-deterministic level
   has `s_max=3`, `L_i=ln3` equals global; no change (`ΣG_smax` same
   `.019878462866`). Deterministic levels L=0 and Y=0 unchanged. So per-level
   range alone does **not** close the gap.
7. **Support-class-split envelope:** splitting each level by prefix support
   `s∈{1,2,3}` and applying `G(μ_s,v_s;ln s)` weighted by mass gives only
   `ΣG_class=.0000172017` (`R_J+ΣG_class=−.02080537`), much weaker than
   global G, because it discards between-class mean variation in
   `ln E[e^{-Y}]`. It is a valid but non-tight lower bound; not closing.
   Higher-moment/atomic/SOS envelope not completed here; no proof of
   `R2≥0`; no unconditional Theta claim.

---

## 1. Formula / independent check details

`G(μ,v;L)` two-point construction:
`a=μ−v/d`, `p_upper=v/(d²+v)`, `p_lower=d²/(d²+v)`, `d=L−μ`.
Then mean=`p_upper L+p_lower a=μ`, var=`(L−μ)(μ−a)=v`, and
`G=μ+ln[p_lower e^{−a}+p_upper e^{−L}]`, algebra equals the displayed
formula. `twopoint_formula_resid` in JSON is `g_twopoint−G`; max abs
`2.7e−16`. This validates formula algebra; it is the sharp marginal
mean+variance envelope (two-point extremal).

Actual per-level g_i =μ_i+ln EC_i; `Σμ_i=R2+target`,
`Σg_i=R2−R_J=.027113328867`. Full atoms and grouped histograms are in JSON
for independent audit.

---

## 2. Status / missing

**Verified:** exact D0=39 trie atoms; per-level EC/μ/v/support; deterministic
levels; root ΣG and shortfall `.000944107234`; formula two-point check;
L_i=smax no change; support-class envelope weaker.

**Missing:** a valid support-aware/higher-moment/atomic inequality strong
enough to make `R_J+ΣG≥0` at this crystal, or a proof constant. Support
range alone cannot do it because all active levels saturate `smax=3`.
No R2/Rphi counterexample; `R2=.006290758767>0` remains; no unconditional
Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase32/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/envelope_n9.py
```
New script `scripts/envelope_n9.py` -> `outputs/envelope_n9.json`. Uses
copied `phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- Exact n9 baseline distributions extracted; D0=39, nodes
  `[1,3,7,11,23,23,39,39,39]`; EC `[.650216817,.819798773,.610892988,
  .818746807,1,.735823056,1,1,1]`; deterministic levels4,6,7,8.
- μ/var table above; actual gap `.027113328867`; `ΣG(L=ln3)=.019878462866`;
  **`R_J+ΣG=−.000944107234`** (short `.000944107234`), matching root quick
  `.01987846/.02082257/.000944`.
- Per-level smax=3 at all active levels, so `L_i=ln s_i` gives no change;
  support-class split `ΣG=.0000172` is weaker (loses between-class mean
  variation). Two-point formula validated residual≤2.7e−16.
- Gap not closed by support range alone; no proof; no unconditional Theta
  claim.
