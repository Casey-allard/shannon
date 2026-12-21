# Submission — c7-pod-s/c7-s-w4, Phase 18 (task-124)

**Scope:** `runs/phase18/pod_s_spectral/w4_rj_rfull_theory/` only. Prior dirs read-only.

## Results

- Definitions: `C_full=Σ_x p_x C_x=m^-2 Σ_{x,y}p_x p_y²W_xy²`, `R_full=−lnC_full−target`; `R_J=Σ_i−ln(EC_i)−target`. Jensen `R_J≤R2≤Rφ`, `R_full≤H−L`; R_full vs R2 not ordered.
- Values: H n3 `Rφ=.152490663,R2=RJ=R_full=.081251211`; uniform n3 `Rφ=2.219798673,R2=RJ=Rfull=2.110798232`; p1³ `Rφ=.983870797,R2=.791889079,RJ=R_full=.614999710`; p_outer n6 `R_full=2.184750498` (R_J not computed). H×H additive values `.304981326/.162502422/.162502422/.162502422`.
- Ray H→uniform n3: finite positive slopes from t=1e-4: R_J 2.19117, R_full 1.18632 (Rφ 9.80819 singular later, R2 2.56075). Values rise monotonically; R_full<R_J<R2 along ray but all above H. At H×H product ray slopes double: R_J 4.38234,R_full2.37263 by additivity.
- Local behavior: at deterministic C_i=1, E C_i(t)=1−a_i t ⇒ −ln(E C_i)≈a_i t finite positive; R_full finite. No φ +∞ barrier for RJ/Rfull; no negative slope/descent found. Nonproduct p_outer endpoint R_full>H; no α descent observed.
- No R_J/R_full≤0 candidate; no uniform proof; need global inequality for −ln(E C_i)/−lnC_full. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_RJ_Rfull_values.py`, `scripts/02_ray_RJ_Rfull.py`; `outputs/01_RJ_Rfull_values.json`, `outputs/02_ray_RJ_Rfull.json`.
