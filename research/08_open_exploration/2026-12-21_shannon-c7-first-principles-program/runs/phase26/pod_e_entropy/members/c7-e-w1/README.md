# c7-e-w1 — Phase 26: arbitrary-p R_J evaluator; **universal X-slice superadditivity is FALSE**

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 26 (`task-146`) |
| Target | Exact arbitrary-p `R_J` evaluator + X-slice recursion n1/n2/n3; verify known face values/surpluses incl p2 weighted discrepancy; random arbitrary p; Δ=`R_J(p)−Σw_aR_J(p_a)`; equality cases |
| Status | **COUNTEREXAMPLE VERIFIED:** w3 sparse n2 point (support indices `[15,30,35,36,40,41]`) gives parent `R_J=.230551524317`, weighted slice `R_J=.310792178046`, **`Δ=−.080240653729<0`**. Our random searches also find many negative Δ: n2 min `−.1185452358` (945/4686 samples negative), n3 min `−.0468426138` (360/1250 negative). Arbitrary-p `R_J` itself can be negative (n2 min `−.001572675`, 12/4686; n3 min `−.008731066`, 20/1250). n1 25,615 samples: min `≈0` (`−2.3e−16` roundoff), no negative. **Universal superadditivity is refuted; iteration cannot prove even R_J≥0.** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase25.md](README_phase25.md),
[README_phase24.md](README_phase24.md), [README_phase23.md](README_phase23.md).
Natural logs. For **arbitrary p on V_n**:
`m=p^TW_{u1}^{⊗n}p`, `K_x(y)=p_yW_xy/m` (unnormalized row; row mass
`R_x=Σ_yK_xy` may differ from1!), `q(prefix)=p_x·den(prefix)` with
`den=Σ_{suffix}K`; `C_i=prefix collision`, `E[a]=Σ_{x,y}p_xK_xy a(x,y)`,
`target=E[a]ln(1/u1)`, `R_J=Σ_i−ln(E C_i)−target`.
For slice `p_a=p(a,·)/w_a`, `R_J` is evaluated by the same formula on `V_{n−1}`
with its own slice energy. `Δ=R_J(p)−Σ_aw_aR_J(p_a)`.

**Evaluator correction (resolves p2 discrepancy):** Phase-25 w1 `rj_r2`
normalized conditional rows and used leaf weight `p_x∏q` **without** the root
row mass `Σ_yK_xy`; for nonstationary slices this under-reports E C and R_J.
Correct arbitrary evaluator uses unnormalized K and prefix den:
`EC_i=Σ_xΣ_prefix p_x·num/den`, `EL_i=Σ_xΣ_prefix p_x·den·(−ln C)`.
Validated against independent brute leaf walk and `fast_rj.fast_metrics`.
Therefore **p2 weighted slice R_J=.120481872587** (w4/w3), not `.110084` (w2).
H line slices remain R_J=R2=0.

---

## 0. Outcome in one screen

1. **Exact arbitrary-p evaluator implemented** (`scripts/rj_slicing.py`):
   unnormalized `K`, prefix masses `den`, vectorized EC levels and R2.
   Validated on face values and independent brute-force recursion; p2 slice
   values now `[.185725,0,.041478,.041478,0,.185725,.399924]` by a=0..6,
   masses `[.17299,.122005,.150299,.150299,.122005,.17299,.109412]`,
   weighted `.120481872587`, parent `.234696531457`, **Δ=+.114214658869**.
2. **Universal superadditivity REFUTED** by w3 point, independently reproduced
   exactly:
   ```
   n=2, u1, support=[15,30,35,36,40,41],
   weights=[.0030055245,.3862063932,.2562960553,.1029472189,
            .1041627264,.1473820817]
   parent R_J          = .2305515243172555
   weighted slice R_J  = .3107921780460451
   Delta               = -.08024065372878958  < 0.
   ```
   Slices by first coordinate: masses `.0030055245` (a=2), `.3862063932`
   (a=4), `.6107880823` (a=5); slice R_J `0,0,.508837986615`; weighted sum
   `0+.3862063932*0+.6107880823*.5088379866=.3107921780`.
   Independent brute leaf walk matches parent EC `[.8944822938,.7139116443]`
   and R_J `.230551524317`.
3. **Random arbitrary-p search confirms broad failure:**
   - **n2** 4686 samples (Dirichlet α .05–5, sparse supports2–40,
     near-crystal, all affine line crystals): **945 negative Δ (20.2%)**;
     min Δ **−.1185452358** at sparse5 (parent R_J `.0584926579`, weighted
     slice `.1770378937`). **12 negative parent R_J**, min **−.0015726748**
     at sparse3 support `[(2,.027818),(23,.080696),(43,.891486)]`.
     Equality count443 (mostly independent-set/point/near-crystal; see §3).
   - **n3** 1250 samples (Dirichlet, sparse1–200, near-crystal, sparse⊗p2):
     **360 negative Δ (28.8%)**; min Δ **−.0468426138** at sparse3 support
     `[(172,.1658),(173,.066492),(238,.767708)]` (parent `.0128174907`,
     weighted `.0596601045`). **20 negative parent R_J**, min **−.0087310656**
     at sparse3. Equality count127.
   - **n1** 25,615 samples: min R_J `−2.3e−16` (roundoff zero), **0 negative**;
     equality count1439 (near point/independent-set numerical zeros).
4. **Known face values / surpluses** (u1 kernel for all, parent -> weighted
   slice -> Δ):
   - H `.0812512111 -> 0 -> +.0812512111` (line slices R_J=0).
   - p2 `.2346965315 -> .1204818726 -> +.1142146589`.
   - p1² `.4099998068 -> .2049999034 -> +.205`; p1³ `.6149997102 -> .41 ->
     +.205`; p1⁴ `.82 -> .615 -> +.205`; p1⊗p2 `.4396964349 -> .2346965315 ->
     +.2049999034`.
   - uniform n2 `1.4071988216 -> .7035994108 -> +.7035994108`; uniform n3
     `2.1107982324 -> 1.4071988216 -> +.7035994108`.
   - S62 at u1 `.1681479061 -> .1161623559 -> +.0519855502`; S65
     `.1874196949 -> .1263591029 -> +.0610605919`; p* `.2132094319 ->
     .1450393593 -> +.0681700727`; S20 `.1645721856 -> .0921986998 ->
     +.0723734858`.
5. **Iteration identities** (known points; leaf = weighted n1 R_J):
   H leaf0, surplus levels `[.081251,0]`; p2 leaf `.120482`, surplus
   `[.114215]`; p1³ leaf `.205`, surplus `[.205,.205]`; uniform n3 leaf
   `.703599`, surplus `[.703599,.703599]`; S62 leaf `.054765`, surplus
   `[.051986,.061397]`; S65 leaf `.047192`, surplus `[.061061,.079167]`;
   p* leaf `.082633`, surplus `[.068170,.062407]`; S20 leaf `.092199`, surplus
   `[.072373]`. Identity `R_J=leaf+Σsurplus` holds to roundoff. Since Δ can be
   negative, iteration has no sign and cannot prove R_J≥0 all-n.
6. **No proof; no unconditional Theta claim.** Superadditivity is false even
   though many structured face points have positive Δ; arbitrary-p R_J can be
   negative. This does not refute the valid face/window lower bounds or the
   corridor.

---

## 1. Evaluator and p2 discrepancy resolution

`eval_p(p,n,s=u1)`:
```
m=pᵀWp; K=(p_y W_xy)/m; Kt=K.reshape(N,7,...,7)
for i: counts=sum_{suffix>i}Kt; den=sum_z counts; num=sum_z counts²
EC_i=Σ_x,prefix p_x*num/den
EL_i=Σ_x,prefix p_x*den*(-ln(num)+2ln den)
R_J=Σ-ln EC_i - target; R2=ΣEL_i-target
target=(Σ_{x,y}p_xK_xy a_xy)ln(1/s)
```
No row-sum=1 assumption. For p2 slices (`p2` exact support21):
a=0..6 slice R_J `[.185725,0,.041478,.041478,0,.185725,.399924]`,
masses `[.17299,.122005,.150299,.150299,.122005,.17299,.109412]`,
weighted `.120481872587`, Δ `.114214658869`. This matches w4/w3 corrected
values; w2 `.110084` came from omitting root row mass on nonstationary
slices and is superseded. H slices R_J=0 unchanged.

---

## 2. Counterexamples and random search

All supports/weights of the w3 point are in `outputs/rj_slicing.json`
(`n2_counterexample_w3` not separately stored, but values reproduced above;
our random lowest-Δ n2 point, n2 negative-R_J point, n3 lowest-Δ point are
stored with weights). Summary:

| family | count | negative Δ | min Δ | negative R_J | min R_J | equality Δ |
|---|---:|---:|---:|---:|---:|---:|
| n1 arbitrary | 25615 | 0 (Δ=R_J) | ≈−2.3e−16 | 0 | ≈−2.3e−16 | 1439 |
| n2 arbitrary | 4686 | **945** | **−.1185452358** | **12** | **−.0015726748** | 443 |
| n3 arbitrary | 1250 | **360** | **−.0468426138** | **20** | **−.0087310656** | 127 |

n2 min-Δ sparse5: parent `.0584926579`, weighted `.1770378937`; n3 min-Δ
sparse3: parent `.0128174907`, weighted `.0596601045`. Equality cases are
dominated by point masses, near-crystal tiny-mass distributions, and
distributions supported on independent sets in `C7`/`C7^⊠n` (where W is
diagonal on support so q is deterministic, R_J=0 and slices deterministic).
Also test: n1 edge uniform R_J `.40425177>0`; uniform n1 `.70359941`.

---

## 3. Equality cases observed

- **n1 exact equality (R_J=0):** distributions supported on an independent
  set of `C7` (no adjacent support pairs); W diagonal on support, q(y=x)=1,
  C=1, target0. Examples: point masses, uniform on `{0,2}` (nonadjacent),
  near-crystal limits. Edge uniform `.5,.5` is not equality (`.40425`).
- **n2/n3 equality Δ=0:** point masses/deterministic distributions;
  independent-set-supported arrays (including non-adjacent sparse values and
  affine-line crystals whose points have no W-adjacency); limits near these.
  No non-crystal positive-R_J equality was identified; our H slice is
  R_J=0 with Δ0. Equality count443 n2/127 n3 mostly sparse/near-crystal.
- These equality families do not rescue iteration: Δ is negative away from
  them, and arbitrary R_J can be negative.

---

## 4. Reproduction

From `runs/phase26/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/rj_slicing.py
```
Artifacts: `scripts/rj_slicing.py` -> `outputs/rj_slicing.json`.
Independent verification commands in transcript used `eval_p`, brute leaf
walk, and `fast_rj.fast_metrics` on w3 support `[15,30,35,36,40,41]`.
No pycache/network/installs/git; writes only this member directory.

---

## 5. Handoff to lead

- **UNIVERSAL SUPERADDITIVITY FALSE (verified independently):** w3 n2 sparse
  support `[15,30,35,36,40,41]`: parent R_J `.230551524317`, weighted slice
  `.310792178046`, **Δ=−.080240653729**. Our brute walk matches.
- Our random search: n2 945/4686 negative Δ, min **−.1185452358**, 12 negative
  R_J min **−.0015726748**; n3 360/1250 negative Δ, min **−.0468426138**, 20
  negative R_J min **−.0087310656**; n1 25615 samples min≈0 no negative.
- Known p2 weighted slice R_J **.120481872587** (Δ+.1142146589); w2 `.110084`
  wrong due missing root row mass in arbitrary slices. H weighted0 Δ+.081251.
- Iteration identities hold but signs not; no all-n proof via this inequality.
  No unconditional Theta claim.
