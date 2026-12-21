# c7-e-w1 — Phase 15: a-distribution and support-size gap `Sgap`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 15 (`task-115`) |
| Target | Compute exact a-distribution under q and support bound `Sgap=E[log C(n,a)+a ln2]−μ ln(1/s)` for all known candidates; test `Sgap≥κμ`, equality cases, min; compare Rphi/R2 |
| Status | **All computed candidates have `Sgap>0`; no negative Sgap and no failure of `Sgap≥κμ` found.** Minimum `Sgap=.0244143935` at p1 n1 u1 (also min per n); minimum `Λ=.129620369` at p* s=.6. Uniform proof of `Sgap≥c n>0` remains open |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase14.md](README_phase14.md),
[README_phase12.md](README_phase12.md), [README_phase11.md](README_phase11.md),
[README_phase10.md](README_phase10.md). Natural logs. `a=#{i:x_i~y_i}` under
`q(x,y)=p_xp_yW_xy/m`; `μ=E_q[a]=nΛ`; `L(a)=log C(n,a)+a ln2`;
`Sgap=E L(a)−μ ln(1/s)`; `κ=ln2−ln(1/u1)=.104284574798`;
`R_phi=Σ E φ(C_i)−nΛln(1/s)` (Phase 14); `R2=Σ E[−ln C_i]−nΛln(1/s)`.

---

## 0. Outcome in one screen

1. **Support bound proof verified.** Given `X=x` and `a=a(x,Y)`, the support
   of `Y` is contained in: choose the `a` adjacent coordinates
   (`C(n,a)` choices) and one of 2 directions per adjacent coordinate
   (`2^a`), so at most `C(n,a)2^a` states. Hence
   `H(Y|X)=H(Y,a|X)≥H(Y|X,a)≥E[log C(n,a)+a ln2]=E L(a)`, and
   `H(p)−L_n=H(Y|X)−μln(1/s)≥Sgap`.
2. **Crude lower bound `Sgap≥κμ` proved and tested.** Since
   `L(a)=log C(n,a)+a ln2≥a ln2`, `E L(a)≥μln2`, and
   `μln2−μln(1/s)=μ[ln2−ln(1/s)]≥μ[ln2−ln(1/u1)]=κμ` because `s≥u1`.
   Equality in `L(a)≥a ln2` iff `a∈{0,n}` a.s. (`C(n,a)=1`), so
   `Sgap=κμ` iff additionally `s=u1` (or μ=0). Verified `Sgap−κμ≥0` on
   every computed row (zero at p1, uniform n1, H u1, all u1 with a∈{0,n}).
   At H s=.6, a∈{0,3} so `E L=μln2`, but `Sgap>κμ` because `s=.6>u1`
   (`Sgap−κμ=.07063`).
3. **Lead pilot values reproduced exactly to displayed digits:**
   p1 `Sgap=.02441439` (`E L=.162275`, target `.137860`, μ=.234113, Λ=.234113);
   H u1 `.079699` (`E L=.529736`, target `.450037`);
   p* `.383228`; S62 `.343612`; S65 `.358724`.
4. **All known candidates `Sgap>0`; minimum is p1 n1 u1 `.0244143935`**
   (also minimum per n). The smallest `μ` and `Λ` are at p* s=.6:
   `μ=.388861`, `Λ=.129620369`; Sgap there is `.383228` due to interior-a
   `log C(3,a)` entropy. No negative Sgap or κμ failure found.
5. **Rphi/R2 comparison.** `Sgap` is a weaker lower bound than `R2`/`Rphi` at
   most rows, e.g. p1 `Sgap=.0244` vs `R2=.2640`, `Rphi=.3280`; H u1
   `.0797` vs `.08125`/`.15249`; H s=.6 `.1650` vs `.16662`/`.19730`;
   S62 `.3436` vs `R2=.2879`/`Rphi=.4075` (Sgap actually above R2 here);
   p* `.3832` vs `.3438`/`.4831`. No uniform ordering, but all positive.
6. **No uniform proof yet.** From `Sgap≥κμ`, a uniform positive gap would
   follow from any uniform positive lower bound `Λ≥Λ0>0` (then
   `Sgap≥κΛ0 n`). Known minimum Λ is `.129620` at p*; no lower bound on Λ
   for all global minimizers is proved. Alternatively interior-a extras
   `E log C(n,a)` can help, but p1 (n=1) has no interior-a and is tightest;
   any proof must handle n=1-type small entropy or show Λ bounded below.
   No counterexample to `Sgap≥c n` or `Λ≥Λ0` was found.

---

## 1. a-distribution and Sgap table

Artifact: `outputs/support_bound.json`, script `scripts/support_bound.py`.
`qa[a]=Pr_q[a]` (sum over compatible pairs with overlap count a);
`μ=Σ a qa[a]`; `E L=Σ qa[a](log C(n,a)+a ln2)`; target `=μln(1/s)`;
`Sgap=E L−target`.

| candidate | n | s | qa (a=0..n) | μ | Λ | E L | target | **Sgap** | κμ | eq a∈{0,n}? |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| **p1** | 1 | u1 | `[.765887,.234113]` | .234113 | .234113 | .162275 | .137860 | **+.024414** | .024414 | yes |
| uniform n1 | 1 | u1 | `[.473952,.526048]` | .526048 | .526048 | .364628 | .309770 | +.054859 | .054859 | yes |
| p1² | 2 | u1 | conv. | .468226 | .234113 | .573118 | .275721 | +.297397 | .048829 | no |
| p2 | 2 | u1 | `[.695342,.221249,.083410]` | .388068 | .194034 | .422346 | .228519 | +.193827 | .040470 | no |
| uniform n2 | 2 | u1 | conv. | 1.052095 | .526048 | 1.074890 | .619539 | +.455350 | .109717 | no |
| p1³ | 3 | u1 | `[.449256,.411980,.125932,.012832]` | .702340 | .234113 | 1.077782 | .413581 | +.664201 | .073243 | no |
| p1⊗p2 | 3 | u1 | `[.532553,.332240,.115680,.019527]` | .622181 | .207394 | .923353 | .366379 | +.556974 | .064884 | no |
| **H u1** | 3 | u1 | `[.745251,0,0,.254749]` | .764248 | .254749 | .529736 | .450037 | **+.079699** | .079699 | yes |
| H s=.6 | 3 | .6 | `[.698324,0,0,.301676]` | .905028 | .301676 | .627318 | .462311 | +.165006 | .094380 | yes (s>u1) |
| uniform n3 | 3 | u1 | `[.106464,.354500,.393465,.145571]` | 1.578143 | .526048 | 1.915608 | .929309 | +.986299 | .164576 | no |
| S62 | 3 | .6 | `[.701091,.163008,.066001,.069900]` | .504709 | .168236 | .601430 | .257819 | +.343612 | .052633 | no |
| S65 | 3 | .6 | `[.684669,.181098,.058202,.076032]` | .525595 | .175198 | .627212 | .268488 | +.358724 | .054811 | no |
| p* | 3 | .6 | `[.705607,.210024,.074272,.010098]` | .388861 | **.129620** | .581868 | .198640 | +.383228 | .040552 | no |
| n2 S20 s=.6 | 2 | .6 | `[.753303,.193585,.053112]` | .299809 | .149904 | .341994 | .153150 | +.188844 | .031265 | no |
| p1⁴ | 4 | u1 | `[.344079,.420707,.192900,.039310,.003004]` | .936453 | .234113 | 1.632449 | .551442 | +1.081007 | .097658 | no |
| p2² | 4 | u1 | `[.483500,.307687,.164948,.036909,.006957]` | .776136 | .194034 | 1.311234 | .457038 | +.854196 | .080939 | no |
| p1²⊗p2 | 4 | u1 | conv. | .856295 | .214074 | 1.475521 | .504240 | +.971281 | .089298 | no |
| n1 BranchA | 1 | .58 | exact | .232166 | .232166 | .160925 | .126467 | +.034458 | .024211 | yes (s>u1) |
| n1 BranchA | 1 | .60 | exact | .229958 | .229958 | .159395 | .117469 | +.041926 | .023981 | yes (s>u1) |
| p1⁵ n5 | 5 | u1 | conv. | 1.170566 | .234113 | 2.218399 | .689302 | +1.529097 | .122072 | no |
| p1⁶ n6 | 6 | u1 | conv. | 1.404679 | .234113 | 2.825709 | .827163 | +1.998546 | .146486 | no |
| p2³ n6 | 6 | u1 | conv. | 1.164205 | .194034 | 2.329981 | .685557 | +1.644424 | .121409 | no |
| **H² n6** | 6 | u1 | `[.555399,0,0,.379704,0,0,.064897]` | 1.528496 | .254749 | 2.196965 | .900074 | **+1.296891** | .159399 | no (a=3 interior) |
| H³ n9 | 9 | u1 | conv. | 2.292744 | .254749 | 4.112809 | 1.350111 | +2.762698 | .239098 | no |
| p1²⊗p2² n6 | 6 | u1 | conv. | 1.244363 | .207394 | 2.501215 | .732759 | +1.768457 | .129768 | no |
| H⊗p1 n4 | 4 | u1 | conv. | .998361 | .249590 | 1.204361 | .587898 | +.616463 | .104114 | no |
| H⊗p2 n5 | 5 | u1 | conv. | 1.152316 | .230463 | 1.705817 | .678556 | +1.027261 | .120169 | no |

`E L≥μln2` and `Sgap≥κμ≥0` hold at every row (max violation 0); equality
`Sgap=κμ` occurs exactly at u1 rows with `a∈{0,n}`: p1, uniform n1, H u1
(and all products with only a=0,n when n shared, e.g. none of H² because a=3
interior for n=6). Note H⊗H has a=3 interior at n=6, so `log C(6,3)>0` and
Sgap is much larger than κμ; tensor products do not generally preserve
`a∈{0,n}` equality (`a=0,3,6`, and 3 is interior when n=6).

- **Minimum Sgap:** `.0244143935` at p1 n1 u1. **Minimum Sgap/n:** same
  `.0244143935` (p1). **Minimum μ and Λ:** p* s=.6, `μ=.388861`,
  `Λ=.129620369`; next n2 S20 Λ=.149904; S62 .168236; p1 .234113.
- **No negative Sgap, no κμ failure.** Outside-window crystals have a=0
  (max codes) at s=1, where μ=0,Sgap=0; they are outside `[u1,.6]` and not
  included.

---

## 2. Sgap vs Rphi and R2

Artifacts: Phase-14 `outputs/sequential_chain.json` (now includes R2) and
`outputs/support_bound.json`. Examples (E L,target as above):

| point | Sgap | R2 | Rphi | H−L gap |
|---|---:|---:|---:|---:|
| p1 | .024414 | .263963 | .327957 | .328376 |
| p2 | .193827 | .311469 | .431685 | .448010 |
| H u1 | .079699 | .081251 | .152491 | .294035 |
| H s=.6 | .165006 | .166621 | .197298 | .359072 |
| S62 | .343612 | .287901 | .407481 | .419036 |
| S65 | .358724 | .315645 | .439650 | .449995 |
| p* | .383228 | .343801 | .483097 | .488371 |
| uniform n3 | .986299 | 2.110798 | 2.219799 | 2.239945 |

At most rows Sgap is smaller (weaker) than both R2 and Rphi (e.g. p1,
p2, H); at S62/S65/p* Sgap lies between R2 and Rphi. No uniform ordering; all
three are positive. `R2` is updated in `sequential_chain.json` from Phase 14
(per-level `ER2_levels` added) and matches Phase-14 synthesis minimum `.081251`
at H u1.

---

## 3. Analytic status / missing lemma

**Proved:**
1. support-size bound `H(Y|X)≥E L(a)` and `H−L≥Sgap`;
2. `L(a)≥a ln2`, hence `Sgap≥κμ` with `κ=.104284574798`, equality conditions
   `a∈{0,n}` a.s. and `s=u1`;
3. on tensor products, qa is convolution, `μ` and `E L` are computed from
   convolution; `Sgap` does not scale simply because `log C(n,a)` depends on
   total n (e.g. H×H: a=3 becomes interior for n=6 and E L increases).

**Missing uniform lemma:** prove `Sgap≥c n>0` for all window global minimizers.
The crude bound reduces this to a uniform lower bound `Λ_n≥Λ0>0`
(then `Sgap≥κΛ0 n`). No such lower bound is proved: known Λ ranges from
`.129620` (p*) up to `.526` (uniform); codes at s=1 have Λ=0; within
`[u1,.6]` no proof rules out small Λ. Alternatively extra `E log C(n,a)` from
interior-a distributions (p*, S62, S65, products) can compensate, but the
tightest Sgap is p1 (n=1, a∈{0,1}, no interior) so any argument must include
the low-n/first-coordinate case. No counterexample with Sgap≤0 or μ=0 was
found on the window.

If `Sgap≥c n` (or `R_phi/R2≥c n`) were proved uniformly, then `H−L≥c n`
gives TRMI(`c/ln theta`) and conditional `Theta<theta` via Phase-7
integration. No unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase15/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New/updated Phase-15 scripts:
- `support_bound.py` -> `outputs/support_bound.json`
- `sequential_chain.py` (copied/updated with `R2=ER2-target`, `ER2_levels`)
  -> `outputs/sequential_chain.json`
- `product_scaling.py` (copied; uses updated sequential output)
Copied Phase-0..14 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 5. Handoff to lead

- Verified support bound/proof, `Sgap≥κμ`, equality conditions; lead values
  p1 `.02441439`, H u1 `.079699`, p* `.383228`, S62 `.343612`, S65 `.358724`.
- Min Sgap `.0244143935` at p1 (and min per n); min Λ `.129620369` at p*.
  All 27 rows Sgap>0; no κμ failure.
- `Sgap` vs R2/Rphi comparison table; Sgap weaker at most rows but positive.
- Missing lemma: uniform lower bound on Λ (then Sgap≥κΛ0 n) or direct
  `Sgap≥c n` using interior-a entropy; no proof and no counterexample.
  Conditional only; no unconditional Theta claim.
