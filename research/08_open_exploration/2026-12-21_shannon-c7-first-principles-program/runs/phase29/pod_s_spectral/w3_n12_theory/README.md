# Pod S / W3 Phase 29 — theory/structure of 4D hitting K≤F7^12; product/shear probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-156, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase29/pod_s_spectral/w3_n12_theory/` only |
| status | phase-29 complete; projection ranks r∈{1..4}; direct-product additivity verified; r1 shear probes on 3 n9 bases all raise R2/Rphi above split; no R2/Rphi≤0; K*×K* gives lowest sampled R2 .061494216 (positive), R_J negative |

## 0. Setup / Fourier fact

K≤F7^12 dim4. Split last3 coords: π:K→F7^3, r=rankπ; K0=K∩(F7^9×0), dim K0=4−r. Hitting K∩B12={0} (B={0,±1,±2}) ⇒ K⊂A12 ⇒ uniform p on K⊥ exact P12 u1 minimizer: W1 zero eigen at±3, λ0=7/θ; any nonzero k∈K has some coordinate±3 ⇒ n12 W eigen0; only zero mode survives ⇒ W^⊗12 p=θ^{-12}1; m=θ^{-12}; p∈P12. Rate: hitting linear K dimk≤n/3 (Alon–Füredi), n12 dim4 rate1/3 tight (not1/4); no all-n proof.

## 1. Projection-rank classification

K0 must be hitting in F7^9; hitting dim≤3 ⇒ r∈{1,2,3,4}.
* **r=1 (K0 dim3):** K0 any n9 3D hitting plane; image a line L≤F7^3. If L is a hitting line (e.g. L=(1,2,3)), every nonzero multiple hits last3, so **any shear u∈F7^9 works**, K=K0+⟨(u,L)⟩; distinct shears 7^9/|K0|=7^6=**117,649 per K0 per hitting line**; splitting iff u∈K0 mod. If L non-hitting, bad a require affine cosets au+K0 disjoint B9 (open).
* **r=2 (K0 dim2):** K0 an n6 hitting plane; W=π(K) a 2-plane in F7^3. No 2-plane in F7^3 can be hitting (dim≤1), so W has bad w∈B3; each affine 2-plane lift over w must avoid B9. Not constructed/proved impossible.
* **r=3 (K0 dim1):** K0 a hitting line in F7^9; W=F7^3; every bad t∈B3 (215) needs the affine line lift over t to avoid B9. Not constructed.
* **r=4 (K0=0):** graph A:F7^3→F7^9; need At∉B9 for all215 bad t∈B3; no kernel; hardest, no example (cf. n9 r3 random failures).

## 2. Weight enumerator / product / shear formulas

For dim4 hitting K: \(N_a=|D12∩K^\perp:a(d)=a|\); \(Z=\sum N_a u_1^a=7^8\theta^{-12}\); E[a]=ΣaN_a u_1^a/Z; C_full=θ^{24}ΣN_a u_1^{2a}/7^{16}; target=E[a]ln(1/u1); R_full=−lnCfull−target. R2/Rphi/RJ are prefix-DP values on weighted D12∩K⊥.

* **Direct product K6a⊕K6b (6+6 blocks):** D12∩K⊥=(D6∩K6a⊥)×(D6∩K6b⊥); weight counts convolve; Z,Cfull multiply (Cfull additive in log); E,target,Rfull,RJ,R2,Rphi add. Verified by direct product difference enumeration below.
* **r1 shear:** K=K9+⟨(u9,L3)⟩; \(K^\perp=\{(y_9,y_3):y_9∈K_9^\perp,\ y_3·L=-y_9·u_9\}\), so \(D12∩K^\perp=\{(d_9,d_3)∈D9×D3:d_9∈K_9^\perp,\ d_3·L=-d_9·u_9\}\); weights \(u_1^{a(d_9)+a(d_3)}\). The shear dot-product couples factors; counts need not factor. Trie/prefix DP over the 12 coordinates gives R2/Rphi/RJ.

## 3. Direct product values verified

| product | R_full | R_J | R2 | R_phi |
|---|---:|---:|---:|---:|
| lead⊕lead | −.130694002 | +.211297534 | **+.380506946** | **+.657640101** |
| K*⊕K* | +.096342222 | **−.040796240** | **+.061494216** | **+.656389157** |
| lead⊕K* | −.017175890 | +.085250647 | **+.221000581** | **+.657014629** |

Matches expected .380506946/.657640101, .061494216/.656389157, .221000581/.657014629. K* is n6 orbit5 in the ordering with R2=.030747108,Rphi=.3281945785 (RJ negative); doubled gives the K*⊕K* row. Lowest sampled n12 R2 is **K*⊕K* .061494216** (positive), with R_J negative and R_full positive. lead⊕lead/lead⊕K* have negative R_full while R2/Rphi positive.

## 4. r1 shear probes from n9 bases (20 random shears each; u∈F7^9; L=(1,2,3))

Split is K9⊕L3 with u=0; shears are random u (not exhaustive 117,649). H−L12=8ln7−12lnθ=**1.176138541**; all values below gap.

| n9 base | split R2 | shear R2 range | split Rphi | shear Rphi range | split Rfull | shear Rfull range |
|---|---:|---:|---:|---:|---:|---:|
| n9 lead split | .352755895 | [.397350347,.446580823] | .633801376 | [.669880289,.709185491] | +.097155421 | [−.175259496,−.063464030] |
| n9 K* split | .193249530 | [.224205240,.280586153] | .633175904 | [.658579990,.703434579] | +.210673533 | [−.048138296,+.051432311] |
| **n9 bestR2** | **.087541970** | **[.134659958,.180247594]** | **.668922238** | **[.706973807,.743414706]** | +.084426996 | [−.182476634,−.112586596] |

* In all 60 sampled shears, **R2 and Rphi are larger than their split values**; no shear lowered R2/Rphi below split for these n9 bases. n9 bestR2 split .08754197 (matches expected) is raised by all sampled r1 shears (min .13466).
* This complements Phase28 n9 findings: shears from a low-R2 n6 base lowered R2 relative to n6 split (w4 best n9 .006290759 vs its base split .125286), but shears from orbit6/5 reps raised R2; now further shearing the low-R2 n9 base by L3 raises R2 above its n12 split. R2 is nonmonotone and order-dependent; it is a sum of prefix conditional entropies, and a shear changes which d3 is paired with each d9 (via d3·L=−d9·u), altering early collision concentrations and target E[a]. No monotone shear law; coordinate order matters.
* R_full becomes more negative under many sampled shears (down to −.18248) — R_full failure persists; R_J negative at K*×K* and known orders, but R2/Rphi positive in all tested.

## 5. Candidate families/obstructions

1. Exhaustive r1: for each n9 base, 117,649 shears/projective u modK9 ×8 hitting lines × coordinate orders; our 60 samples far from exhaustive.
2. Test K*⊕K* and n9bestR2 product/shear families for lower R2, possibly below .061494216; both R2/Rphi positive now.
3. r2/r3/r4 constructions: B9-avoiding affine cosets/planes/graphs; no examples r3/r4; candidate SAT/CP search.
4. R_full already fails at lead⊕lead and many shears; R_J fails at K*×K*; only R2/Rphi remain positive in tested n12 set — need search for counterexample or all-order proof.

## 6. Files

* `scripts/01_n12_shear.py` → `outputs/01_n12_shear.json` — direct product verification, split/shear probe tables for 3 n9 bases, H−L12, rate note.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified:** r1 structure (any shear over hitting line; 117,649 distinct shears/K9/line); projection ranks r1–r4; product additivity and expected product values; H−L12=1.176138541; rate≤1/3 tight. **Probes:** 60 random r1 shears from n9 lead/K*/bestR2 all raise R2/Rphi above split; R_full can be more negative; no R2/Rphi≤0. Lowest sampled n12 R2=.061494216 (K*×K*, positive; RJ negative). **Open:** exhaustive shears/orders/lines; r2–r4 existence; R2/Rphi≤0 search or proof; no all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
