# W3 Phase-29 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-156, tree-6be26c8968d658d3). **Scope:** only `runs/phase29/pod_s_spectral/w3_n12_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Projection ranks / structure

K≤F7^12 dim4; π:K→F7^3 last3; r=rankπ; K0=K∩(F7^9×0), dim=4−r. Hitting⇒K⊂A12⇒uniform K⊥ exact P12 u1 minimizer (W^⊗12 p=θ^{-12}1; Fourier: every nonzero k∈K hits±3, W eigen0; only zero mode survives). K0 must be hitting in F7^9; dim≤3 ⇒ r∈{1,2,3,4}.

- **r=1:** K0 an n9 3D hitting plane; hitting image line L (e.g.(1,2,3)) ⇒ **any shear u∈F7^9 works**, K=K0+⟨(u,L)⟩; distinct shears 7^9/|K0|=7^6=**117,649 per K0 per hitting line**; splitting iff u∈K0 mod. Non-hitting L requires affine cosets au+K0 disjoint B9 (open).
- **r=2:** K0 dim2 n6 hitting plane; W=π(K) 2-plane in F7^3 cannot be hitting (dim≤1); bad w∈B3 require affine 2-plane lifts avoid B9. Not constructed/proved impossible.
- **r=3:** K0 dim1 hitting line in F7^9; W=F7^3; every bad t∈B3 (215) needs affine line lift avoid B9.
- **r=4:** K graph A:F7^3→F7^9; need At∉B9 for all215 bad t∈B3; no kernel; hardest, no example.

Rate: hitting linear K dimk≤n/3 (Alon–Füredi); n12 dim4 rate1/3 tight (not1/4); no all-n proof.

## 2. Weight enumerator / product / shear formulas

For dim4 hitting K: N_a=|{d∈D12∩K⊥:a(d)=a}|; Z=ΣN_a u1^a=7^8θ^{-12}; E[a]=ΣaN_a u1^a/Z; Cfull=θ^{24}ΣN_a u1^{2a}/7^{16}; target=E[a]ln(1/u1); Rfull=−lnCfull−target. R2/Rphi/RJ from prefix trie DP on weighted D12∩K⊥.

- Direct product K6a⊕K6b: D12=(D6∩K6a⊥)×(D6∩K6b⊥); weights convolve; Z,Cfull multiply; E,target,Rfull,RJ,R2,Rphi add. Verified directly.
- r1 shear: K⊥={(y9,y3):y9∈K9⊥, y3·L=−y9·u}; D12={(d9,d3)∈D9×D3:d9∈K9⊥, d3·L=−d9·u}; weights u1^{a(d9)+a(d3)}. Shear dot-product couples factors; counts need not factor.

## 3. Direct products verified

| product | R_full | R_J | R2 | R_phi |
|---|---:|---:|---:|---:|
| lead⊕lead | −.130694002 | +.211297534 | **+.380506946** | **+.657640101** |
| K*⊕K* | +.096342222 | **−.040796240** | **+.061494216** | **+.656389157** |
| lead⊕K* | −.017175890 | +.085250647 | **+.221000581** | **+.657014629** |

Matches expected. K* is n6 orbit5 ordering with R2=.030747108,Rphi=.3281945785,RJ negative. Lowest sampled n12 R2 **K*⊕K* .061494216 positive**; R_J negative, R_full positive. lead⊕lead/lead⊕K* have negative R_full while R2/Rphi positive.

## 4. r1 shear probes from n9 bases (20 random shears each; L=(1,2,3); not exhaustive)

H−L12=8ln7−12lnθ=**1.176138541**; all values below gap.

| n9 base | split R2 | shear R2 range | split Rphi | shear Rphi range | split Rfull | shear Rfull range |
|---|---:|---:|---:|---:|---:|---:|
| n9 lead split | .352755895 | [.397350347,.446580823] | .633801376 | [.669880289,.709185491] | +.097155421 | [−.175259496,−.063464030] |
| n9 K* split | .193249530 | [.224205240,.280586153] | .633175904 | [.658579990,.703434579] | +.210673533 | [−.048138296,+.051432311] |
| **n9 bestR2** | **.087541970** | **[.134659958,.180247594]** | **.668922238** | **[.706973807,.743414706]** | +.084426996 | [−.182476634,−.112586596] |

- All 60 sampled shears have **larger R2 and Rphi than their split values**; no shear lowered R2/Rphi below split for these n9 bases. n9bestR2 split .08754197 matches expected; sampled r1 shears min .13466.
- Relation to n9: Phase28 shears from low-R2 n6 base lowered R2 vs n6 split (w4 best n9 .006290759 vs base split .125286), but orbit6/5 reps raised; here further shearing low-R2 n9 base by L3 raises R2 vs n12 split. R2 nonmonotone/order-dependent: prefix conditional entropy sum; shear changes pairing d3·L=−d9·u, early collision concentrations and target E[a]. No monotone law.
- R_full more negative in many shears (down to −.18248); R_J negative at K*×K*; R2/Rphi positive in all tested.

## 5. Candidate families/obstructions

1. Exhaustive r1: per n9 base 117,649 shears/projective u modK9 ×8 hitting lines × orders; our60 samples far from exhaustive.
2. Test K*⊕K* and n9bestR2 product/shear families for lower R2 (below .061494216); both R2/Rphi positive now.
3. r2/r3/r4: B9-avoiding affine cosets/planes/graphs; no r3/r4 examples; SAT/CP candidate.
4. R_full fails at lead⊕lead/many shears; R_J fails at K*×K*; only R2/Rphi positive in tested n12 — search counterexample or all-order proof.

## Files

- `scripts/01_n12_shear.py` → `outputs/01_n12_shear.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified:** r1 any shear over hitting line; 117,649 distinct shears/K9/line; ranks r1–r4; product additivity/expected values; H−L12=1.176138541; rate≤1/3 tight. **Probes:** 60 shears from n9 lead/K*/bestR2 all raise R2/Rphi above split; Rfull can be more negative; no R2/Rphi≤0. Lowest sampled n12 R2=.061494216 positive. **Open:** exhaustive shears/orders/lines; r2–r4 existence; R2/Rphi≤0 search/proof; no all-n proof. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
