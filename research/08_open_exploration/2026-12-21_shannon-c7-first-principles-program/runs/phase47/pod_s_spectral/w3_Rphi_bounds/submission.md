# W3 Phase-47 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-210, tree-6be26c8968d658d3). **Scope:** only `runs/phase47/pod_s_spectral/w3_Rphi_bounds/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. φ7(C) properties

φ7(C)=min H(p) over7-symbol distributions with collision C=Σp²; φ(1/m)=ln m (m1..7), φ(1)=0, nonincreasing, 0≤φ≤ln7. Values: C=.4 φ=.980132 (vs −lnC=.916291); .5=.693147; .6=.589514 (vs .510826); .7=.477066; .8=.352127; .9=.206639; 1=0. Gap φ+lnC≥0, max~.12995, zero exactly C=1/m.

**Shape:** not piecewise linear. Binary case H₂(p) curved; within intervals between1/m points numerical second differences mostly negative (local concavity; slopes −1.076 at.6,−1.332 at.8,−1.917 at.95); at C=1/m cusps/positive second-diff spikes (9/1998 grid points). So curved concave pieces with cusps, **not globally concave or globally convex**.

## 2. Rigorous inequalities / R2≤Rphi

For any distribution, H≥−ln C (Rényi monotonicity); hence **φ(C)≥−lnC** equality iff uniform on support C=1/m. Also −lnC≥1−C ⇒ φ(C)≥1−C.
\[
R_\phi=\sum E\phi(C_i)-target\ \ge\ \sum E[-\ln C_i]-target=R_2.
\]
Thus **R2≤Rphi always; if Rphi≤0 then R2≤Rphi≤0.** Equality Rphi=R2 iff every conditional distribution is uniform on its support (C_i∈{1,1/2,...,1/7}) a.s. Empirical gap Rphi−R2: n9 .516431575−.006290759=.510141; negative-R2 n12 .658238−(−.012315)=.670553; D171 .638259−.013283=.624976. Negative R2 does not force negative Rphi.
Weak bound Rphi≥n−ΣE C_i−target is negative at n9 (~−.285), not a certificate. No Rphi≥c n proved.

## 3. Support classes/chords

For support s≤3: C∈[1/s,1],φ∈[0,ln s]. s1 C1 φ0. s2 C∈[1/2,1]: local chord φ(C)≥2ln2(1−C). s3: on[1/2,1] same; on[1/3,1/2] φ≥ln2+6(ln3−ln2)(1/2−C). Chord validity tied to numerical local concavity, not rigorously proved here; expectations depend on EC/class masses (no uniform bound).

## 4. Tensor/additivity/equality; can shears lower Rphi?

Product pA⊗pB: conditionals factor; Rphi additive in any order; Rphi−R2 gap additive; equality iff all component conditionals uniform. Product does not lower per-symbol Rphi below factors; non-product shear/order can: n9 bestgap Rphi .483798<baseline .516432; known n12 Rphi best .573899<2×n6min .593695; negative-R2 n12 Rphi .658>. Known: n6 .296847404,n9 .429682791(n9bestRphi plane,R2.26145),n12 .573899144; Rphi order hillclimb ~.597 still >known.

Rphi=0 would imply R2≤0 and all φ(C)=0,C=1 deterministic; target0 → E[a]=0 q-a.s.; point mass has Rphi0 but not Pn; no Pn Rphi=0 example; no proof impossible. Negative-R2 n12 has non-deterministic C and Rphi .658>0.

## 5. Search guidance n12/n15/n18

1. Separate Rphi objective: R2-min edits D171/negative double have Rphi .638–.658, worse than n12 Rphi-best .573899; start Rphi search from n9bestRphi/n12 Rphi-best, not negative-R2 witness alone.
2. Order optimization Rphi: swaps/hillclimb improved to ~.597; coordinate orders/signs; target/Rfull invariant; R2/Rphi tradeoff.
3. Tensor/3-block shears: n9 Rphi-best and n12 Rphi-best bases; products additive; non-product shear may lower Rphi while affecting R2; n15/n18/n21 searches open.
4. Gap diagnostic Rphi−R2=ΣE[φ(C_i)+lnC_i]: zero iff C_i uniform on support (C=1/m); nonuniform collisions contribute. φ decreases with C; concentrated conditionals lower φ, but target/RJ trade off; no monotone theorem.
5. No universal lower bound Rphi≥c n; finite-n evidence only.

## Files

- `scripts/01_phi_analysis.py` → `outputs/01_phi_analysis.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Proved:** φ≥−lnC≥1−C ⇒ Rphi≥R2; Rphi≤0⇒R2≤0; equality iff uniform conditionals; tensor additivity. **Computed:** φ table, gap, curved concave pieces+cusps (not piecewise linear/globally concave); support chords. **Known:** φ/Rphi minima; negative-R2 n12 Rphi .638–.658>0; no Rphi≤0; no all-n proof. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
