# W3 Phase-41 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-192, tree-6be26c8968d658d3). **Scope:** only `runs/phase41/pod_s_spectral/w3_P6_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. P6 geometry/rank

P6={p≥0:W6p=θ^-6 1}. W1 rank5 ⇒ W6 rank **5^6=15625**; N=7^6=117649; kernel dim **102024**. Sum is implied: 1^TW6p=(7/θ)^6 sum p=θ^-6 7^6=(7/θ)^6 ⇒sum p=1. Generic nondegenerate vertex support≤rank=**15625**. Known uniform K⊥ crystals support7^4=**2401** (dim2 K), highly degenerate (115248 active zeros vs generic102024).

## 2. All n6 crystals are vertices of full P6

H=K⊥; p uniform H. If q supported H has W6q=0, Fourier q supported in A6 zero modes; q supported H ⇒ qhat constant on K-cosets. qhat(0)=0 (λ0>0) ⇒ zero on entire K-coset; if every nonzero K-coset meets P6={0,±1,±2}^6 (positive-eigen modes), qhat=0 on all cosets ⇒q=0. Thus W6 restricted to columns H injective ⇒ p is an extreme point/vertex of full P6.

Verified all7 n6 hitting orbit reps (Phase27 w2 exhaustive): **K+P6=F7^6; cosets hit2401/2401; hitting bad0** each. GL2/sign/perms preserve; hence every n6 hitting-plane uniform crystal is a vertex of full P6, despite support2401<15625.

## 3. Known n6 values and flag

- Lead K6: R2=**.190253473026**,Rphi=.328820050558,RJ−.020822570100,D13.
- K* orbit5 canonical order: R2=**.030747107975**,Rphi=.328194578473,RJ−.020398119960,D11.
- Global n6 R2 min (separate point/order): **.021955432225**; Rphi there≈.312163109.
- Global n6 Rphi min (separate point/order): **.296847404346**; R2 there≈.047651994.

**Flag:** lead baseline .030747107975/.296847404346 pairs K* R2 with global Rphi min at another orbit/order; separate minima, not simultaneous.

## 4. Random-objective LP vertex sampling

Generic random c selects a.s. nondegenerate vertex support **15625**, not2401 crystal. Crystal p=uniform H optimal iff ∃λ with y=W6λ∈range(W6): y_j=c_j on H, c_j≤y_j off H (sum redundant). Normal cone full-dimensional but cut by115248 inequalities; random c hits it with small solid angle. Crystals finite orbits among huge vertices; random sampling expected mostly generic15625-support vertices (likely larger/unstructured D/R2/Rphi). Targeted/structured objectives needed for crystals; random objective not uniform over vertices.

## 5. Mixtures/KKT/open

P6 convex; R2/Rphi nonlinear. Phase37/38 n9 pairs only interior humps (C0+C1 t=.5 R2 .94/Rphi1.26 vs endpoints .00629/.42968); same-K vertex minima; no convexity theorem, interior dips not excluded. KKT reduced costs/edges; generic vertices15625 coords. No proven lower bound over P6; known n6 minima separate; whether random/generic vertices or mixtures beat .021955/.296847 or ≤0 open (w2/w4). No all-n proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_P6_theory.py` → `outputs/01_P6_theory.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Verified:** rank15625,dim102024,sum implied,BFS support≤15625; all n6 crystals vertices of full P6 via coset coverage all7 orbits+Fourier injectivity; known values/flag; generic random vertices support15625/crystal normal cones. **Open:** actual random-vertex R2/Rphi distribution, any vertex/mixture beating minima/≤0, all-n proof. No finite-only Θ claim.
