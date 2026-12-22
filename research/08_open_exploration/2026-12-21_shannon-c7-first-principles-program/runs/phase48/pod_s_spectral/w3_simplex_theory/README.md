# Pod S / W3 Phase 48 — structural/KKT/equality view of Rphi and R2 on n9 coset simplices q∈Δ343

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-213, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase48/pod_s_spectral/w3_simplex_theory/` only |
| status | phase-48 complete; vertex KKT near-derivatives positive for sampled/all tested directions; Rphi≥R2 structural proof; nonconvex interior humps; no proof global q-simplex minimum; no all-n proof |

## 0. Setup / translation symmetry

For fixed hitting K (dim3) in n9: p_q(y)=q_{Ky}/|K⊥|=q_{Ky}/117649, q∈Δ343; P9 feasible for every q (Fourier support⊂K⊂A9, Wp=θ^-9 1). Cosets F7^9/H≅F7³, H=K⊥. Vertices q=δ_c are uniform affine coset crystals; all343 are coordinate translations of one another, W translation-invariant ⇒ **all vertices have identical metrics for fixed K**. At C0: R2=.006290758767,Rphi=.516431574789,RJ=−.020822570100,Rfull=.003175784869. At C1: R2=.261451487648,Rphi=.429682791149,RJ=.202629573138,Rfull=−.047144442521.

## 1. KKT at q=δ0; directional/line behavior

Simplex tangent at vertex δ0: directions e_g−e_0, g∈F7³\{0} (342). First-order KKT for a local min requires directional derivatives of R2 and Rphi ≥0 for all g; second-order requires Hessian PSD on tangent.

Using Phase37 quotient evaluator (X-averaged correct mixture formula) near q=(1−t)δ0+tδg:
* C0 sample g=1,2,3,13,57,89,112,153,307: at t=1e−4 R2 slopes **+2.21 to +3.41**, Rphi slopes **+5.49 to +9.38** per unit t; all positive. Example g=1: R2(t=.01)=.031979,Rphi=.564075; g=3: .040230/.552328; g=89: .028372/.567111. R2 and Rphi rise immediately above vertex.
* C1 sample same g: R2 slopes **+1.98 to +3.56**, Rphi slopes **+9.23 to +10.97**; t=.01 R2 .281–.297,Rphi .481–.492, all above vertex.
* Phase37 w4 scanned **all342 single-coset directions** from δ0 at ε grid: all increased R2 and Rphi (no direction lowered either); Phase37 w2 all342 pair midpoints: minima at vertices; coordinate descent drove weights to boundary. Phase31 w4 5730-point coset search also vertex minima. Thus δ0 (hence every vertex by translation) is an observed strict local minimum along all sparse rays; no global proof over Δ343.

## 2. Nonconvexity / interior behavior

q↦R2 and Rphi are **not convex**; interior can be far above tied vertices:
* C0+C? pair midpoints best R2 .6056/Rphi1.0765 (midpoint Rphi at g153), far above vertex .00629/.51643; C1 midpoints best R2 .8625/Rphi1.1452 above .26145/.42968.
* uniform q=1/343 gives p uniform F7^9: R2=**6.332394697**,Rphi=**6.659396020** (≈9× uniform n1), huge hump.
* Sparse random mixtures support3–8 and coordinate descent all ≥ vertex; best nonvertex values approach vertex only as weights→0 (C0 q≈{0:1−7.7e−10,307:7.7e−10}: R2 .006290760512). No interior dip below vertex in 2825+5730+ scans.

Nonconvex functions can have multi-direction interior minima invisible on coordinate/pair rays; absence of proof/convexity; full343-simplex SLSQP not completed. Pairwise/all sparse evidence supports vertex minima only.

## 3. Rphi vs R2; equality/inequality

Pointwise φ7(C)≥−ln C (Rényi monotonicity), equality iff conditional distribution uniform on support C=1/m ⇒ **Rphi≥R2 always**. At coset vertices:
* C0: gap Rphi−R2=.510140816; C1 gap=.168231303; both positive.
* Equality Rphi=R2 requires every conditional C_i∈{1,1/2,...,1/7} with uniform conditional law a.s.; nonuniform collisions contribute strictly. Thus minimizing R2 does not automatically minimize Rphi; Rphi-minimizing plane C1 has higher R2 .26145 vs C0 .00629. Negative-R2 n12 witness (Phase46) still has Rphi=.658238>0, demonstrating Rphi can stay positive when R2<0.

## 4. φ chord lower bounds

For coset/crystal conditional supports s≤3: C∈[1/s,1], φ∈[0,ln s]; piecewise local-concavity chords (Phase47):
* s=2: φ(C)≥2ln2(1−C), C∈[1/2,1].
* s=3: on[1/3,1/2], φ≥ln2+6(ln3−ln2)(1/2−C); on[1/2,1], φ≥2ln2(1−C).
Then Rphi≥Σ chord(C_i)−target; expectations depend on q-specific EC/masses; no uniform positive lower bound over q∈Δ343 proved. Trivial φ≥0 gives Rphi≥−target; weak. Rphi≤0 would imply R2≤0; no n9 q with R2≤0 found.

## 5. Tensor/additivity and candidate search directions

* Rphi,R2 additive under tensor products p_A⊗p_B for any order; coset q changes generally not product; no concavity theorem.
* Fix K and set q=δ0 wlog by translation. Optimize q∈Δ343 with projected gradient/SLSQP using quotient evaluator; first-order KKT at vertex positive along all342 sparse directions; interior minima if any require nonlocal moves beyond pairs/single cosets.
* Search across hitting K planes: C1 has lower Rphi (.429683) but higher R2 (.26145); C0 lower R2 but Rphi .51643; known global n9 Rphi .429683; n12 Rphi best .573899; negative-R2 n12 witnesses Rphi .638–.658.
* Order/coordinate permutations and tensor products for higher n; monitor EC/φ gap, a[g] derivatives near vertices; use multi-coset supports and SLSQP; no all-n proof.

## 6. Files

* `scripts/01_simplex_theory.py` → `outputs/01_simplex_theory.json` — C0/C1 vertex values, near-vertex directional slopes/curves for9 g each, theory summary/KKT/chords/search.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** all vertices translation-equivalent; C0/C1 vertex metrics; near-vertex R2/Rphi directional slopes strictly positive for sample g (R2 +2.2–3.6,Rphi +5.5–11.0 at t1e−4) and prior all342 direction scans vertex minima; nonconvex interior humps (pair midpoints, uniform q huge). **Proved:** Rphi≥R2, equality iff uniform conditionals. **Open:** proof of global q-simplex minimum at vertices; possible nonlocal interior dip; all-n proof; Rphi positivity. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
