# W3_C1SP — Wave 3 diagnostics: all-n C1, corrected pressure curvature, Hessian blocks, and the SP/SDPI gate (W3-06 + W3-07)

**Timeline:** tree-bba8c42c2ad1a828 · task w3-c1sp  
**Shared task:** task-32 (revision 2, owner w3-c1sp)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_C1SP.md` only. No commit. No other file modified.  
**Corridor:** unchanged. This file contains numerical diagnostics and one elementary impossibility lemma about a proposed inequality template; it makes **no corridor claim** and no admission claim.

**Inputs read:** WAVE2_INTEGRATION §6 items W3-06/W3-07; W2-CH03; W1_IT (W1-IT-01/02/03); W1_STAT (W1-STAT-01); W1_GAME (W1-GAME-03); W1_SPEC (W1-SPEC-02); W1_IT-03; the itgap-proof `README.md` and `minimizers_grid.npz`; `research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy`; the p1-proof README. A targeted archive-index query on wick (`nonlinear entropy power SDPI concave G`) returns the W1-IT-02 target and older H4/SDPI remarks, but no prior explicit G and no prior no-go for this template.

## 0. Bottom line

1. **No C1<0 point was found.** Every recorded n=2, n=3 and n=4 branch evaluated has C1>0, and every KKT hit of the multistart scans has C1>0 (minimum recorded branch C1 = 0.230685611 at the n=3 33-code, s=.60; minimum scan C1 = 0.176264514 at a non-global n=2, s=.60 local minimum). The smallest recorded global-branch C1 at n=2 is 0.260627141 at s=.60; at n=4 it is 0.521254283 at s=.60. **This supports C1 but does not prove all-n C1.**
2. **New n=3 lower KKT candidate (new numerical observation, independent check requested).** A 300-start FISTA scan at n=3, s=.60 found a KKT point with
   `m = 0.0285949417144582`, support 73, versus the recorded 33-code `m = 0.0286046394945827` and the block `m = 0.0286234571801637`.
   The refined point has on-support KKT residual 2.1e−17, positive off-support slack 1.3000e−5, tangent Hessian PSD (minimum positive eigenvalue 2.2e−16; W_S minimum eigenvalue 0.0109844), C1=0.260015497, Φ−E=1.541378565, Δ=0.162384102. It also beats the grid block branch at s=.59 (0.028363375 vs 0.028365582) while the block is lower at s=.585 (0.028232968 vs 0.028242782). It is a lower-of-record **numerical KKT candidate**, not a global certificate. Weights/support are in Appendix A.
3. **Corrected pressure curvature.** On the sampled n=3 branches inside the window, the corrected quantity Φ_n−E_q[a] = −g_n'' is positive throughout: the minimum sampled block-branch value is 0.624675 (s=.565), the 33-code-branch minimum is 2.20929 (s=.597), and the new branch minimum is 1.0686 (s=.59). At n=4 the product branch has Φ−E = 4.13458, 5.34991, 1.48857, 2.02571 at u1,.56,.58,.60. The literal all-KKT reading is **not** true: at n=2, s=.60, 20/300 scanned **local** KKT minima have Φ−E<0 (worst −0.056134575, m=0.09410244>m_2(.60)); the global branches are positive. Thus window concavity must be read as a **global-minimiser** statement (as W2-CH03 already did for TDD).
4. **Multistart kill search.** n=2: 300 starts at each of s=u1,.56,.58,.60 (5000 FISTA iterations): 300/274/300/300 KKT hits; **no C1<0**. n=3,s=.60: 300 starts, 10000 iterations, 300 KKT hits; **no C1<0** (min 0.201252570). n=4,s=.60: 100 starts, 20000 iterations, 100 KKT hits; **no C1<0** (min 0.308891552). The scan also reconfirms that local non-global KKT points can violate TDD and Φ−E (diagnostics only; TDD remains dead).
5. **2-replica / Hessian block test.** The exact identity `C1 = 2⟨u,(2I−K)u⟩_p − (Var_q(a)−E_q[a])` gives a bordered-pencil realisation of C1: with `A=(2I−K)^{-1}|_T`, the block `[[A,u],[u^T,(Var_q(a)−E_q[a])/2]]` has Schur complement −C1/2 and inertia (|T|,1,0) iff C1>0. This was verified numerically at all n=2 branches and at the n=3 33-code / n=4 .60 points (all exactly one negative eigenvalue, Schur complement = −C1/2 to 1e−14). The response pencil with A=K_T gives −Φ/2 analogously. The natural two-replica covariance block `R=[[Vh,Kuu],[Kuu,Vh]]` is automatically PSD with λ_min=Vh−Kuu=Γ(h), so it only yields `C1=Θ+2λ_min(R)≥Θ`; it cannot supply Θ≥0 by itself. The p-weighted tangent Hessian block is K_T with eigenvalues λ_j (the Hessian quadratic form is m⟨g,Kg⟩_p); it is positive at every local minimum and gives only local second-order stability, not C1.
6. **SP/SDPI attempt gives a clean kill of the literal W1-IT-02 template, not of SP.** The recorded calibrations are reproduced: n=2,s=.60 has Λ=0.149904377, Δ=0.181535178, F_s(Λ)=0.449873984, slack F_s(Λ)−Δ=0.268338806; n=3 33-code has Λ=0.144458766, Δ=0.132092123, F_s(Λ)=0.439313547, slack=0.307221424. **No admissible G exists in the stated class:** any concave nondecreasing `G:[0,∞)→[0,∞)` with `G(0)=0` satisfying `F_s(G(x))≤x−ε` on some `(0,x0]` is necessarily identically zero (proof in §4.2), and then (i) fails at any KKT point since Λ>0. Even without concavity, (ii) is incompatible with the recorded n=3 point because (i) would force `F_s(G(Δ))≥F_s(Λ)=0.439314>Δ`. SP itself (the entropy floor) is **not refuted**: the smallest Δ among recorded global branches is 0.132092 (n=3 33-code .60), and no sampled KKT point has Δ≤0.
7. **343-state Λ_3 theta-body.** Not seeded in the tree: only the 49-state Λ_2 script exists (`checks/fi4_test.py`), while W1-IT-03 explicitly leaves the 343-state Λ_3 SDP as an unrun next falsifier. No Λ_3 computation was run here.

---

## 1. Definitions and data audit

Notation follows W1-IT-01/W1-STAT-01/W2-CH03. Let `W_s = I + s A(C7)`, `W = W_s^{⊗n}`, `m_n(s)=min_{p∈Δ} pᵀWp`, and let p be a KKT point on support S. Set `q(x,y)=p_xp_yW_xy/m`, `a(x,y)=#{i:x_i∼y_i}`, `h(x)=E_q[a|X=x]`, `E=E_q[a]`, `Vh=Var_p(h)`, `r=a−h(X)−h(Y)+E`, `Var_r=E_q[r²]`, `K_xy=p_y W_xy/m` (p-reversible response kernel on S), `T={v:E_p[v]=0}`. Then

- `Θ_n = 2Vh − (Var_q(a)−E)`
- `Φ_n = 2⟨u,(K|_T)^{-1}u⟩_p − (Var_q(a)−E)`
- `C_1 = 2Vh + E − Var_r = Θ_n + E_q[(h(X)−h(Y))²]`
- `C_m = Θ_n + 2 Σ_{k=1}^m ⟨u,(I−K)^k u⟩_p` (m≥0; C_0=Θ, C_m↑Φ)
- `Λ_n=E/n`, `H=H(p)`, `Δ_n=(H+ln m_n)/n`, `F_s(x)=h2(x)+x ln(2s)`
- `g_n(β)=log m_n(e^{−β})`, and the corrected exact identity `g_n''(β)=E−Φ_n(s)`.

An extra exact identity used in §4: `C_1=2⟨u,(2I−K)u⟩_p−(Var_q(a)−E)`; this is `Θ+2⟨u,(I−K)u⟩` expanded.

**Data used.**

- `research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz`: arrays `p1..p4` at s=u1, .56, .58, .60, .62. We use only s∈[u1,3/5] (the .62 column is outside the window and is not used). The n=3 grid point at .60 is the 100-support **block** branch, with m=0.028623457; it is not the lowest n=3 KKT point. The n=4 grid point is exactly `p2⊗p2` (max deviation 1.05e−12).
- `research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy`: the recorded n=3 33-code branch, 66 nonzero entries, m=0.0286046394946.
- New n=3 point from the n=3 multistart scan (seed 12345, 300 starts, 10000 FISTA iterations, then refinement); support and weights in Appendix A. A reproducible description: batched FISTA for min pᵀWp on the simplex with step 1/(2(1+2s)^n); starts are 150 Dirichlet(1) plus 150 random-support Dirichlet(1); projection is exact simplex projection; KKT filter is residual <1e−8. The new point is index 221 of that 300-start ordering before refinement.
- All numbers are double precision, CPU only. n=4 diagnostics and the n=4 multistart were also run on wick; no GPU used. No scipy/cvxpy call was needed for these diagnostics.

---

## 2. Diagnostics on the recorded branches

Columns below: support size, m, on-support KKT residual (max |Wp−m|), E, C1, Θ, Φ, Φ−E, C1−E/n, Δ. Off-support slacks are positive (e.g. n=2,.60 S20 minimum slack 6.694e−3; n=3 33-code 5.711e−5; new point 1.300e−5; n=4,.60 product 6.242e−4); the only ~0 values are the exact u1 endpoint degeneracy numerical noise. The C1−E/n column is **diagnostic only**; TDD was refuted in W2 and is not revived here.

### 2.1 n=2 recorded branches

| s | branch | |S| | m | kkt_on | E | C1 | Θ | Φ | Φ−E | C1−E/2 | Δ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| u1=.5549581321 | S21 | 21 | .090851972282 | 4.2e−16 | .388068212 | .300422250 | .175479827 | 2.45535779 | 2.06728958 | .106388144 | .224005244 |
| .56 | S21 | 21 | .091162998135 | 3.9e−14 | .366778132 | .287418079 | .171219275 | 3.04173086 | 2.67495273 | .104029013 | .215675552 |
| .58 | S20 | 20 | .092265387711 | 2.2e−14 | .329373372 | .269703528 | .168992102 | 1.07365750 | .744284124 | .105016842 | .197340442 |
| .60 | S20 | 20 | .093257070168 | 3.7e−14 | .299808754 | .260627141 | .171004665 | 1.31266454 | 1.01285579 | .110722764 | .181535178 |

### 2.2 n=3 and n=4 branches

| n | s | branch | |S| | m | kkt_on | E | C1 | Θ | Φ | Φ−E | C1−E/n | Δ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | u1 | grid block | 105 | .027384293422 | 1.5e−14 | .622181392 | .499434897 | .336563482 | 2.72271612 | 2.10053473 | .292041099 | .258795462 |
| 3 | .56 | grid block | 105 | .027536244881 | 3.8e−14 | .600571270 | .487863645 | .332980687 | 3.31307393 | 2.71250266 | .287673221 | .253387711 |
| 3 | .58 | grid block | 100 | .028098059594 | 1.0e−13 | .561539435 | .475564646 | .333117498 | 1.36136038 | .799820941 | .288384834 | .241581682 |
| 3 | .60 | grid block | 100 | .028623457180 | 5.8e−14 | .529767234 | .471444725 | .336955219 | 1.61770289 | 1.08793565 | .294855647 | .231200387 |
| 3 | .60 | recorded 33-code | 66 | .028604639495 | 4.1e−11 | .433376298 | .230685611 | .097197620 | 3.17979965 | 2.74642336 | .0862268449 | .132092123 |
| 3 | .60 | **new lower KKT** | 73 | **.028594941714** | 2.1e−17 | .471528130 | .260015497 | .140616060 | 2.01290670 | 1.54137857 | .102839454 | .162384102 |
| 4 | u1 | product p2⊗p2 | 441 | .008254080868 | 2.6e−16 | .776136423 | .600844500 | .350959653 | 4.91071558 | 4.13457916 | .406810394 | .224005244 |
| 4 | .56 | product p2⊗p2 | 441 | .008310692229 | 1.4e−13 | .733556264 | .574836158 | .342438550 | 6.08346172 | 5.34990546 | .391447092 | .215675552 |
| 4 | .58 | product p2⊗p2 | 400 | .008512901769 | 1.5e−13 | .658746743 | .539407056 | .337984204 | 2.14731499 | 1.48856825 | .374720370 | .197340442 |
| 4 | .60 | product p2⊗p2 | 400 | .008696881136 | 1.9e−13 | .599617508 | .521254283 | .342009331 | 2.62532908 | 2.02571157 | .371349906 | .181535178 |

Notes. (i) At n=3 the grid `.60` vector is a local block KKT point, not a minimiser: the recorded 33-code has a lower m. (ii) The new n=3 point at .60 is below both, is a strict local minimum (tangent Hessian PSD, support Hessian minimum eigenvalue .010984), and has positive off-support slack. It should be independently reproduced and checked by W3-stat/W3-spec before being treated as a global branch. (iii) At n=4 the grid p4 is exactly p2⊗p2; E, Vh, C1 and related quantities are block-additive (e.g. E₄=2E₂, C1₄=2C1₂), and Δ₄=Δ₂, Λ₄=Λ₂ at the product points.

### 2.3 C_m ladder

All listed C_m are positive and increasing to Φ. `C_0=Θ` and `C_1` is the previous C1. For the n=2 .60 row the ladder was already recorded in W1-IT; we reproduce it here.

| point | C0 | C1 | C2 | C3 | C4 | C5 | Φ |
|---|---:|---:|---:|---:|---:|---:|---:|
| n2 .60 S20 | .171004665 | .260627141 | .338033761 | .406847507 | .468463699 | .523852552 | 1.31266454 |
| n3 .60 block | .336955219 | .471444725 | .579245138 | .668648229 | .744212040 | .809049282 | 1.61770289 |
| n3 .60 33-code | .097197620 | .230685611 | .342119451 | .437745457 | .520652835 | .593075974 | 3.17979965 |
| n3 .60 new | .140616060 | .260015497 | .354485126 | .432962854 | .499836140 | .557964230 | 2.01290670 |
| n4 .60 product | .342009331 | .521254283 | .676067522 | .813695015 | .936927397 | 1.04770511 | 2.62532908 |
| n2 u1 S21 | .175479827 | .300422250 | .412781458 | .514970655 | .608420840 | .694248757 | 2.45535779 |
| n3 u1 block | .336563482 | .499434897 | .636186397 | .754062377 | .857600797 | .949916500 | 2.72271612 |
| n4 u1 product | .350959653 | .600844500 | .825562917 | 1.02994131 | 1.21684168 | 1.38849751 | 4.91071558 |

Remaining ladder entries (C0..C5): n2 .56 [.171219275, .287418079, .389592686, .481007741, .563420395, .638155025]; n2 .58 [.168992102, .269703528, .355726768, .430923383, .497047654, .555374764]; n3 .56 [.332980687, .487863645, .615066254, .722674009, .815563069, .897075760]; n3 .58 [.333117498, .475564646, .589228237, .682730250, .760977652, .827333558]; n4 .56 [.342438550, .574836158, .779185373, .962015483, 1.12684079, 1.27631005]; n4 .58 [.337984204, .539407056, .711453535, .861846766, .994095307, 1.11074953].

### 2.4 Corrected g'' on the n=3 window

Because `g_n''(β)=E_q[a]−Φ_n(s)`, the table gives `−(Φ−E)`; every entry shown is strictly negative for g''. We continued the branches by warm-start FISTA (same W and statistics). The block branch has a support jump 100→105 just below .565; values above and below the jump are on the continuing branch. The 33-code branch was continued below its recorded .60 point; its support grows 66→68→72. The new branch was continued as well.

| s | block Φ−E | 33-code Φ−E | new Φ−E |
|---:|---:|---:|---:|
| u1 | 2.2933 | — | — |
| .5550 | — | — | 6.2343 |
| .5575 | 2.3841 | — | — |
| .5600 | 2.7125 | — | 2.6611 |
| .5650 | .624675 | — | — |
| .5700 | .679709 | — | 3.8151 |
| .5750 | .738010 | — | 3.2903 |
| .5800 | .799821 | — | 2.1423 |
| .5850 | .865409 | — | 1.2183 |
| .5880 | .906697 | — | — |
| .5900 | .935070 | 3.43953 | 1.0686 |
| .5920 | .964145 | — | — |
| .5940 | .993946 | — | — |
| .5950 | — | 2.46408 | 1.5099 |
| .5957 | — | 2.60651 | — |
| .5960 | 1.02450 | 2.67294 | 1.6596 |
| .5970 | — | 2.20929 | 1.3167 |
| .5980 | 1.05582 | 2.36518 | 1.3785 |
| .5990 | — | 2.54257 | 1.4541 |
| .6000 | 1.08794 | 2.74642 | 1.54138 |

Minimum sampled values: block 0.624675 at .565; 33-code 2.20929 at .597; new 1.0686 at .59. All are >0. At the degenerate u1 endpoint the continuation prints 2.2933 while the grid p3 point gives 2.10053; both positive. The n=4 product branch is positive at all four s (1.488568–5.349905). This is diagnostic support for corrected window concavity on the sampled branches, not an all-n proof.

### 2.5 300-start-like counterexample search and local-minimum nulls

Procedure: batched FISTA on the simplex, exact projection, step 1/(2(1+2s)^n), starts = 150 Dirichlet(1) + 150 random-support Dirichlet(1), seed 12345; KKT filter = max(on-support deviation, off-support slack) <1e−8. n=2 used 5000 iterations, n=3 10000, n=4 20000 (n=4 was run with 100 starts because each iteration on 2401 states is more expensive; n=2/n=3 had 300 starts).

| n | s | starts | KKT hits | min C1 | min(Φ−E) | #(Φ−E<0) | min(C1−E/n) | #(TDD<0) | min m among KKT |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | u1 | 300 | 300 | .427842481 | −.58711995 | 287 | −.052807101 | 23 | .09085197228 |
| 2 | .56 | 300 | 274 | .273345371 | .05637932 | 0 | .018457446 | 0 | .09116299813 |
| 2 | .58 | 300 | 300 | .219594798 | .063974829 | 0 | .0019855841 | 0 | .09226538771 |
| 2 | .60 | 300 | 300 | .176264514 | −.056134575 | 20 | −.022344085 | 11 | .09325707017 |
| 3 | .60 | 300 | 300 | .201252570 | .034882123 | 0 | .031404997 | 0 | .02859494171 |
| 4 | .60 | 100 | 100 | .308891552 | .557626005 | 0 | — | — | .00880997280 |

All tested KKT hits have C1>0. The n=4 random starts did not find the product KKT point (global-branch record m₄=.008696881 < scan min .008809973); the n=2 scan always reached the global branch; n=3 reached the new lower point. At n=2,.60 a local KKT witness against the literal Φ≥E statement is: support 18, m=0.0941024377 (>m₂(.60)=0.0932570702), KKT residual <1e−8, E=0.3949465986, Φ=0.3388120233, **Φ−E=−0.0561345753**, C1=0.2095023746. Its support is [4,6,8,9,11,14,18,20,23,25,27,29,34,38,39,41,43,44]. This is a **non-global** local KKT point; it does not refute the global-minimiser statement. It shows that any statement quantified over all KKT stationary points needs the global qualifier.

---

## 3. 2-replica / Hessian block tests

### 3.1 What the blocks are

Let S be the support, |S|=k, and let `T={g∈R^S:E_p g=0}`. In a p-orthonormal basis of T, write `K_T` for the restriction of the response kernel; its eigenvalues are λ_1,...,λ_{k−1}. Let `u=h−E` and `c=(Var_q(a)−E)/2`.

(a) **Tangent Hessian.** The second variation of F(p)=pᵀWp on the Euclidean simplex tangent space is 2 vᵀWv; writing v=p g gives `vᵀWv=m⟨g,Kg⟩_p`. Thus the p-weighted tangent Hessian is mK_T with eigenvalues mλ_j. The Euclidean matrix P W_S P (P=I−11ᵀ/k) is the same quadratic form in another metric; its minimum positive eigenvalue is listed for completeness. Local minimality makes both positive; this is second-order stability, not a C1 proof.
(b) **Two-replica covariance block.** Under the two-replica Gibbs law q, `R = [[Vh,Kuu],[Kuu,Vh]] = Cov_q(h(X),h(Y))`. Its eigenvalues are Vh±Kuu; λ_min(R)=Vh−Kuu=Γ(h), and `C1=Θ+2λ_min(R)`. R is PSD automatically (it is a covariance). A 3×3 covariance block of (a,h(X),h(Y)) has the same λ_min and adds no new sign.
(c) **Bordered response pencil.** `B_Φ = [[K_T, u],[uᵀ, c]]` has Schur complement `c−uᵀK_T⁻¹u = −Φ/2`; its inertia is (|T|,1,0) iff Φ>0. This is W1-SPEC-02's object.
(d) **m=1 truncated bordered block for C1.** Since `C1=2⟨u,(2I−K)u⟩_p−(Var_q(a)−E)`, set `A=(2I−K)^{-1}|_T` (eigenvalues 1/(2−λ_j)) and `B_C1 = [[A,u],[uᵀ,c]]`. Its Schur complement is `c−uᵀAu = −C1/2`, so B_C1 has inertia (|T|,1,0) iff C1>0. This is a new exact matrix realization of C1 (identity proved; inertia numerical here).

### 3.2 n=2 numbers (and confirmation at n=3, n=4)

| s | |S| | λ_min(K_T) | mλ_min | min positive eig(PW_SP) | λ_min(R)=Vh−Kuu | min eig B_Φ | min eig B_C1 | inertia of both |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| u1 | 21 | .01116679 | .00101453 | .128101 | .06247121 | −.230726 | −.122443 | (20,1,0) |
| .56 | 21 | .01000574 | .000912153 | .124271 | .0580994 | −.219438 | −.118360 | (20,1,0) |
| .58 | 20 | .00588872 | .000543325 | .109744 | .0503557 | −.199010 | −.112713 | (19,1,0) |
| .60 | 20 | .00249640 | .000232807 | .0962645 | .0448112 | −.194345 | −.109765 | (19,1,0) |
| n3 33 .60 | 66 | .000147932 | 4.23e−6 | — | .066744 (Vh−Kuu) | −.194288 | −.0890386 | (65,1,0) |
| n4 .60 | 400 | 6.23e−6 | 5.42e−8 | — | .0896225 | −.296938 | −.195374 | (399,1,0) |

For every row the Schur complement identity held to numerical precision: e.g. n=2,.60 `c−uᵀK_T⁻¹u=−.656332271=−Φ/2` and `c−uᵀAu=−.130313571=−C1/2`. At n=2,.60 `C1=Θ+2λ_min(R)=.171004665+2(.0448112)=.260627141`. **Conclusion of the block test:** the natural two-replica covariance Hessian is automatically PSD and only splits C1 into Θ plus a nonnegative Dirichlet term; the tangent Hessian is a local minimality condition and does not imply the C1 sign; the only exact matrix equivalences found are the bordered pencils B_Φ and B_C1, whose positivity is the same conjecture restated. No independent proof of C1 comes from these blocks.

---

## 4. SP / SDPI inequality attempt (W3-07)

### 4.1 Recorded calibration values

Here Λ=E/n, Δ=(H(p)+ln m)/n, F_s(x)=h2(x)+x ln(2s), slack=F_s(Λ)−Δ. All recorded values from W1-IT-02 are reproduced exactly (to printed digits).

| point | Λ | Δ | F_s(Λ) | slack | F_s^{-1}(Δ) | Λ/F_s^{-1}(Δ) |
|---|---:|---:|---:|---:|---:|---:|
| n1 .60 | .229958480 | .330530804 | .581152555 | .250621751 | .094694198 | 2.428 |
| n2 .56 | .183389066 | .215675552 | .497277011 | .281601458 | .053807664 | 3.408 |
| n2 .58 | .164686686 | .197340442 | .471803193 | .274462751 | .047247014 | 3.486 |
| n2 .60 | .149904377 | .181535178 | .449873984 | **.268338806** | .041887852 | 3.579 |
| n3 .60 grid block | .176589078 | .231200387 | .498377731 | .267177344 | .057729885 | 3.059 |
| n3 .60 33-code | .144458766 | .132092123 | .439313547 | **.307221424** | .027803757 | 5.196 |
| n3 .60 new | .157176043 | .162384102 | .463613886 | .301229784 | .036231917 | 4.338 |
| n4 .60 product | .149904377 | .181535178 | .449873984 | .268338806 | .041887852 | 3.579 |
| n2 u1 uniform | .526047542 | .746648261 | .746648261 | 2.2e−16 | .526047542 | 1.000 |

The printed slacks .268338806 (n=2) and .307221424 (n=3) match the W3-07 prompt. The entropy-slope inequality `Δ≤F_s(Λ)` is proved (Stage 30); the uniform u1 point is its boundary equality case. Note that the observed Λ is 2.4–5.2 times larger than `F_s^{-1}(Δ)`; this is the diagnostic that the proved lower envelope is far from the upper envelope the SDPI programme wanted.

### 4.2 No admissible G in the literal W1-IT-02 composition form

**Lemma (elementary).** Fix s∈(0,1) and a concave nondecreasing G:[0,∞)→[0,∞) with G(0)=0. If there are x0>0, ε>0 with `F_s(G(x))≤x−ε` for all x∈(0,x0], then G≡0. Proof: If G(x)>0 for some x∈(0,x0], concavity and G(0)=0 give `G(t)≥(t/x)G(x)=c t` for all 0<t≤x. Since F_s(G(t))≤t−ε<t, one has G(t)→0 as t↓0; for small t, G(t)≤1/2 and `F_s(G(t))≥G(t) ln(1/G(t))≥c t ln(1/(c t))` (using h2(y)≥y ln(1/y) and s>1/2). The right side divided by t is `c ln(1/(c t))→∞`, contradicting F_s(G(t))<t. Hence G vanishes on (0,x0]. If G(x0)=0, concavity with G(0)=0 and nonnegativity gives 0≤G(y)≤(y/x0)G(x0)=0 for y≥x0, so G≡0. Then condition (i) `Λ_n≤G(Δ_n)` would force Λ_n≤0 at every KKT point, false at e.g. n=2,.60 (Λ=.149904377). ∎

Therefore **no nondegenerate G exists** satisfying the W1-IT-02 requirements (1) and (2), regardless of which KKT data one has: the condition `F_s(G(x))≤x−ε` on a right neighbourhood of 0 is itself incompatible with a positive concave G. This kills that candidate template for O-SP; it does **not** kill SP.

An even shorter data-level contradiction works whenever x0≥the recorded n=3 Δ: if (i) held at the n=3 33-code point, `G(Δ)≥Λ=.144459`, and monotonicity of F_s would give `F_s(G(Δ))≥F_s(Λ)=.439314>Δ≥Δ−ε`, contradicting (ii). For any ε>0, `F_s^{-1}(Δ−ε)` is only slightly below F_s^{-1}(Δ)=.027804, while Λ=.144459. The same check at n=2,.60 requires `G(.181535)≥.149904` but (ii) caps `F_s(G)≤.181535−ε`, whereas F_s(.149904)=.449874. Explicit candidate forms `G(x)=c x` or `G(x)=C x^α` (0<α≤1) also fail (ii) near 0 for every c,C>0; the inverse-envelope choice `G=F_s^{-1}` has F_s(G(x))=x exactly and fails (i) by the ratios in the table above.

### 4.3 What survives for SP

- **SP is not refuted:** the entropy floor `∃s0∈(u1,3/5), c>0: Δ_n(s0)≥c ∀n` has no counterexample in this data. The minimum observed Δ among all global-branch records here is 0.132092 (n=3 33-code, .60); the new n=3 branch has Δ=.162384; n=4 .60 has .181535. All sampled KKT points have Δ>0. Among the n=2 scans the minimum Δ was the global-branch value .181535; among n=3 local KKT hits the minimum was .155311 (so the recorded 33-code remains the lowest Δ seen).
- The W1-IT-02 *composition* route from an upper envelope G is closed by §4.2. Any replacement must either avoid the `F_s(G(x))≤x−ε` composition requirement, or prove the entropy floor directly (e.g. through a lower bound on Δ such as the diagonal-deficit bound `Δ≥−(1/n)ln(1−η)≥η/n` from the record, or another n-uniform inequality). No new valid G is claimed here.
- The W1-IT-02 calibration numbers are correct as numbers; the logical implication template `(i)+(ii) ⇒ no Δ in (0,x0]` is also valid if such G existed (the proof is a one-line contradiction with Δ≤F_s(Λ)); what fails is the existence of a nonzero G.

---

## 5. Status, gaps, and reproducibility

### 5.1 Mini status ledger

| item | status after this file |
|---|---|
| C1≥0 all recorded n=2/3/4 branches | NUMERICAL support; no counterexample |
| 300-start-like kill search | NUMERICAL: no C1<0; local KKT violations of TDD and Φ≥E exist; global branches positive |
| corrected window concavity Φ≥E on global branches | NUMERICAL support at n=2,3,4; not proved; literal all-local-KKT reading false |
| new n=3 KKT candidate m=.02859494 | NUMERICAL; support 73; needs independent verification/global check |
| bordered C1 block identity | PROVED algebra; inertia NUMERICAL at n=2 and two n≥3 points |
| literal W1-IT-02 concave G with F_s(G(x))≤x−ε | **IMPOSSIBLE (proved lemma)**; template KILLED, SP not killed |
| SP entropy floor | OPEN; observed floor .132092; no counterexample |
| 343-state Λ_3 theta-body at 33-code | NOT SEEDED / NOT RUN |
| corridor | unchanged (no claim) |

### 5.2 Relation to prior work and open gates

- C1 and its C_m hierarchy are W1-IT-01 / lc-proof; the corrected curvature g''=E−Φ is W2-CH03 (factor-n correction already propagated). The new bordered block B_C1 is an exact matrix restatement of the m=1 truncation, not new evidence for C1≥0.
- The local-KKT violations of Φ−E and TDD are null/non-global controls like W2-CH03 §3.2; they do not refute the global-minimiser formulation. They do imply that any proof stated for 'every KKT point' needs the global or branch qualifier.
- No use was made of the killed TDD, the killed g_lambda, or the retracted CH-02 certificate. W32.3/G27/G0/A38-3 are not triggered by these diagnostics (no multiplicative functional and no code witness); the calibration control here is the explicit u1 uniform equality of Δ=F_s(Λ), plus the local/global nulls above.
- Open obligations remain: O-C1 all-n proof, O-SP (some replacement inequality), O-PHI global window concavity; all unrelated to corridor movement.

### 5.3 Reproduction notes

- n=2/n=3/n=4 branch table: load the two files listed in §1, build W_s^{⊗n} and a(x,y)=#{i:x_i∼y_i}; use formulas of §1 directly. n=4 product checks: max |p4−p2⊗p2|=1.05e−12; E,C1 are additive under the product.
- New n=3 point: Appendix A gives its 73 support indices and weights; recomputing Wp at s=.60 reproduces m=0.0285949417144582, kkt_on=2.1e−17 and off-slack=1.3000e−5. The FISTA procedure that found it used 300 starts, seed 12345, 10000 iterations, start index 221 before refinement; independent regeneration is requested.
- Multistart: the exact starts/step/iteration counts are in §2.5; all runs are CPU-only, using a pure-NumPy batched FISTA and exact simplex projection. The n=4 run was done on wick with OMP_NUM_THREADS=1; no GPU.
- SDPI arithmetic: F_s^{-1} was obtained by 200-step bisection on [0,.5] after verifying F_s(0)=0 and monotonicity there; the table's inverses are stable to 1e−12.

---

## Appendix A — new n=3 KKT witness (numerical, 73-support)

After refinement (warm-start FISTA), `m=0.02859494171445824`, `kkt_on=2.08e−17`, `off-slack=1.300022e−5`, E=0.47152813016614825, C1=0.26001549693267734, Θ=0.1406160599215327, Φ=2.012906695316123, Φ−E=1.5413785651499747, Δ=0.16238410171042247, Λ=0.15717604338871607, slack=0.3012297839607344.  
Support indices (0-based, base-7 lexicographic convention used by the 343-vector):

`[8, 10, 22, 23, 30, 41, 46, 48, 56, 61, 73, 74, 76, 81, 85, 86, 88, 92, 93, 95, 100, 105, 107, 108, 120, 132, 133, 139, 140, 146, 151, 152, 164, 166, 171, 180, 184, 186, 196, 198, 203, 209, 210, 212, 215, 222, 224, 229, 238, 256, 261, 263, 270, 275, 277, 287, 290, 292, 293, 302, 306, 307, 312, 315, 319, 321, 322, 326, 328, 329, 335, 337, 339]`

Corresponding weights (same order, 12 significant digits):

`[0.0170288461732, 0.0273269932083, 0.0158576599848, 0.0106155903088, 0.00873678279327, 0.0111813250822, 0.00708523236199, 0.0210168428466, 0.00829311259913, 0.0285949417145, 0.00895190483011, 0.0176892939684, 0.0218110486631, 0.0092241747466, 0.00929461725426, 0.0106633288088, 0.0092241747466, 0.00349008745232, 0.0132552821078, 0.0188092974493, 0.00972652121791, 0.023619074155, 0.0156146343344, 0.0110385540205, 0.0285949417145, 0.0188441473647, 0.00333383440524, 0.000986848436818, 0.0136529984976, 0.0155371805445, 0.0176726345366, 0.0142299658491, 0.00241325109713, 0.0246518560972, 0.0247593140062, 0.000295909397223, 0.0285949417145, 0.0241156097691, 0.0092241747466, 0.0261224367855, 0.00809816323047, 0.00187668586022, 0.0230604368665, 0.0110540604167, 0.0051067338746, 0.00131578096312, 0.0285949417145, 0.0202444655666, 0.022760232364, 0.0229275395317, 0.0188734984624, 0.00386367136783, 0.00411457621643, 0.0285949417145, 0.00357150488539, 0.000194031581608, 0.0114467820786, 0.0281876635403, 0.000510515426426, 0.0143009583427, 0.000369159263411, 0.0283734461564, 0.00587013197319, 0.00407554424097, 0.00772652897241, 0.0205584964587, 0.00812726764856, 0.0203348739619, 0.00444217059613, 0.0032454735559, 0.000467448695832, 0.027356719865, 0.019176188817]`

Sum of the weights = 1.0000000000000002; minimum positive weight = 1.9403e−4; all weights >0 on the 73-support. The point is a local KKT candidate; global optimality is not claimed.

---

*End of W3_C1SP. No commit. No corridor claim.*