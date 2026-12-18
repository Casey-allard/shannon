# W5_LAMBDA — Wave 5: 343-state Λ3 theta-body SDP at n=3 candidates

**Timeline:** tree-bba8c42c2ad1a828 · task w5-lambda  
**Shared task:** task-51 (claimed; completing with this file)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_LAMBDA.md` only. No commit. No other repository file modified.  
**Corridor:** unchanged; no corridor claim and no admission claim. All reported values are numerical SDP values computed CPU-only on `ssh wick`.

**Inputs read:** `WAVE4_INTEGRATION.md` (W5-09, §6; W4 status), `WAVE1/W1_IT.md` (W1-IT-03 card), `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md`, `WAVE4/W4_C1N3.md` §2.6 and Appendices A/B, `WAVE3/W3_C1SP.md` Appendix A, `WAVE4_VERIFY.md` §1, `WAVE5/W5_C1.md` §0. Data read-only: orbit-0 33-code file `search/upper/c7_cube_33_orbits.txt`; W4 author arrays copied to `/tmp/w5lambda/` (`p33_060.npy`, `p73_060.npy`, `pB_060.npy`, `p_m85_060.npy`).

---

## 0. Bottom line

1. **The 343-state Λ3 theta-body SDP was implemented and calibrated.** I used the sparse conic dual of the Λ3 hypograph SDP on `G = C7^{⊠3}` (a 344×344 PSD block, 4459 strong-product edges, 343 exp cones). Calibration: n=1 uniform gives logθ(C7) to 1.5e−11; n=2 uniform gives 2 logθ(C7) to 6.6e−9 (CLARABEL); the three 33-code pair marginals reproduce W1-IT-03 to ≤2.1e−9; n=3 uniform q gives 3.59778547661 vs 3 logθ(C7)=3.59778566274 (difference 1.9e−7, the SCS accuracy floor).
2. **The W1-IT-03 “n=3 Λ3 at the 33-code” test is exactly tight and therefore vacuous as a falsifier.** For every independent `C` and `q = uniform on C`, the characteristic vector `x = 1_C` lies in `TH(G)`; since `x≤1` on `TH(G)`, `max_x Σ q log x = 0` and `Λ3(q)=H(q)=log|C|` exactly. For the orbit-0 33-code this gives `Λ3 = log 33 = 3.4965075614664802`; SCS gives 3.49650755743 (within 4e−9). There is no FI-4 kill; the single-block inequality is the already-proved conditional Marton/E5 case and is saturated.
3. **KKT candidate values (θ-body diagnostics, not code tests).** At `s=.60`: `Λ3(p33)=[3.4272162537, 3.4272162619]`, `Λ3(p73)=[3.3984687756, 3.3984687926]`, `Λ3(p85/B)=[3.4491999908, 3.4492000155]`, extra `Λ3(p83/N85)=[3.4154586988, 3.4154587715]`. All are below the theta-body ceiling `logθ(C7^3)=3.59778566274` and below their `H(q)`. The `p33/p73/p85/p83` vectors are KKT minimizer marginals, not uniform laws on independent sets, so they have no FI-4 kill interpretation.
4. **No corridor claim, no admission, no commit.** FI-4 remains OPEN. The remaining n=3 fractional-cover object is the three-pair cover already PASS in W1-IT-03 (margin +0.0348978485); the next genuinely new falsifier is n=4 triples α=1/3.

---

## 1. Objects, the pre-registered test, and the exact 33-code identity

`G = C7^{⊠3}` has N=343 vertices; two vertices are adjacent iff in every coordinate they are equal or adjacent on C7 and they are not identical (degree 3^3−1=26; |E|=4459). `E` is asserted in the code.

`TH(G) = { x∈[0,1]^N : ∃ Y∈S_+^{N+1}, Y_00=1, Y_0i=Y_ii=x_i (i=1..N), Y_ij=0 for ij∈E }.`
`θ(w) = max_{x∈TH(G)} ⟨w,x⟩`, and
`Λ3(q) = H(q) + max_{x∈TH(G)} Σ_v q_v log x_v = inf_{w>0} [ log θ(w) − ⟨q,log w⟩ ]`.

Elementary ceilings: `Λ3(q) ≤ H(q)` (since every x∈TH(G) has 0≤x_v≤1) and `Λ3(q) ≤ log θ(G)` (take w=1 in the infimum). Here `θ(C7^3)=θ(C7)^3=36.51728326918372`, so the **theta-body ceiling is `logθ(C7^3)=3 logθ(C7)=3.597785662740174`**.

**Pre-registered W1-IT-03 test at n=3.** For an independent set `C⊆C7^3`, `U` uniform on C, and a fractional coordinate cover `(B_j,α_j)`, FI-4 asserts `log|C| ≤ Σ_j α_j Λ_{B_j}(q_j)`. At n=3 the new pre-registered object is the single-block cover `(B=[3], α=1)`, giving the threshold `log|C| ≤ Λ3(q_123)`. (A cover mixing `[3]` with weight α<1 with the scaled three-pair cover has RHS `α log33+(1−α)·3.5314054100 > log33` at the 33-code, so it does not lower the threshold.) Kill criterion: any code/cover with RHS < log|C|. For the orbit-0 33-code, `log|C|=log33=3.4965075614664802`.

**Exact equality for every independent code (single-block test cannot fail).** If C is independent and q is uniform on C, then `Y=(1,x)(1,x)^T` with `x=1_C` satisfies `Y⪰0`, `Y_00=1`, `Y_0i=Y_ii=x_i` and `Y_ij=x_ix_j=0` for every edge. Hence `x=1_C∈TH(G)`. The 2×2 principal minor `(1,x_i;x_i,x_i)⪰0` gives `0≤x_i≤1` for all x∈TH(G), so `Σ q log x ≤ 0`, while `x=1_C` gives 0. Thus `max_{x∈TH(G)}Σ q_v log x_v=0` and `Λ3(q)=H(q)=log|C|` **exactly**. The computation at the 33-code is therefore a consistency check, not a falsifier of FI-4.

**The five tested distributions.** All vectors sum to 1; the listed `m=pᵀWp` at `s=.60` were rechecked from the arrays.

| name | origin | support | `m` at s=.60 | kind |
|---|---|---:|---:|---|
| `u33` | orbit-0 33-code (`c7_cube_33_orbits.txt`), uniform | 33 | — (independent set; 0 bad pairs found) | uniform on an independent set (the W1-IT-03 code test) |
| `p33` | W4 C33 KKT branch, `rt2_code33_0.600.npy` | 66 | 0.028604639494582744 | KKT minimizer marginal, not a code law |
| `p73` | W3-C1SP Appendix A → `p73_060.npy` | 73 | 0.02859494171445823 | KKT minimizer marginal, not a code law |
| `p85` | W4-C1N3 Appendix A (branch B) → `pB_060.npy` | 85 | 0.028438620865982603 | KKT minimizer marginal, not a code law |
| `p83` | W4-C1N3 Appendix B (N85, extra) → `p_m85_060.npy` | 83 | 0.02854122462041819 | KKT minimizer marginal, not a code law |

`p33` is the “66-support KKT-p marginal” that W1-IT-03 explicitly warned is not the uniform 33-code law. The supports of p33/p73/p85/p83 are not independent sets and their weights are not uniform (H(q) values in §4), so none of them is a valid q_123 marginal of a uniform code law; Λ3 at those vectors is a θ-body diagnostic only.

---

## 2. SDP formulation, solver, and the numerical bracket

I solved the conic dual of the hypograph problem

`max_{t,Y} Σ_{i∈S} q_i t_i`  subject to  `Y∈S_+^{344}`, `Y_00=1`, `Y_0i=Y_ii`, `Y_ij=0 (ij∈E)`, `(t_i,1,Y_0i)∈K_exp (i∈S)`,

where `K_exp = {(x,y,z): y e^{x/y} ≤ z, y>0}`. With dual variables μ, λ∈R^343, γ∈R^S_{>0}, ν∈R^E and β∈R^S, the dual actually solved is

`min μ + Σ_i β_i`  s.t.  `M(μ,λ,γ,ν) ⪰ 0`  and  `β_i ≥ −q_i + q_i log(q_i/γ_i)` for i∈S,

where the 344×344 symmetric M has

`M_00=μ`, `M_ii=−λ_i`, `M_0i=M_i0=(λ_i−γ_i)/2` for i∈S (and `=λ_i/2` for i∉S), `M_ij=ν_e` for edges (free), and `M_ij=0` for all other i,j≥1.

With γ as the dual weight, `M(γ)⪰0` is the standard weighted-θ SDP dual; the dual objective equals `max_{x∈TH}Σq log x = Λ3(q)−H(q)` (the optimum has scale θ(γ)=1; observed μ≈1.00000003 at p33). The primal and dual optima agree by conic strong duality (Slater point: uniform x). The formulation was validated at n=1 and n=2 (below, plus the W1-IT-03 pair-marginal replay).

**Implementation.** A single scipy sparse linear map assembles M from the `1+343+|S|+4459` variables (about 4.84k–4.89k variables; ~5.5k nnz). Main solver: SCS v3.3.2 through CVXPY 1.9.3, `eps_abs=eps_rel=1e-8`, `max_iters=200000`, status `optimal`. No arbitrary cap was applied; the solver stopped on its own criterion. Peak memory ≈185 MB per solve; wall time quoted in §6.

**Numerical bracket (same solve, two sides).** Let `Y` be the dual value of the PSD constraint (a near theta-body matrix). I computed
`lower = Σ_{i∈S} q_i log Y_0i`, `upper = μ+Σβ` (the SCS dual objective).
For each solve I checked `Y_00≈1`, `max_i |Y_ii−Y_0i|`, `max_e |Y_e|`, and `λ_min(Y)`; the resulting windows are printed in §4. These are numerical windows at solver tolerance, not certified rational bounds.

---

## 3. Calibration and validation

| check | computed | reference | difference |
|---|---:|---:|---:|
| n=1, q uniform on C7 (CLARABEL) | Λ1=1.1992618875648 | logθ(C7)=1.1992618875801 | −1.5e−11 |
| n=2, q uniform on 49 (CLARABEL) | Λ2=2.3985237817932 | 2logθ(C7)=2.3985237751601 | +6.6e−9 |
| n=2, q uniform on 49 (SCS eps 1e−8) | Λ2=2.3985237684549 | same | −6.7e−9 |
| n=2, three u33 pair marginals (CLARABEL) | 2.35579561624, 2.35096938161, 2.35604582640 | W1-IT-03: 2.3557956152, 2.3509693795, 2.3560458252 | ≤2.1e−9 (same multiset; digit-order labels permuted) |
| n=3, q uniform on 343 (SCS eps 1e−8) | Λ3=3.5977854766078 | 3logθ(C7)=3.5977856627402 | −1.9e−7 |
| n=3, u33 uniform 33-code (SCS eps 1e−8) | Λ3=3.4965075574340 | log33=3.4965075614665 (and exact identity) | −4.0e−9 |

The n=2 pair-marginal replay uses the actual uniform 33-code marginals (digit order from `(a,b,c)→a·49+b·7+c`); W1-IT-03's quoted three values match as a multiset to 2.1e−9. The n=3 uniform calibration (q invariant under the full automorphism group; by concavity the maximizer may be averaged) tests the 343-state PSD block and gives the SCS accuracy floor ≈2e−7. The bracket windows for the candidate solves are much narrower (see §4), because the lower and upper values come from the same solve.

---

## 4. Results

| q | H(q) | Λ3(q) tight SCS | numerical bracket [lower, upper] | H−Λ3 | logθ(C7^3)−Λ3 | exp(Λ3) |
|---|---:|---:|---:|---:|---:|---:|
| `u33` | 3.4965075614664802 | 3.4965075614664802 (exact) | SCS 3.49650755743 ±4e−9 | 0 | 0.101278101274 | 33 |
| `p33` | 3.9504627230774694 | 3.42721626 | [3.427216253661, 3.427216261920] | 0.5232464611575751 | 0.1705694008202796 | 30.7908097871 |
| `p73` | 4.041677745060559 | 3.39846879 | [3.398468775611, 3.398468792592] | 0.643208952468271 | 0.199316870147886 | 29.9182539044 |
| `p85` | 4.036749949111118 | 3.44920002 | [3.449199990774, 3.449200015467] | 0.5875499336442989 | 0.14858564727335466 | 31.4752025592 |
| `p83` | 4.055923470893790 | 3.41545877 | [3.415458698799, 3.415458771506] | 0.6404646993881138 | 0.18232689123449797 | 30.4309070587 |

Bracket diagnostics (from the same solve, Y = PSD dual value):

| q | Y_00 | λ_min(Y) | max abs(diag−row0) | max abs(edge) | upper−lower gap |
|---|---:|---:|---:|---:|---:|
| `u33` | 0.99999999750 | −1.3e−14 | 2.6e−9 | 4.7e−11 | −2.1e−9 |
| `p33` | 0.999999999548 | −8.3e−15 | 2.0e−8 | 6.8e−9 | 8.3e−9 |
| `p73` | 0.999999997647 | −5.8e−14 | 9.4e−9 | 5.1e−9 | 1.7e−8 |
| `p85` | 0.99999999935 | −1.2e−14 | 8.5e−9 | 5.4e−9 | 2.5e−8 |
| `p83` | 0.99999999765 | −2.2e−14 | 1.5e−8 | 9.3e−9 | 7.3e−8 |


Notes: for `u33`, the analytically exact value is `log33`; the SCS bracket is slightly below it by ≤4e−9 (solver tolerance). Exponentiated values: `exp(Λ3(p73))=29.9182539044 < exp(Λ3(p83))=30.4309070587 < exp(Λ3(p33))=30.7908097871 < exp(Λ3(p85))=31.4752025592`, all below `θ(C7^3)=36.5172832692`; `exp(Λ3(u33))=33`.

---

## 5. Verdict under the W1-IT-03 criterion, and reading

- **Uniform 33-code (`u33`): NO KILL (PASS by exact equality).** `Λ3(q)=log 33` exactly; the SCS value agrees within 4e−9. However this is not evidence for FI-4 beyond the already-proved conditional Marton/E5 inequality: the single-block test is identically tight for every code. It cannot falsify FI-4 and must not be cited as a successful new test. FI-4 remains OPEN (θ-strength only).
- **KKT candidates (`p33`, `p73`, `p85`, extra `p83`): diagnostics only.** None is the uniform law on an independent set; the FI-4 hypothesis does not apply to these distributions. Their Λ3 values are all strictly below `logθ(C7^3)` (the theta-body ceiling) and below `H(q)` (the trivial entropy ceiling). Because all four candidate Λ3 values lie below log33, they must not be quoted as “FI-4 violated”: q is not a code law (W1-IT-03 explicitly warned about this for the 66-support KKT marginal).
- **No corridor claim, no status promotion, no ledger/crossref update.** The 33-code computation is a calibration/consistency result; the candidate numbers are θ-body diagnostics. The unrun real FI-4 tests remain n=4 triples α=1/3 (W1-IT-03) and the already-tested three-pair cover.

---

## 6. Reproduction and files

Scripts (wick CPU, `/tmp/w5lambda/`; nothing outside this report was written in the repository):

- `scs_lambda3.py` — sparse dual Λ3 conic program for modes `unif`, `u33`, `p33`, `p73`, `p85`, `p83`; SCS eps given on the command line. Key lines: `edges = adjacency from (I+A7)^{⊗3}−I` (4459 edges), dual sparse map (μ,λ,γ,ν), `beta >= −qS + qS log qS − qS log γ`. Produces `scs_res_<mode>.json`.
- `scs_lambda3b.py` — same plus bracket from the PSD dual value `Y`: saves `scsb_res_<mode>.json`, `Y_<mode>.npy`, `scs_z_<mode>.npy`; prints lower/upper/gap diagnostics. This is the source of the tight table numbers.
- `sparse_lambda3.py` — CLARABEL sparse-dual n=3 uniform attempt (started; had not returned after ~12 min / 20+ GB RSS, was stopped; not used). `dual_lambda3.py` — earlier full-matrix dual CLARABEL variant (abandoned). `lambda3.py` — first primal attempt with a wrong edge mask (`a(x,y)>0`, 47,677 pairs, not strong-product adjacency); discarded; no reported number uses it. All final solver scripts assert E==4459.
- `pairval.py` — n=2 non-uniform 33-code pair-marginal replay (matches W1-IT-03), `test_dual.py`, `test_dual_log.py`, `dual_test.py`, `sparse_test.py`, `scs_test.py` — n=1/n=2 formulation checks; `theta343_test.py` — θ linear SDP attempt.

Commands: `OMP_NUM_THREADS=4 ~/shannon/.venv/bin/python -u /tmp/w5lambda/scs_lambda3b.py p33 1e-8` (etc.). The final solver scripts assert E==4459. Peak memory ≈185 MB; runtimes: `u33` 12.2 s, `p33` 451.6 s, `p73` 590.5 s (eps 1e−8); `p85` 183.4 s; `p83` 213.9 s. Preliminary eps=1e−6 values (for reference only, not table): p33 3.4272139393, p73 3.3984851902, p85 3.4492210366, p83 3.4154876937.

Data: orbit-0 33-code decoded from `search/upper/c7_cube_33_orbits.txt` (33 points, 0 bad pairs); candidate vectors from the W4/W3 appendices via `/tmp/w4c1n3/` copies. `m` checks on the arrays: p33 0.028604639494582744, p73 0.02859494171445823, p85 0.028438620865982603, p83 0.02854122462041819.

---

*End of W5_LAMBDA. No commit. No corridor claim.*