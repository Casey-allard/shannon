# Red-team audit evidence (support for README.md)

This appendix records the raw probe output and the exact record lines behind the claims in `README.md`.

## 1. Probe 1 — is Σ_d N(d)=M² a level-2 Lasserre consequence? (n=2, Las₂⁺)

`probe_idel_iv.py` (imports Stage-41 engine read-only), run on wick:

```
[C7FFTWedderburnEngine n=2] Init in 0.00s | N=49 | n_st=21 | pair_rep_orbs=72 | n_vars=237 (k1=1, k2=7, k3=35, k4=194) | k_orbs=10 -> 19 blocks
[C7^2 pos it=1500] P= 10.01342 D= 10.01054 rp=2.32e-05 rd=3.87e-05
p_obj 10.013421829103505 y0 0.20435554753272459 N*y0 10.013421829103505
n distinct k2 keys 7 n_vars k2 7
M = 10.013421829103505  E[X^2] = 100.26713090816952  M^2 = 100.26861672756658  ratio 0.9999851816107018
E[X^2]-M^2 = -0.00148581939706105
```

Reading: the ADMM iterate (p_obj 10.0134, above the certified upper bound 10.01098) gives E[X²]=Σ_dN(d) equal to M² to within the primal residual r_p=2.3e−5 (ratio .9999852, difference −1.49e−3). So equality is tight at this iterate.
This is NOT a theorem: any genuine probability distribution over independent sets is level-2 feasible (all Lasserre constraints hold), and the mixture q·(uniform translates of a max independent set)+(1−q)δ_∅ has E[X²]=M²/(1−q)>M². E.g. on C7, q=2/3 gives M=2, E[X²]=6, M²=4.
Therefore the universal claim 'for every translation-invariant level-2 Lasserre point, (iv) Σ_dN(d)=M²' is false; the valid inequality is E[X²]≥M² (Cauchy–Schwarz on the pair (1,Σx) of the level-2 moment matrix).

## 2. Probe 2 — n=2 IDel MILP with (iv) equality vs ≥ (C=11)

`probe_idel_relax.py`: 20 integer variables (one per rep of {t,−t} in Z7²\B), bounds 0..11, 49 Fourier inequalities, Σ_reps N_t = (C²−C)/2 = 55 (equality) or ≥55 (relaxed).

```
nv 20 sum-reps target for equality (C^2-C)/2= 55
ge status 2 success False The problem is infeasible. (HiGHS Status 8) 0.0 s
eq status 2 success False The problem is infeasible. (HiGHS Status 8) 0.1 s
```

Both infeasible ⇒ D_int(7,2)=10 is robust to the =→≥ repair (the value did not come from the invalid equality constraint).

## 3. Probe 3 — n=3 IDel MILP with the valid (iv) ≥ (C=34)

`probe_idel_n3_ge.py`: 158 integer variables (translation pairs of non-edge differences), 343 Fourier inequalities, Σ_reps N_t ≥ 561 (C=34), time_limit 60 s.

```
nv 158 target 561
ge status 1 success False Time limit reached. (HiGHS Status 13) time 60.0
```

The record's equality-constrained C=34/C=33 runs were also time-limited (600 s each; `nt_il2_2pt_logged.log:202,403`). So the n=3 question is undecided in both versions.

## 4. Record lines quoted

- `research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/README.md:22-23`: "full level-3 ... fresh upper bound 10.010273; recorded bracket [9.911454, 10.005138]; with alpha(C7^2)=10 this is `Las_3^+(C7^2)=10` exactly."  → upper bound 10.005138 > 10; the last clause does not follow. `README.md:151-153` repeats it.
- `research/06_socratic_steps/socratic_step21_breakthrough/00_REVIEW/STATE_SYNTHESIS.md:108`: "The lower endpoint 3.2721 = (114.63044)^{1/4} is Opus Cor A41-4, **conditional on Stage 41’s A41-1 residual bound, which was never computed**".  → the 3.2721 quoted in AG §2 / STEP23 §0.4 is conditional.
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:29,64`: A41-1 float-block caveat (primal LB certified on computed float blocks; off-block leakage bound δ_b never computed); `Las_2^+(C7^4) ∈ [114.63044, 116.37658]`.
- `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md:63,241`: Fork F-O `[CERTIFIED NUMERIC]` — O_p(C7) locks at 3.50000 for r=1..4, d=5..21, p∈[0.1,15], ne≤1e−11.
- `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md:233-235`: C7 table: r=2,d=7 real gives 3.50000 at p=0.5,1,2,5.
- `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/S30_2_INTEGRALITY_SLOPE_BL.md:44`: "(n1+n2)Q(p1⊗p2)=n1Q(p1)+n2Q(p2)... n max Q is superadditive and nΛ_n(u1+) is subadditive. By Fekete, Λ_n(u1+)→Λ∞:=inf_nΛ_n(u1+)."
- `research/06_socratic_steps/socratic_step23_convocation/probabilist/README.md:50` (table) and 56-58 (P1 conjecture): Q₂=0.700521, Λ₂=0.194034; Q₂ bracketed [0.700521,0.816417] (§0, last bullet), i.e. Λ₂∈[0.139106,0.194034].
- `research/06_socratic_steps/socratic_step23_convocation/number_theorist/README.md` §2 exact claims (b): "For every translation-invariant level-2 Lasserre point y ... (iv) Σ_d N(d)=M² ... Hence ILas₂(C7^n) ≤ D_int(7,n)."

## 5. Counterexample detail (mixture)

Let C be a maximum independent set of C7^n, let μ be uniform over its 7^n/|C| (if the orbit is that large) translates, and let δ_∅ be the empty set. Then for q∈(0,1)
  y_S = q·P_μ(S⊆X)+(1−q)·1_{S=∅}
is the moment sequence of a genuine probability distribution over independent sets, hence every Lasserre constraint holds at every level. It is translation-invariant whenever μ is (e.g. average over all translates). Its M=Σ_v y_v = q|C| and Σ_dN(d)=E[X²]=q|C|²=M²/q>M². This refutes the claim that (iv) is implied.
(Whether an *integral* counterexample exists — i.e. D_int^≥>D_int somewhere — was not settled; at n=2, = and ≥ both give 10.)

## 6. Suggested corrections to the ledger

- label `ILas₂(C7^n)≤D_int(7,n)` as: [Proved] for D_int^≥ (with (iv) ≥); the equality version is [gap].
- label τ(2)=3: [open]; data: τ(1)=2, τ(2)≥3, τ(3)≥3, τ(4)≥3.
- label L₂≥3.2721: [conditional on A41-1].
- label O(C7)≤4: [Numerical, validity requires exact representation]; add the numeric O(C7)=3.5 bound from Stage 37 and remove the 'conflict' claim.
- label (L_int): [Conjecture]; d≤6 data [Numerical]; the d=7 threshold 4026.3 is [Numerical, from lower bounds].
- label P1: [Conjecture]; add that Q₂ is only bracketed so even n=2 is not settled.
