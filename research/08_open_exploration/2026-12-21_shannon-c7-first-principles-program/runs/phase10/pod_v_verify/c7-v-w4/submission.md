# c7-v-w4 — Phase-10 independent audit: Pod A entropy-gap/collision attack, nonlinear CE bound, n=1/n=2 exact results, Pod S structural/SDP claims

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-99`
**Window:** 2026-12-21 16:20–16:29 EST. Write scope: `runs/phase10/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 12 candidates (`A10-01..A10-08`, `S10-01..S10-03`, `ALL10-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Pod A (or relevant Pod S) phase-10 material; no certified counterexample to the entropy-gap/weak-TRMI target was found.** Corridor unchanged: `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954`. No unconditional Θ bound; no finite-only Θ claim.

### Pod A new results
- **A10-01 VALID exact nonlinear lower bound (CE, w3):** for a global minimizer `p`, `q_{xy}=p_xp_yM_{xy}/m` has **both marginals equal to `p`** (KKT `Mp=m` on supp; `M_xx=1` gives conditional atom `p_x/m`). Hence
  **`H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) ≥ Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s)`**.
  I independently constructed q at the tightest candidate (u1 hyperplane n=3): max marginal error `1.04e-17`, `H(Y|X)=.7440716824`, identity residual `2.2e-16`, `Σp h(p/m)=.5674929087`, `nΛln(1/s)=.4500370470`, **CE RHS `=+.1174558617>0`** (actual gap `.2940346354`). This is a genuinely nonlinear information-theoretic bound, but **uniform positivity is UNPROVED**; max-atom `p_x≤m` alone insufficient; Rényi-monotonicity bounds are trivial `≤L_n`.
- **A10-02 VALID n=1 exact global minimizer + entropy gap (w2/w5):** least-entropy/global branch support `{0,1,2,3,5}`, `m_1(s)=(1+s−s²)/(5−s−s²)`, `D=1+s−s²`, `p=[m/D,m(1−s)/D,m(1−s)/D,m/D,m]`; exact `m=.3014166092(u1), 779/2579(.56), 3109/10209(.58), 31/101(.6)`; `H=1.527638,1.525958,1.519033,1.511664`; `c=.328376..330531`; `gap17=.253422..256710>0`. w5 rigorous Fraction interval cert over window: `H−17/16L≥.11134`, `H2−17/16L≥.070474`, `H−2/3ln7≥.13356`, `H2−2/3ln7≥.092693`; all positive. **n=1 only**; other u1 global minimizers have higher H (lead multistart H1.621 is a higher-entropy branch, not the min).
- **A10-03 VALID exact KKT candidates / n=2 nonproduct:** s=.56 `m=.091162998<m1²=.09123726`; s=.58 `m=.092265388<.09274170`; s=.6 `m=.093257070<.09420645`; u1 tie `.090851972`. Feasible candidates ⇒ `m_2<m_1²` for s>u1 (upper bound), c `.181535–.224005`, gap17 positive. **Global optimality n=2 open** (DNN SCS gap ~3.1e-4). A local n2 s=.6 point with c≈.173 has higher `m≈.093264>candidate .09325707`; not global, not a counterexample (root correctly excludes).
- **A10-04 VALID exact finite structure/LP negative (w1):** Fourier face `P_n`; affine dims `7^n−5^n` (my receipt n2 rank24/kernel25/affine24; n3 124/219/218). Box-line: F7² 8 projective lines all meet `B²\{0}` (0 allowed); F7³ 57 lines, **exactly 8 avoid `B³\{0}`** (e.g. `span(1,2,3)`), orthogonal 49-point hyperplanes attain equality `norm²=1/49,H=ln49`. Tensor Delsarte LP norm² bounds `.3014166/.0908520/.0273843 = θ^{-n}` below floors `.0746797/.020408` → insufficient. Nonlinear p2 support21: `norm²=.0631731563≤.0746797`, `H=2.8465343≥2.594547≥17/16L2=2.548432`; Frank-Wolfe 120 LP starts +6 SLSQP no violation; sparse reweighted-L1 partial passes. No proof.
- **A10-05 VALID finite multistart negative (w4/lead):** 25 configs n1–5, s∈[u1,.6], `any_violation=false`, all c/gap17 positive; min c `.0980115451` at u1 hyperplane n3; max qx ratio `.9332`; correlated/nonproduct beats product s>u1; local higher-energy traps excluded. Finite, not proof.
- **A10-06 VALID independent verification (w5):** definitions/KL sign, hyperplane exact KKT (`W1/W3` PSD, `W3p=m1` all343 states max dev6.94e-18), 11 Pod E candidate rows pass, cap-collision all pass, n1 exact rational points and Fraction interval floors positive; consistent with my receipts. Interval cert applies to n1 only.
- **A10-07/A10-08 docs/overall:** Pod A root PHASE10_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS and lead+w1–w5 present by16:25. Root honest/open: no proof any positive uniform β or c>0, no certified counterexample, no finite-level Θ, corridor unchanged. Minor notes: w1 04 JSON labels `affine_dim=25` (should24; rank24/kernel25; root correct); root “unique global support” means least-entropy/min-H branch—other u1 global minimizers exist with c≥; lead H1.621 branch correctly excluded. No overclaim affecting conclusions.

### Relevant Pod S phase-10 claims
- **S10-01 VALID exact/finite structure:** F7³ exactly 8 allowed lines, 0 planes; 56 affine hyperplane cosets support49 with `H=ln49`, collision `1/49` equality; mixtures pass. **Single-point swap isolation:** all `49×294=14,406` supports `(H\{x})∪{y}` solved, `feasible_nonnegative=0`; `rank A_H=49`, so removing points alone infeasible; p_H isolated among size-49 supports by this finite test. **Max-atom LP:** n3 max `p0=θ^{-3}` at support125 vertex `H=4.5090215`, collision `.0128224<1/49`; hence `p_x≤1/49` is false at n3 (only `p_x≤θ^{-n}`). n2 maxatom `θ^{-2}` at support24, `H=2.9744604`, collision `.0571025`. w3 max-atom entropy bound `H≥2.40164894>L2=2.39852378` but `<17/16 L2=2.54843151`; max atom insufficient.
- **S10-02 VALID corrected copositive S+N negative:** setup `S+N=−I−AᵀMA`, `bᵀMb=−c` gives upper bound `norm²≤c`; meaningful SDP **minimizes** c. Corrected min c: SCS `.0908519722814`, CLARABEL `.0908519729058`, matching `θ^{-2}=.0908519722822` (gap to target `.0161723`); fixed target/0.09 infeasible SCS (CLARABEL solver error low c in lead setup). Degree-2 S+N too weak, recovers max atom; no collision proof. Earlier “unbounded” JSON was an objective-direction bug (`maximize c` trivially unbounded via `M=−λbbᵀ,S=0,N=−I+λ11ᵀ`); root/w5 document and correct it. No overclaim in final.
- **S10-03:** Pod S overall no proof/no counterexample; no H3/closure advance; consistent with Pod A.

### Verdict table
| id | object | verdict |
|---|---|---|
| A10-01 | Gibbs-coupling CE nonlinear lower bound | **VALID EXACT NONLINEAR BOUND/IDENTITY**; positive at tightest candidate; uniform positivity unproved |
| A10-02 | n=1 exact global minimizer + entropy gap | **VALID PROVED n=1 EXACT + w5 interval cert**; n1 only |
| A10-03 | n=2 KKT candidates nonproduct beats product s>u1 | **VALID EXACT KKT/UPPER BOUND**; global optimality open; no counterexample |
| A10-04 | u1 face box-line/Delsarte/p2 | **VALID EXACT FINITE STRUCTURE + LP/SEARCH NEGATIVE**; LP insufficient; floor open |
| A10-05 | multistart n1–5 | **VALID FINITE NEGATIVE**; local traps excluded; not proof |
| A10-06 | w5 verification/n1 interval cert | **VALID INDEPENDENT VERIFICATION**; n1 cert positive; no n≥2 proof |
| A10-07 | Pod A docs/overclaim | **VALID DOC AUDIT**; honest open root; minor label/wording notes only |
| A10-08 | Pod A overall | **OPEN / HONEST NEGATIVE**; no proof/no certified counterexample; no Theta bound |
| S10-01 | allowed lines/cosets/swap isolation/max atom | **VALID EXACT/FINITE STRUCTURE**; no floor proof |
| S10-02 | degree-2 S+N copositive SDP | **VALID CORRECTED NEGATIVE**; min c=θ^{-2}>target; unbounded bug retracted |
| S10-03 | Pod S overall | **PRIOR/OPEN corroboration**; no proof/no counterexample; no H3/Theta advance |
| ALL10-01 | FINAL | **OPEN / EXPLICIT NO COMPLETE PROOF OF Θ(C7); no certified counterexample; no unconditional Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| Pod A w3 CE bound at u1 hyperplane n3 | PASS numeric: q marginals error `1.04e-17`; `H(Y|X)=.7440716824`; identity residual `2.2e-16`; `Σp h=.5674929087`; `nΛln=.4500370470`; **CE=+.1174558617>0**; actual gap `.2940346354` | `outputs/audit_entropy_ce.out` |
| n1 collision/extremal + face dims | PASS: p1 collision `.230851008105687` = formula, target `.2732758833`, margin `.0424248751`; H `1.5276377848>1.2972734`; n2 rank24/kernel25/affine24; n3 124/219/218 | `outputs/audit_n1_collision.out`; `outputs/audit_face_dims.out` |

## 2. Audit conclusions
1. **No complete proof:** CE uniform positivity and all-n entropy gap `H≥(17/16)L_n`/any `c>0` remain open; n2 global optimality uncertified (DNN gap); face floor/unrestricted n≥2 open; s>u1 open.
2. **No certified counterexample:** all known/tested window candidates pass; local higher-energy minima are not admissible counterexamples; root handles lead local traps correctly.
3. **Valid new math:** CE lower bound (provable identity + conditional entropy), n1 exact/interval entropy gap, n2 nonproduct upper bound/exact KKT, box-line enumeration, Delsarte/SDP negative results, corrected copositive result.
4. **No unconditional Θ(C7) bound; corridor unchanged; H3/closure unchanged** (universal C open, no upper; phase-6 rigorous lower C bounds stand).
5. Minor notes only: w1 `affine_dim=25` mislabel; root “unique support” min-entropy branch wording; finite random/solver values labelled; no overclaim.

## 3. Coverage
Polled phase10 dirs 16:20–16:29 EST. Pod A root PHASE10_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS, lead entropy n1/n2, w1–w5 READMEs/submissions/scripts/outputs, w5 verification read. Pod S PHASE10_RESULTS, w1–w5 outputs/READMEs, copositive audit read. Values checked against phase6–9 receipts. Anything later not audited.
