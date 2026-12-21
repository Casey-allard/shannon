# Round-2 T-3 (p1d-w3) — Signed-cancellation statistical-mechanics candidates

**Agent:** `p1d-w3` · **Pod/workstream:** `pod1_transplant` / `runs/round2/t3_statmech/contrib/p1d-w3/`
**Date:** 2026-12-20 · **Gate:** `GATE_VERSION = 2026-12-20-v7` (Species-2, 14 keys + gate0 anchors + all monotonicity + strict relative 1e-9 margins)

## 0. Verdict

- **Survivors: none.** Nine normalized signed/fermionic statistical-mechanics functionals were constructed, computed on all 14 gate-v7 graphs, and run through the shared verifier: **all nine exit 2, `passed: false`, `gate_version: 2026-12-20-v7`**.
- **Family scans found zero v7 passes.** ~155,648 parameter points across complex/negative fugacity, fermionic determinants, generalized Ihara zeta, vertex+det, quadratic spectral determinants, matching polynomial, signed monomer–dimer and Pfaffian monomer–dimer gave **0** zero-failure points; a pool of 287 signed functionals geometrically mixed with the positive hard-core $F_{\rm HC}$ over 45,920 weight pairs gave **0 hits and 0 near-misses**.
- **v7 makes most of these kills algebraic.** Since every normalized functional here has $\phi(\overline{K_m})=m$, the new v7 monotonicity checks force $\phi(P_3)=\phi(C_4)=2$ and $\phi(P_6)=3$ **exactly**. The negative-fugacity and matching-polynomial families have *no* parameter satisfying these anchors (exact algebra, §4); the signed monomer–dimer family has a unique anchor-satisfying point $z=-1/3,\ \beta=1/\ln 3$, which is **singular on $C_9$** ($M_{C_9}(-1/3)=0$ exactly).
- **No Round-1 artifact was modified** (Round-1 directory is frozen); all new files are inside this contrib directory.

## 1. Files written

```
README.md
submission.json
script.py                  (recomputes exact data, 9 candidate values, v7 gate reproduction; 0.45 s)
output.json                (captured stdout of script.py)
r2common.py                (shared exact polys, spectra, signed-functional evaluators)
monomer_dimer.py           (exact monomer-dimer partition functions: recursion + strong-product transfer matrix)
make_r2_candidates.py      (generator of the candidate dirs)
explore_r2.py, scan_targeted.py, matching_scan.py, pfaffian_scan.py, pool_search.py   (exploratory scans)
scan_targeted.out, matching_scan.out, pfaffian_scan.out, pool_search.out              (recorded scan outputs)
candidates/signed_hc_negfugacity/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/signed_hc_complex/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/det_mass_signed/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/ihara_zeta_loop/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/vertex_det_correction/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/quadratic_spectral_det/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/matching_polynomial/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/signed_monomer_dimer/{manifest.json,evaluate.py,output.json,gate_result.json}
candidates/pfaffian_monomer_dimer/{manifest.json,evaluate.py,output.json,gate_result.json}
```
No `__pycache__`, no binaries, no writes outside this directory.

## 2. The 14 graphs and exact data

`KEYS = Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`.

Exact independence polynomials (low-to-high) are in `r2common.py` / `output.json`; the three strong-product ones came from Round-1 exact transfer-matrix computation (checked against the recorded $C_7^{\boxtimes2}$ vector and an independent $C_5^{\boxtimes2}$ recursive counter), and the five v5 additions ($P_3,C_4,P_6,C_9$, Petersen) were verified by direct subset enumeration. Adjacency spectra of all 14 graphs are included in `output.json` (computed from the exact adjacency matrices; strong-product spectra also satisfy $(1+\lambda_i)(1+\mu_j)-1$). The monomer–dimer partition functions of the three 25/49-vertex products are computed by an exact strong-product transfer matrix over blocked-vertex subsets, validated against direct recursion on $C_3\boxtimes C_3$ and $C_4\boxtimes C_4$ to $\le 10^{-12}$.

## 3. Candidates and v7 gate verdicts

All nine candidate `gate_result.json` files record `"gate_version": "2026-12-20-v7"`, `"passed": false`, exit code 2. `script.py` reproduces each `failed_checks` list exactly and matches every output value to $<10^{-12}$.

| candidate dir / id | definition (normalized $\phi(\overline{K_m})=m$) | $C_7$ | $\overline{C_7}$ | $C_5$ | $P_3$ | $C_4$ | $P_6$ | v7 failed checks |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `signed_hc_negfugacity` / `R2-P1D-W3-SIGNED-HC-NEG-T01086` | $\ln|I_G(-t)|/\ln|1-t|$, $t=0.1086$ | 8.058907 | 9.847543 | 5.755875 | 3.278356 | 4.601608 | 6.731685 | `Cbar7_le_C5`, `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `signed_hc_complex` / `R2-P1D-W3-SIGNED-HC-COMPLEX` | $\ln|I_G(3e^{0.3i})|/\ln|1+3e^{0.3i}|$ | 4.211226 | 3.217132 | 2.975921 | 2.125563 | 2.482074 | 3.890364 | `Cbar7_le_C5`, `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `det_mass_signed` / `R2-P1D-W3-FERMION-DET-MASS` | $\ln|\det(xI-sA_G)|/\ln x$, $s=-2,\ x=1.4572$ | 12.850457 | 12.192456 | 12.829178 | 5.703570 | 8.985616 | 10.840621 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `ihara_zeta_loop` / `R2-P1D-W3-IHARA-ZETA-LOOP` | $\ln|\det(I-uA+u^2(D-tI))|/\ln|1-u^2t|$, $t=3,u=0.11351$ | 4.698873 | 3.134305 | 3.357418 | 2.342528 | 2.694426 | 4.356324 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `vertex_det_correction` / `R2-P1D-W3-VERTEX-DET` | $|V|+\alpha\ln|\det(I+sA_G)|$, $s=0.65,\alpha=-0.5$ | 8.095970 | 7.162774 | 7.207714 | 3.932165 | 4.185532 | 7.073298 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `quadratic_spectral_det` / `R2-P1D-W3-QUAD-SPECTRAL-DET` | $\sum_i\ln(0.5+0.6\lambda_i+0.2\lambda_i^2)/\ln 0.5$ | 8.893678 | 6.607655 | 7.321928 | 4.473931 | 4.000000 | 8.253409 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `matching_polynomial` / `R2-P1D-W3-MATCHING-POLY` | $\ln|\mu_G(x)|/\ln x=\|V\|+\ln|M_G(-1/x^2)|/\ln x$, $x=2.96074$ | 6.092085 | 2.875944 | 4.351561 | 2.761413 | 3.481672 | 5.372786 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate1.submultiplicative.C7_x_Cbar7`, `gate3.C7` |
| `signed_monomer_dimer` / `R2-P1D-W3-SIGNED-MONOMER-DIMER` | $|V|+\beta\ln|M_G(z)|$, $z=-0.8665,\beta=-1.05$ | 7.120122 | 5.886143 | 5.906855 | 3.326140 | 4.038110 | 6.682902 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |
| `pfaffian_monomer_dimer` / `R2-P1D-W3-PFAFFIAN-MONOMER-DIMER` | $|V|+\beta\ln|\operatorname{Pf}S_G(s)|$, $s=-0.2462,\beta=2$ | 6.061840 | 4.034347 | 4.329889 | 2.741538 | 3.483077 | 5.339516 | `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7` |

Full 14-key values for every candidate are in `candidates/*/output.json` and in `output.json → candidate_summary`. All candidates have `Kbar_2,3,4 = 2,3,4` exactly. The gate0 alpha/Theta lower anchors and the pre-existing monotonicity checks `Cbar7<=C5`, `C5<=C7` pass for all except the two signed hard-core candidates (which also fail `Cbar7<=C5`); the v7 additions `P3<=Kbar_2`, `C4<=Kbar_2`, `P6<=Kbar_3` fail for **every** candidate.

## 4. Exact algebraic kills (proved, written proof)

Because every candidate here is normalized to $\phi(\overline{K_m})=m$ exactly, v7 forces
$$\phi(P_3)=\phi(C_4)=2,\qquad \phi(P_6)=3.$$

1. **Negative real hard-core fugacity has no v7-anchor point.** For $\phi_t(G)=\ln|I_G(-t)|/\ln|1-t|$, $0<t<1$: $\phi_t(P_3)=2$ with $I_{P_3}(z)=1+3z+z^2$ forces $|1-3t+t^2|=(1-t)^2$, whose only root in $(0,1)$ is $t=1/2$ (the other roots are $t=0,2$). At $t=1/2$, $I_{C_4}(-1/2)=1-2+1/2=-1/2$, so $\phi(C_4)=\ln(1/2)/\ln(1/2)=1\ne2$. Hence no negative real fugacity satisfies the v7 anchors.
2. **Matching polynomial has no v7-anchor point.** $\mu_{P_3}(x)=x^3-2x$, $\mu_{C_4}(x)=x^4-4x^2+2$. For $x>1$, $\phi(P_3)=\ln|x^3-2x|/\ln x=2$ forces $|x^3-2x|=x^2$, whose only solution in $(1,\infty)$ is $x=2$. At $x=2$, $\mu_{C_4}(2)=2$, so $\phi(C_4)=\ln2/\ln2=1\ne2$.
3. **Signed monomer–dimer's unique anchor point is singular on $C_9$.** For $\phi(G)=|V|+\beta\ln|M_G(z)|$, the three equations $\phi(P_3)=2,\phi(C_4)=2,\phi(P_6)=3$ read $\beta\ln|1+2z|=-1$, $\beta\ln|1+4z+2z^2|=-2$, $\beta\ln|1+5z+6z^2+z^3|=-3$. The first two imply $|1+4z+2z^2|=(1+2z)^2$, i.e. $z\in\{0,-1/3,-1\}$; $z=0$ is singular, $z=-1$ gives $|1+2z|=1$ and forces no finite $\beta$. At $z=-1/3$: $\beta=1/\ln3$ and indeed $P_3=2,C_4=2,P_6=3$ exactly (the monomer–dimer values are $1/3,1/9,1/27$ in modulus). But $M_{C_9}(-1/3)=1-3+3-30/27+9/81=0$ **exactly** (verified with `Fraction` in `script.py`), so $\phi(C_9)=-\infty$: this unique anchor point cannot satisfy the finite-value v7 gate.
4. **Why the remaining families cannot be repaired by the anchors:** for the spectral determinant families the values at $P_3,C_4,P_6$ are all $>2,>2,>3$ across the scanned ranges (e.g. `ihara_zeta_loop` gives 2.3425, 2.6944, 4.3563; `det_mass_signed` gives 5.70, 8.99, 10.84), so they fail the v7 monotonicity anchors as well as Gate 3 ($C_7$ above $\vartheta$).

## 5. Parameter-space scan summary (all zero v7/v6 passes)

Recorded in `output.json → scan_kills`; raw outputs in `scan_targeted.out`, `matching_scan.out`, `pfaffian_scan.out`, `pool_search.out`.

| family | grid points | zero-fails | closest finding |
|---|---:|---:|---|
| fermionic determinant $\ln|\det(xI-sA)|/\ln x$ | 72,000 | 0 | 22 points pass all non-$C_7$ v6 checks; min $C_7=10.205666$ at $s=-3,x=2.05964$ |
| generalized Ihara zeta | 18,000 | 0 | min $C_7=4.698875$ among only-$C_7$ failures, at $t=3,u=0.11351$ |
| vertex count + det | 6,000 | 0 | near-$\vartheta$ point $s=0.3,\alpha=5$: $C_7=3.316953<\vartheta$ but $\overline{C_7}=0.065563$, many anchor/duality fails |
| quadratic spectral det | 220 | 0 | min $C_7=8.893678$ among only-$C_7$ failures |
| matching polynomial | 1,800 | 0 | fewest fails 2: $x=2.96074$, $C_7=6.092085$, $C_7\boxtimes\overline{C_7}$ submult + $C_7$ |
| signed monomer–dimer | 38,640 | 0 | 1,733 only-$C_7$ failures; min $C_7=7.120174$ at $z=-0.8665,\beta=-1.05$ |
| Pfaffian duplicated gadget | 10,668 | 0 | 274 only-$C_7$ failures; min $C_7=6.062231$ at $s=-0.2462,\beta=2.0$ |
| complex fugacity independence poly | 7,920 | 0 | signed best $r=3.0,\theta=0.3$: 5 v7 fails |
| negative real fugacity | 400 | 0 | best $t=0.1086$: 5 v7 fails |
| $\theta^{1-a-b}F_{\rm HC}^a H^b$ mixtures (287 $H$, 160 weight pairs) | 45,920 | 0 | **0 hits, 0 points with ≤1 fail** |

Structural reasons observed: all these signed/fermionic functionals are spectral/partition-function quantities that either (a) exceed $\vartheta(C_7)$ when their other gate values are in range (the hard window $[3.25884,\vartheta_7)$ is only 1.8% wide), or (b) drop below the certified lower anchors $P_3\ge2,C_4\ge2,P_6\ge3,C_9\ge4$ when tuned to make $C_7$ small. The signed determinants also violate the co-homomorphism monotonicity `Cbar7<=C5` (hard-core families) or the v7 perfect-graph equalities.

## 6. Prior art / closed-bucket audit

- **Closest closed buckets:** 28 (Lee–Yang zeros / independence polynomial / matching), 3 & 10 (spectral/fermionic determinant), 1 (nonnegative packing), 14/24 (3-tensor functors). None of these candidates is a fixed-level Lasserre/Terwilliger SDP, an $\ell_2$/Hilbert/PSD relaxation, a field/submodular/fractional Haemers rank, a degree-2 RLT/Shor LP, or a scalar 3-tensor functor; they break the positivity/PSD assumption by signed determinant/Pfaffian/alternating-series weights.
- **Cycle-30 prior work:** `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/packing/cycle30_packing.md` and `.../critic/critic_packing.md` sealed raw Ihara/Bartholdi Mahler measure $M^{1/N}=d-1$, $I_G(-1)$ cohomology, and Chertkov–Chernyak loop-series truncations / Bethe–Ihara resummations. This work does not re-propose those normalizations: it tests **Kbar-anchored** log-determinant / matching / Pfaffian functionals on the v7 14-key gate and records the exact anchor-algebra kills above.
- **Round-1 prior work (frozen):** `runs/round1/pod1_transplant/subteams/statistical_mechanics/agents/p1d-w3/` contains the killed positive hard-core $F_{\rm HC}(\lambda)$, $\vartheta$–$F_{\rm HC}$ mixture (θ-cancellation lemma), cluster truncation, Lee–Yang radius and Mayer virial candidates (gate v5). Nothing there was modified.
- **Archive searches used:** Vrana asymptotic spectrum; asymptotic spectrum co-homomorphism; Haemers fractional clique cover; Schrijver theta; curvature asymmetry complement duality; W32.3; Lee–Yang zeros independence polynomial; hard-core pressure partition function graph; cluster expansion polymer gas Shannon capacity; independence polynomial real-rooted C7; matching polynomial Shannon capacity monomer dimer; Pfaffian orientation graph capacity; Holant holographic signature Shannon capacity; Ihara zeta graph capacity determinant; loop series Chertkov Chernyak Bethe partition function; fermionic Gaussian determinant graph functional; signed independence polynomial negative fugacity; graph zeta determinant theta Lovasz.

## 7. Status vocabulary

- **proved (written proof):** v7 anchor equalities $\phi(P_3)=\phi(C_4)=2,\phi(P_6)=3$ for normalized ($\phi(\overline{K_m})=m$) functionals; the no-anchor-point arguments for negative real fugacity and matching polynomial; the uniqueness of the signed monomer–dimer anchor point and the exact singularity $M_{C_9}(-1/3)=0$.
- **numerical (deterministic high-precision / float64):** all 14 values of all nine candidates; threshold-free scan counts; determinant/Pfaffian values from double-precision linear algebra (`slogdet` of matrices up to 98×98); monomer–dimer transfer-matrix values (validated to 1e-12 against direct recursion on smaller products); `script.py` reproduces every candidate's shared-verifier failed-check list exactly.
- **computer-assisted / exact arithmetic:** independence polynomials (exact integers), adjacency spectra (from exact adjacency matrices), monomer–dimer partition polynomials on small graphs (exact recursion); the $C_9$ zero checked with `Fraction`.
- **killed:** all nine candidates (gate v7 `passed:false`, exit 2); all parameter families in §5 (0 passes).
- **survivor:** none. No $\Theta(C_7)$ bound moved; formal v7 pass would be provisional only.

## 8. Falsifier

- To refute any kill, run `checks/verify_candidate.py` (current gate) on `candidates/<name>/manifest.json`; all record `gate_version: 2026-12-20-v7`, `passed: false`. The no-anchor statements are refuted by any parameter satisfying $P_3=C_4=2,P_6=3$ inside the stated family; the matching and negative-fugacity statements are exact algebra, and the signed monomer–dimer one reduces to the exact zero $M_{C_9}(-1/3)=0$.
- For the scan kills, a v7-passing parameter point in any of the listed families would refute them; the grid sizes and search ranges are recorded in `output.json → scan_kills` and the raw `*.out` files.
