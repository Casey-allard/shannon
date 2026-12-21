# c7-e-w4 — Phase 19: three-step Bellman multipliers M_i and path-probability Q3; V=1 fails, no negative cycle found

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 19; same roster) |
| Target | prefix multipliers `M_i(π)=E[C_{i+1}C_{i+2}C_{i+3}|π]` vs `ρ³=e^{−3Λln(1/s)−3c}`, c=.02708374 (and any c>0); candidate potentials `V=1`, `Csuf`, `E remaining product`; path-probability `Q3`; violating prefixes/cycles |
| Status | **`V=1` fails: many prefixes have M_i/ρ³>1 (max 1.640224 at p1³/p1⁴/p1⁶; p1⊗p2 1.3587; S62 1.4036; S65 1.4187; p* 1.3230; p2² 1.263–1.327; S20² 1.302).** H/H×H/Hdef/uniform are at or below; H and H×H saturate `M=ρ³` exactly (within c rounding). No positive-probability cycle exceeding the threshold found; H×H periodic blocks sit at equality. `Csuf` does not dominate M; `V=product` is only ρ=1 identity. No R_full/R_J negative; no unconditional Θ claim. EOH out of scope; corridor unchanged. |

## 1. Definitions / conventions

At `s`, `K_x(y)=p_yW_xy/m`, `q(x,y)=p_xK_x(y)`. Sequential conditional
`q_i(·)=Pr_q(Y_i|X=x,Y_<i)` has `C_i=Σq_i²`; `M_i(π)=E_q[C_{i+1}C_{i+2}C_{i+3}|π]`
for prefix length i≤n−3 (exact enumeration of next 3 symbols under q);
`ρ³=exp(−3Λ ln(1/s)−3c)`, `c=.02708374` chosen to saturate H n3 u1
(`M0=.5878471828`, `e^{−target−3c}=.5878471775`, ratio 1+9e−9 rounding).
All rows in `outputs/prefix_multipliers.json`, script `01_prefix_multipliers.py`.
Prefix distribution: exact tree over positive q paths; records weighted mean,
min/max, weighted quantiles, count/probability mass of prefixes with ratio>1.

## 2. M_i and V=1 ratio at c=.02708374

| candidate | n,s | i | weighted mean M_i | min | max | max M_i/ρ³ | prefixes ratio>1 (count, prob mass) |
|---|---:|---:|---:|---:|---:|---:|---|
| **H** | 3,u1 | 1 | .587847 | .587847 | .587847 | 1.000000009* | 0 genuine |
| p1³ | 3,u1 | 1 | .357514 | .048494 | 1.000000 | **1.640224** | 7, .1591 |
| p1⊗p2 | 3,u1 | 1 | .438262 | .084461 | .868401 | **1.358701** | 4, .1018 |
| uniform n3 | 3,u1 | 1 | .047830 | .047830 | .047830 | .131395 | 0 |
| S62 | 3,.6 | 1 | .612103 | .227964 | 1.000000 | **1.403641** | 8, .2141 |
| S65-original | 3,.6 | 1 | .594520 | .189272 | 1.000000 | **1.418697** | 10, .2598 |
| p* | 3,.6 | 1 | .652551 | .122869 | 1.000000 | **1.322986** | 13, .3617 |
| Hdef | 3,.6 | 1 | .533161 | .533161 | .533161 | .918173 | 0 |
| p1⁴ | 4,u1 | 1 | .357514 | .048494 | 1.000000 | 1.640224 | 35, .1591 |
| p1⁴ | 4,u1 | 2 | .357514 | .048494 | 1.000000 | 1.640224 | 77, .1591 |
| p2² | 4,u1 | 1 | .456778 | .086153 | .825690 | 1.261743 | 28, .1770 |
| p2² | 4,u1 | 2 | .525286 | .115805 | .868401 | 1.327009 | 140, .2297 |
| S20² | 4,.6 | 1 | .562003 | .140867 | .954215 | 1.302272 | 32, .2256 |
| S20² | 4,.6 | 2 | .616262 | .196556 | .954215 | 1.302272 | 136, .2570 |
| H×H | 6,u1 | 1–4 | .587847 | .587847 | .587847 | 1.000000009* | 0 genuine |
| p1⁶ | 6,u1 | 1–4 | .357514 | .048494 | 1.000000 | 1.640224 | 875 per level, .1591 |

*H ratio 1+8.9e−9 is only c truncated at 8 decimals; exact H is equality.
For c=0 the threshold is larger by e^{3c}=1.08485, so p1-family max ratio
≈1.512 still >1; V=1 fails at z=c=0 too. Hdef and uniform pass V=1; H/H×H sit
at equality. `R_rep=E[Z]`/`C_full` remain positive because weighted means are
below threshold even where some prefixes exceed (e.g. p1³ mean .3575 vs
ρ³=.60967, R_rep=.615000).

## 3. Candidate potentials

* **V=1:** fails as above (max ratio 1.640).
* **Csuf(π)=conditional full-row collision of remaining suffix**
  (`Σ_suffix K_x(suffix|π)²`): does not dominate M_i. `max M_i/Csuf` values:
  H/Hdef/p1³ 1.0; p1⊗p2 1.126; S62 1.267; S65-orig 1.433; p* 1.404;
  p1⁴ 2.742; p2² 2.217/1.849; S20² 2.082/1.712; uniform 0? (M/Csuf finite).
  Since ρ³<1, `M≤ρ³ Csuf` fails wherever M/Csuf>1.
* **V=expected remaining product** `E[∏_{j>i}C_j|π]`: by tower identity the
  Bellman equation holds with **ρ=1** (not a contraction); `V` equals M_i when
  the window reaches the end, so `M/V=1` there; for earlier windows can exceed
  (e.g. p1⁴ i=1 max M/Vprod 2.742). No strict `ρ<1` potential found.
* No Bellman LP/SOS fit was performed; **V=1 failure means a nontrivial V or
  different multiplier is required**. No positive-probability periodic cycle
  with product > threshold found: H×H repeated blocks have every M_i exactly
  equal to ρ³ (ratio 1); H has M=ρ³; other candidates' high prefixes are
  isolated (finite DAG, no cycles). p1^m q rows factor across coordinates and
  no cycle exceeds; average R_rep remains positive.

## 4. Path-probability multipliers Q3 (for C_full route)

For `C_full=E_q[∏_j q_j(Y_j)]`, the analogous three-step multiplier is
`Q3_i(π)=E_q[∏_{j=1}^3 q_{i+j}(Y_{i+j})|π]=Σ_{next3}(∏ q_j)²` (truncated
suffix collision). Values differ from M_i for non-product points:
| candidate | mean Q3 | max Q3 | max Q3/ρ³ | count>1, prob |
|---|---:|---:|---:|---|
| H | .587847 | .587847 | 1.000000009* | 0 |
| p1³ | .357514 | 1.000000 | 1.640224 | 7, .1591 (=M) |
| p1⊗p2 | .435050 | .866325 | 1.355452 | 4, .1018 |
| S62 | .606901 | 1.000000 | 1.403641 | 9, .2386 |
| S65-orig | .589800 | 1.000000 | 1.418697 | 10, .2598 |
| p* | .645979 | 1.000000 | 1.322986 | 13, .3617 |
| p2² | .453430 | .823716 | 1.258726 | 32, .1942 |
| S20² | .558340 | .953966 | 1.301932 | 32, .2256 |
| Hdef | .533161 | .533161 | .918173 | 0 |

Thus the path-probability route has the same V=1 failure pattern; no
negative/cycle counterexample;  H/H×H saturate exactly. (Q3 weighted mean
equals E over full path product when n=3; for n>3 truncated3.)

## 5. Status / missing lemma

V=1 contraction is **false** at tested minimizers (max ratio 1.640), including
s=.6 candidates S62/S65/p*. A Bellman potential `V` or different multiplier is
needed; `Csuf` and `E remaining product` do not give a strict contraction;
H/H×H achieve exact equality with `c=.02708374`, so any strict improvement must
handle these boundary/deterministic-row points. No positive-probability cycle
or negative `R_full/R_J/R2/Rphi` found; R_full remains a valid bound on H−L.
No uniform proof and no counterexample to true weak floors; no unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 6. Artifacts

* `scripts/01_prefix_multipliers.py` → `outputs/prefix_multipliers.json`, `.log`
Read-only inputs: phase-0/5/6 outputs, phase-6 product arrays, phase-16/17
tables, prior briefs. Only this member dir written; no pycache; no git.
