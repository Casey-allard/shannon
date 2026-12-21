# c7-e-w1 — Phase 19: exact prefix-tree three-step Bellman multiplier test

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 19 (`task-126`) |
| Target | Exact prefix tree; `M(u)=E[∏_{j=1}^k C_{i+j}|u]/D`, `D=exp(−kΛln(1/s)−k c)`, `c≈.02708374` (H margin/3); path analogue `N(u)=E[∏q_{i+j}(Y_{i+j})|u]/D`; all prefixes, prefix weights, occurrences >1 |
| Status | **`V=1` works only where max M≤1: H u1 and H×H n6 saturate at exactly 1; Hdef (.918), uniform n3 (.131) also pass. All other candidates have prefixes with M>1 (max up to 1.64 at p1³/p1⁴, 1.419 S65, 1.404 S62, 1.323 p*, 1.305 p1²⊗p2, 1.152 p2). No negative prefix multiplier / no cycle counterexample; weighted mean `E M/D≤1` everywhere.** Uniform contraction with arbitrary V still needs a valid potential; no proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase18.md](README_phase18.md),
[README_phase17.md](README_phase17.md), [README_phase16.md](README_phase16.md).
Natural logs. `q_i` sequential conditionals, `C_i=Σq_i²`; for n≥3 `k=3`,
`maxd=n−3`; chosen `c=0.0812512110886527/3=0.02708373702955` (H R_full/3; the
brief's rounded `.02708374` gives H ratio `1.000000009` only by rounding).
For n=1,2 we use `k=min(3,n)` (1/2-step analogue) and `maxd=0`; n4 products use
three-step windows at depths i=0,1.

---

## 0. Outcome in one screen

1. **Exact prefix tree implemented** (`scripts/prefix_bellman.py`): for each
   `x` in support, enumerate compatible `y` under `K_x`; conditional `q_i` at
   prefix `(x,y_1..y_i)` from grouped row weights; prefix weight under q is
   `p_x·den(prefix)`. Recursion computes exactly
   ```
   M(u)=E[C_{i+1}...C_{i+k}|u],   N(u)=E[q_{i+1}(Y_{i+1})...q_{i+k}(Y_{i+k})|u],
   ```
   and ratios `M(u)/D`, `N(u)/D`, with `D=exp(−kΛln(1/s)−k c)`.
   Note `M` and `N` are **not equal** for k≥2 in general (M uses `C` at the
   root/prefix, N uses the actual path probability `q`); both agree at k=1.
2. **`V=1` contractions:**
   - **H u1 n3:** all 49 prefixes have `M=N=1.000000` (exact saturation): D
     `.587847182779 = C1`, C=[.587847,1,1]. `R_full=R_J=.0812512111`.
   - **H×H n6:** all 24,010 positive prefixes at depths i=0,1,2,3 have
     `M=N=1.000000`; D=.587847182779; saturation; `R_full=.16250242=2H`.
   - **H s=.6:** all 49 prefixes `M=N=.918173<1`; no prefix >1.
   - **uniform n3:** all 343 prefixes `M=N=.131395<1`; no prefix >1.
   - **All other candidates have some prefixes >1** (see table), so **V=1 is
     not a uniform contraction**; a state-dependent potential V (or larger c)
     is needed. No negative multiplier anywhere.
3. **Max ratios and counts** (exact all positive-probability prefixes at
   allowed depths; weight = q-prefix probability):

   | candidate | n | k | prefixes | max M | max N | mean M (weighted) | count M>1 | weight M>1 | weight N>1 |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | **H u1** | 3 | 3 | 49 | **1.000000** | 1.000000 | 1.000000 | 0 | 0 | 0 |
   | **H×H n6** | 6 | 3 | 24010 | **1.000000** | 1.000000 | 1.000000 | 0 | 0 | 0 |
   | H s=.6 | 3 | 3 | 49 | .918173 | .918173 | .918173 | 0 | 0 | 0 |
   | uniform n3 | 3 | 3 | 343 | .131395 | .131395 | .131395 | 0 | 0 | 0 |
   | p1 | 1 | 1 | 5 | **1.179327** | 1.179327 | .837013 | 1 | .301417 | .301417 |
   | p1² | 2 | 2 | 25 | **1.390813** | 1.390813 | .700590 | 1 | .090852 | .090852 |
   | p2 | 2 | 2 | 21 | 1.152098 | 1.149343 | .819230 | 4 | .337719 | .337719 |
   | p1³ | 3 | 3 | 125 | **1.640224** | 1.640224 | .586403 | 7 | .159147 | .159147 |
   | p1⊗p2 | 3 | 3 | 105 | 1.358701 | 1.355452 | .685706 | 4 | .101794 | .101794 |
   | S62 | 3 | 3 | 62 | 1.403641 | 1.403641 | .859173 | 8 | .214142 | .238558 |
   | S65 | 3 | 3 | 65 | 1.418697 | 1.418697 | .843443 | 10 | .259819 | .259819 |
   | p* | 3 | 3 | 87 | 1.322986 | 1.322986 | .863316 | 13 | .361696 | .361696 |
   | n2 S20 s=.6 | 2 | 2 | 20 | 1.174041 | 1.173734 | .861070 | 4 | .364285 | .364285 |
   | p1⁴ | 4 | 3 | 2000 | **1.640224** | 1.640224 | .586403 | 112 | .318295 | .318295 |
   | p2² | 4 | 3 | 1554 | 1.327009 | 1.323836 | .750350 | 168 | .406741 | .423960 |
   | p1²⊗p2 | 4 | 3 | 1680 | 1.505307 | 1.505307 | .641882 | 70 | .249546 | .249546 |

   `mean M (weighted)` = `Σ weight·M / Σ weight`; all ≤1 (H exact 1), as
   expected from `M=1` weighted mean `=E∏C/D = exp(−R_rep?)≤1`; pointwise
   max can exceed1 due to x/prefix variation.
4. **Which prefixes exceed / weights (top examples):**
   - **p1 n1 (k=1):** only x=5 (the atom with p=.301417, C(x)=1) has ratio
     `1/.847941=1.179327`; all other x≤.805. Weight `.301417` (q prefix p_x).
   - **p1³ n3:** 7 prefixes >1; top x=285 (all-`5` atom, weight `p_x=.027384`)
     has `M=1`; ratio `1/.609673=1.640224`. (p1⁴ top x=285 with prefix [0]/[1]
     etc, weight .005308/.001311, same product M=1.)
   - **p2 n2 (k=2):** 4 prefixes >1; top x=18,22 weight `.084430`, `M=.868401`,
     `N=.866325`, ratio `1.152098/1.149343`; other x 31 etc.
   - **S62:** 8 prefixes >1; top x=34 weight `.028736` `M=1` ratio1.403641;
     next x=142 weight .028229 ratio1.354945; weight M>1 `.214142`.
   - **S65:** 10 prefixes >1; top x=34,142 weight `.028765` M=1 ratio1.418697;
     weight >1 `.259819`.
   - **p*:** 13 prefixes >1; top x=100 weight `.028438` M=1 ratio1.322986;
     next x=49,113 weight .027771 ratio1.262414; weight >1 `.361696`.
   - **S20 n2:** 4 prefixes >1; x=34,23 weight `.091071` M=.954215, ratio
     1.174041 (N ratio1.173734).
   - **p1²⊗p2 n4:** 70 prefixes >1; top x=1978 weight `.007671` M=.950817
     ratio1.505307.
   - **p2² n4:** 168 prefixes >1; top x=1194 weight .000324, x=361 weight
     .001312, M=.868401, ratio1.327009 (N1.323836).
   - **H/H×H:** all prefixes ratio exactly1; no >1.
5. **Path-probability analogue N:** max N equals max M at H,Hdef,uniform,p1
   powers,p1⊗p2? (p1⊗p2 maxN1.35545<1.35870), S62/S65/p* same max, p2 slightly
   lower (1.14934<1.15210), S20 1.17373<1.17404, p2²1.32384<1.32701. Counts
   can differ slightly (S62 M count8,N9; p2² M168,N172) but all top prefixes
   same; no negative. H/H×H both saturate exactly. The gap between `E Z` and
   `C_full` (Phase 16) is reflected here: N is the path-probability product
   expectation, M the collision-product expectation; they differ at p2/S62/
   p* etc but both positive and no cycle violation found.
6. **Potential V / Bellman:** `V≡1` only works on H,H×H,Hdef,uniform; other
   candidates need state-dependent V (e.g. absorbing x-dependent ratio at
   prefix x). With arbitrary nonnegative V the finite DAG constraint is
   trivially feasible by choosing V(u) large/backward; the meaningful
   normalization (e.g. V≥1, V(root)=1, bounded V) and ρ are not fixed in the
   brief. No uniform potential/contraction proof obtained; no positive-
   probability cycle with product ≥threshold found (DAG is acyclic; max prefix
   ratios >1 are single-prefix deviations, not cycles).

---

## 1. Relation to R_full / R_rep

- `M(u)` three-step collision product has weighted mean over root prefixes
  `E_q[∏_{j=1}^3 C_j]/D = exp(−R_rep_block)` (R_rep route); for full n3,
  `weighted mean M = E[Z]/D = exp(−R_rep−target−3c? check)`. At H weighted
  mean=1 exactly; at other candidates `E M<D` (weighted mean ratio<1), even
  though pointwise max>1.
- `N(u)` uses path probabilities `q_j(Y_j)`; its full-path product expectation
  is `C_full` (R_full route). `N` and `M` agree at H/H×H/uniform/p1 powers
  (where C_i deterministic/path structure symmetric) and differ slightly at
  p2,S62,S65,p*,p1⊗p2 (see table); this reproduces the Phase-16
  `E[Z]` vs `C_full` non-identity in the prefix-multiplier language.
- **Status:** `M≤1` everywhere (so `V=1` suffices) holds only for
  H/H×H/Hdef/uniform; for all other candidates some prefixes exceed1.
  No negative prefix ratio; no path/cycle violating R_full found. `V=1` failure
  is not a falsification of R_full; it means the contraction proof needs a
  nonconstant potential or larger c. `R_full` itself remains positive at all
  tested candidates.

---

## 2. Reproduction

From `runs/phase19/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-19 script:
- `prefix_bellman.py` -> `outputs/prefix_bellman.json`
Copied Phase-0..18 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 3. Handoff to lead

- Exact prefix tree + M/N computed for H,Hdef,p1,p1²,p2,p1³,p1⊗p2,uniform
  n3,S62,S65,p*,S20,p1⁴,p2²,p1²⊗p2,H×H n6 (all positive-probability prefixes
  at allowed depths). `V=1` holds only H (all 49 ratio1), H×H (24010 ratio1),
  Hdef (.918), uniform n3 (.131). Every other candidate has M>1 at some
  prefixes; max p1³/p1⁴1.6402, S651.4187,S621.4036,p*1.3230,S201.1740,
  p2 1.1521,p1 1.1793. No negative, no cycle counterexample.
- Top exceed prefixes/weights in JSON/README; e.g. p1 x=5 weight .3014;
  p1³ x=285 weight .02738; S62 x=34 weight .02874; S65 x=34,142 weight
  .02877; p* x=100 weight .02844; S20 x=34,23 weight .09107.
- Path analogue N differs slightly from M except special points; reproduces
  E[Z] vs C_full distinction. H/H×H saturate; all positive.
- Missing: uniform V/potential or contraction proof, and exact normalization
  of V/ρ; no unconditional Theta claim.
