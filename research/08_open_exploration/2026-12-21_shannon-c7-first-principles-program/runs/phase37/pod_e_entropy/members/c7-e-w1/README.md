# c7-e-w1 — Phase 37: exact 2-crystal convex-mixture evaluator and pair scans

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 37 (`task-179`) |
| Target | Exact mixture evaluator for convex mixtures of n9 hitting crystals; verify endpoints n9best/n9Rphimin and m/Z formula; dense grid + 1D optimize 2-way mixtures for R2/Rphi; seek below minima or ≤0 |
| Status | **Exact class-reduced evaluator implemented/verified.** Three n9 crystals (n9best, n9Rphimin, n9localRphi) pairwise; all pairs rank5, `mult=2401`, only **97 support classes** each. Endpoints reproduce known values exactly: n9best `R2=.0062907587671,Rphi=.516431574789`; n9Rphimin `R2=.261451487651,Rphi=.429682791149`; n9localRphi `R2=.136762120178,Rphi=.464076115061`. **No pair mixture lowers either minimum**: for each pair grid minimum is at an endpoint, interiors much higher. Dense 21-point scan n9best↔n9Rphimin: R2 range `.006290759–.954053671`, Rphi `.429682791–1.256931243`; no negative. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase36.md](README_phase36.md), [README_phase35.md](README_phase35.md).
Natural logs; `H_j=K_j⊥`, `|H_j|=7^6=117649=N`; `p=Σ_jλ_j uniform(H_j)`;
`D9={0,±1}^9` size19683; `W_d=u1^wt`.

---

## 0. Outcome in one screen

1. **Exact mixture evaluator** (`scripts/mixture_n9.py`):
   `p= (1−t)u_{H1}+t u_{H2}`, `u_H=1/N on H`.
   For a cell `x`, let `T=(K1x,K2x)∈F7^6`; conditional row over offsets
   `d∈D9` has unnormalized weights
   ```
   w_d = W_d [λ1 1(K1d=−T1)+λ2 1(K2d=−T2)] ,
   ```
   `Z_T=Σ_d w_d = Z0 = N θ^{-9} = 2.41597735261586` (constant; verified by
   endpoints/Ea/Cfull). Trie DP per class T gives conditional C, H, φ(C);
   x support requires `T1=0 or T2=0`; class multiplicity
   `mult=7^{9−rank(K1,K2)}`. `m=p^TWp=θ^{-9}` constant (each crystal is a
   face point with `Wp_j=θ^{-9}1`; `m=ΣijλiλjW_ij/N²` verifies).
   Global `R2=Σ_T w_T E_T[−ln C]−target`, `Rphi=Σ_T w_T E_Tφ(C)−target`,
   `target=E[a]ln1/u`, `E[a]=Σ_T w_T E_T[wt(d)]`, `Cfull=Σ_T w_T C_T`,
   etc. Endpoints `t=0,1` reproduce the single-crystal D-trie values.
2. **Crystal set:** n9best RREF `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]`;
   n9Rphimin `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`;
   n9localRphi (Phase35 hillclimb final) `[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]`.
   All pairs have row-span rank5, `mult=2401`, **97 support classes**
   each (49 with T1=0 +49 with T2=0 −1 overlap), so the evaluator is fast:
   class build `.06–.08 s`; one λ evaluation `.15–.24 s`.
3. **Endpoint verification (exact from mixture evaluator):**

   | crystal | R2 | Rphi | R_J | R_full | E[a] | C_full |
   |---|---:|---:|---:|---:|---:|---:|
   | n9best | **.0062907587671** | .516431574789 | −.0208225701 | .003175785 | 2.801243956 | .191527553 |
   | n9Rphimin | .261451487651 | **.429682791149** | .202629573 | −.047144443 | 2.901287858 | .189889019 |
   | n9localRphi | .136762120178 | .464076115061 | .086256899 | −.029818900 | 2.870476484 | .190044436 |

   All endpoint `H−L=.882103906111`; `Z0` constant; matches Phase31/34/35.
4. **Pair scans** (`outputs/mixture_n9.json`):
   - **(n9best, n9Rphimin), 21-point dense grid t=0,.05,...,1:**
     R2 range `.006290758767` (t=0) to `.954053671` (interior max); min at
     **t=0 endpoint**.
     Rphi range `.429682791149` (t=1) to `1.256931243`; min at **t=1 endpoint**.
     Mid t=.5: R2 `.939978156`, Rphi `1.256519526`; no negative.
     Scalar bounded 1D optimizer got stuck near t≈7e−5 (R2 `.006499326`,
     Rphi `.516886674`), both above true endpoint minima—the curve is
     non-unimodal (huge interior bump); grid/endpoint comparison is used,
     not the local scalar result.
   - **(n9best, n9localRphi), 11-point grid:** R2 min at t=0
     `.006290758767`, Rphi min at t=1 `.464076115061`; R2 range
     `.006290759–.892412265`, Rphi `.464076115–1.228821174`; interiors >.
   - **(n9Rphimin, n9localRphi), 11-point grid:** R2 min at t=1
     `.136762120178`, Rphi min at t=0 `.429682791149`; R2 range
     `.136762120–1.006450260`, Rphi `.429682791–1.273856527`.
   **All three pairs:** minimum R2/Rphi occurs at an endpoint; **no 2-way
   mixture below global n9 minima `.006290758767/.429682791149` and no
   negative values**.
5. **Coverage/cost:** 3 crystals, 3 unordered pairs (43 grid evaluations
   total: 21+11+11 plus endpoints), 1D bounded searches for primary pair;
   build `.06–.08 s`/pair, eval `.15–.24 s`, total wall `21.28 s` for full
   script including duplicate endpoints/optimizer calls. Exact class
   reduction, no Monte Carlo. M≥3 general mixtures not evaluated under this
   pair-class method in w1 (class count grows); broad w2/w4 mixture searches
   separate. No R2/Rphi≤0; no proof; no unconditional Theta claim.

---

## 1. Formulas / exact reduction

For each class T in image of `x→(K1x,K2x)` (image basis rank R; each T has
`7^{9−R}` preimages x), support class if T1=0 or T2=0; probability weight of
x class under q = `mult/N·(λ1 1_{T1=0}+λ2 1_{T2=0})`. Conditional d weights
as above; trie over d in union of cosets `D9∩(K1d=−T1)` and `(K2d=−T2)`.
`Z_T=Z0=Nθ^{-9}` constant (Poisson/face identity). Global EC/EL/EH/Ephi/
Cfull accumulated weighted; `R_J=Σ−ln(EC_global)−target`,
`R2=ΣEL_global−target`, `Rphi=ΣEP_global−target`,
`Rfull=−ln Cfull_global−target`, `H−L=ΣEH_global−target=.882103906111`.
Endpoint t=0 reduces to classes with T1=0 and weights only by1[0], exactly
uniform-H trie; verified.

---

## 2. Status / missing

**Verified:** exact mixture class evaluator; endpoints of three crystals;
all pair scans; no pair lower, no negative; timing.

**Open:** M≥3 general mixtures (full simplex) not evaluated here; w2/w4 have
broader crystal sets/pair scans; no drop below n9 minima found; no all-n
proof; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase37/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/mixture_n9.py
```
New script `scripts/mixture_n9.py` -> `outputs/mixture_n9.json`. Uses copied
`phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git; writes
only this member directory.

---

## 4. Handoff to lead

- Exact 2-crystal mixture evaluator done via combined-syndrome classes:
  all pairs rank5, mult2401, 97 classes; class build `.06–.08 s`, λ eval
  `.15–.24 s`.
- Endpoints exact: n9best R2 `.0062907587671`/Rphi `.516431574789`; n9Rphimin
  `.261451487651/.429682791149`; n9localRphi `.136762120178/.464076115061`.
- Pair grids: all minima at endpoints; no drop below `.006290758767` or
  `.429682791149`, no negative. Primary 21-point scan ranges R2
  `.006290759–.954053671`, Rphi `.429682791–1.256931243`; mid `.939978/1.25652`.
  Scalar 1D optimizer caught local near-endpoint bump; not used for minima.
- M≥3/global mixture search not in w1; no proof; no unconditional Theta claim.
