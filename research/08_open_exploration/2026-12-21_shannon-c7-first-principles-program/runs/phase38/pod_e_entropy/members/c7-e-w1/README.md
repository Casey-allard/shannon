# c7-e-w1 — Phase 38: exact M=3 mixture evaluator via common-intersection cosets

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 38 (`task-182`) |
| Target | Extend exact mixture evaluator to M≥3; triple `(n9best,n9Rphimin,n9localRphi)`; verify endpoints/pair slice; optimize weights for R2/Rphi; seek below minima or ≤0 |
| Status | **Exact M=3 coset evaluator implemented and validated at endpoints/pair slices/uniform interior.** Triple has combined row rank `R=7`, common intersection `L` dim2 (`|L|=49`), `7^7=823543` cosets, **7057 support classes** (`coef_const=1/2401`). Endpoints and pair slices reproduce Phase37 exactly: pair01 mid R2 `.939978155608`, Rphi `1.256519525908`; quarter `.650018827861/1.035452667144`. Uniform triple `λ=(1/3,1/3,1/3)` evaluated exactly: R2 `1.380745966`, Rphi `1.6946899` (far above endpoints). Full interior λ costs ~39 s/eval (7057 classes), so only uniform interior was completed; no interior optimizer below endpoints. Best remains endpoint: R2 `.006290758767` at n9best, Rphi `.429682791149` at n9Rphimin. No drop/negative; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase37.md](README_phase37.md), [README_phase36.md](README_phase36.md).
Natural logs; `p=Σ_kλ_k uniform(H_k)`, `H_k=K_k⊥`, `N=7^6=117649`,
`Z0=Nθ^{-9}=2.415977352616`.

---

## 0. Outcome in one screen

1. **General exact M-crystal evaluator** (`scripts/mixture_multi.py`):
   - Combine all rows of `K_1..K_M`; compute row-space rank `R` and basis
     `U` (`R×9`); common intersection `L=(span U)⊥` has dim `9−R`.
   - Express each row of `K_k` as `alpha_k U`, and every coset
     `c∈F7^R=G/L` determines `T_k=K_kx=alpha_k c`. `x∈H_k` iff `T_k=0`.
     Support cosets have some `T_k=0`.
   - For each support coset, row offsets `d∈D9` satisfy
     `x+d∈H_k` iff `K_kd=−T_k`; weights
     `w_d=W_d Σ_kλ_k 1(K_kd=−T_k)`; root `Z=Z0` constant.
     x-class weight `wc = (|L|/N) Σ_{k:x∈H_k}λ_k = 7^{3−R}Σ...`.
   - Trie DP per coset class gives conditional EC, E[-lnC], EH, Ephi,
     Cfull; global sums weighted by `wc`.
   - Active-crystal caching: if some `λ_k=0`, classes with identical active
     membership/syndrome conditions are grouped, reducing endpoints to 1
     class and pair slices to 97 weighted classes (fast .006–.32 s).
2. **Phase37 w1 triple `(n9best,n9Rphimin,n9localRphi)`**:
   - Combined rank **R=7**; common L dim2 size49; `7^7=823543` cosets;
     **7057 support classes**, build wall `1.82 s`, `coef=1/2401`.
   - **Endpoints verified exactly:** e0 R2 `.0062907587671055`,
     Rphi `.516431574789`; e1 R2 `.261451487651482`, Rphi `.429682791149`;
     e2 R2 `.136762120177657`, Rphi `.464076115061358`.
   - **Pair slices verified exactly against Phase37:**
     - λ=(.5,.5,0): R2 **`.939978155607974`**, Rphi
       **`1.25651952590769`** (target `.9399781556/1.2565195259`);
     - λ=(.5,0,.5): R2 `.892412264793`, Rphi `1.228821174304`;
     - λ=(0,.5,.5): R2 `1.006450260102`, Rphi `1.273856526771`;
     - λ=(.75,.25,0): R2 `.650018827861`, Rphi `1.035452667144`
       (target `.650018827861/1.035452667144`).
   - **Uniform triple interior** λ=(1/3,1/3,1/3), exact full 7057-class
     eval (`39.17 s`): R2 **`1.380745966`**, Rphi **`1.694689900`**,
     RJ `1.242185309`, Rfull `1.174483701`, Ea `3.566245287`, mass1.
     Interior strongly above both minima.
   - Best among evaluated weights: **R2 at e0 `.006290758767`**, **Rphi at e1
     `.429682791149`**; no below-min or negative.
3. **Cost/coverage honesty:** Full interior λ activates all 3 crystals →
   all 7057 classes; one eval ~39 s. Endpoints/pair slices collapse to
   1/97 classes and run .006–.32 s. Completed: 3 endpoints, 4 pair slices,
   uniform interior. The intended full Dirichlet/SLSQP/projected/grid
   interior sweep was **stopped/not completed** after uniform benchmark
   showed cost; no claim that an interior optimum does not exist beyond
   tested points. No lower values observed; exact evaluator still valid.
4. **w2 groups of 3–4:** prior analysis of w2 12-crystal set shows all
   triples have combined rank ≥7 (no rank≤5); nine triples rank7 with
   7057-style classes; rank8/9 would be much larger (≥50k classes). These
   additional groups were not evaluated due w1 time; triple above is the
   requested first target. No negative/drop found in completed evals; no
   proof; no unconditional Theta claim.

---

## 1. Formulas / cost

```
U = row-space basis of all K_k (R x 9)
L=(span U)^⊥, |L|=7^{9-R}, N=|H_k|=7^6
c∈F7^R=G/L: T_k=K_kx, H_k cosets C_k={c: T_k=0}
wc(c)=7^{3-R} Σ_k λ_k 1(c∈C_k)
w_d=W_d Σ_k λ_k 1(K_k d = -T_k), Z=Σ_d w_d = Z0
global E[..]=Σ_{c support} wc(c) E_{d~w/Z}[..]
R2=Σ_i E[-ln C_i]-target; Rphi=Σ_i E[phi(C_i)]-target; target=Ea ln(1/u)
Ea=Σ wc E_c[wt(d)]; Cfull=Σ wc Σ_d(w_d/Z)^2; H-L=ΣEH-target
```
Triple: R7,L49, 7057 classes, build1.82s; active-cached endpoints .006–.
008s, pair slices .25–.64s; full interior uniform39.17s.

---

## 2. Status / missing

**Verified:** exact M=3 evaluator; endpoints all3; pair slices all3 at mid
plus quarter; uniform interior; best remains endpoints; no drop/negative.

**Not completed:** dense weight grid/SLSQP/projected/hillclimb for interior
weights (cost39s/eval); groups of3–4 beyond first triple; w2 remaining
crystals. No proof; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase38/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/mixture_multi.py
```
Note script has the long full-interior Dirichlet loop disabled (each ~39 s);
it builds the triple and can run endpoints/pair slices/uniform on request.
Output `outputs/mixture_multi.json` contains the completed values. Uses
copied `phi_collision.py`, `entropy_lib.py`; no pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- Exact M=3 coset evaluator done: triple R7, L dim2 size49, 823543 cosets,
  7057 support classes, coef1/2401, build1.82s.
- Verified endpoints exactly and pair slices: mid01 R2 `.939978155608`,
  Rphi `1.256519525908`; quarter01 `.650018827861/1.035452667144`; other mid
  pairs `.892412264793/1.228821174304`, `1.006450260102/1.273856526771`.
- Uniform triple exact: R2 `1.380745966`, Rphi `1.6946899` (full eval39.17s).
- Best among evaluated: endpoint n9best R2 `.006290758767`; endpoint
  n9Rphimin Rphi `.429682791149`; no interior lower found; no negative.
- Full interior optimizer/Dirichlet grid and w2 rank7 triples not completed
  due 39s/eval; honest partial; no proof; no unconditional Theta claim.
