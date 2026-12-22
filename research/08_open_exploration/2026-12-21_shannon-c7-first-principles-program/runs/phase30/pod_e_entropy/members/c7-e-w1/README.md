# c7-e-w1 — Phase 30: meet-in-the-middle n=15 D-trie and direct-sum verification

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 30 (`task-158`) |
| Target | Efficient n15 D-trie (`3^15=14,348,907` filter by5 constraints; vectorized/meet-in-middle) for `D=K⊥∩{0,±1}^15`, `W_d=u1^wt/Z`; trie DP; verify n6/n9/n12 and n15 direct sums; report D sizes/timing/R2/Rphi/RJ/Rfull/H−L |
| Status | **Meet-in-the-middle evaluator implemented and verified.** Split 7+8 coordinates: only `3^7+3^8=2187+6561=8748` half-offsets matched by 5 mod-7 syndromes (vs `3^15=14.35M`); D-filter `.012–.014 s`, total `.058–.063 s` per n15 candidate. Four n15 direct sums verified tensor-additive: K6⊕n9shear `R2=.196544231793,Rphi=.845251625348`; K*⊕n9shear `R2=.037037866742,Rphi=.844626153262`; K6⊕K6⊕L3 `R2=.461758157141,Rphi=.810130764072`; K*⊕K*⊕L3 `R2=.142745427039,Rphi=.808879819899`; `H−L=1.470173176852=10ln7−15lnθ`. All R2/Rphi positive; no R2/Rphi≤0; no general indecomposable 5D search in w1 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase29.md](README_phase29.md), [README_phase28.md](README_phase28.md).
Natural logs; `u=u1`, `θ=θ(u1)`; `p=uniform K⊥`,
`|K⊥|=7^{15−5}=7^{10}=282,475,249`; `D=K⊥∩{0,±1}^15`, `W_d=u^{wt(d)}`,
`Z=Σ_D W_d`; `K_x(x+d)=W_d/Z`, `m=Z/7^{10}`.

---

## 0. Outcome in one screen

1. **Meet-in-the-middle D enumeration.** Write `d=(d_L,d_R)` with
   `d_L∈{0,±1}^7`, `d_R∈{0,±1}^8`; enumerate `3^7=2187` and `3^8=6561`
   signed halves, compute their 5-dimensional mod-7 syndromes
   `K_L d_L`, `K_R d_R`, bucket right halves by syndrome, match
   `s_L+s_R=0`. No `3^15=14,348,907` array is built. For direct sums D is
   small product `|D_1|·|D_2|`; a generic 5D plane expects `|D|≈3^15/7^5≈854`,
   still trivial for the trie.
2. **Trie DP** over D with leaf weights `W_d/Z` computes at every prefix:
   `p_z=Σ_{d|prefix,z}W_d/Σ_{d|prefix}W_d`, `C_i=Σ_zp_z²`,
   `H_i=−Σ_zp_zlnp_z`, `φ_i=φ(C_i)`, prefix mass=den/Z;
   accumulate `EC_i=Σmass·C_i`, `EL_i=Σmass·(−lnC_i)`,
   `EH_i=Σmass·H_i`, `Ephi_i=Σmass·φ_i`.
   `E[a]=Σ(W/Z)wt`, `target=E[a]ln(1/u)`, `C_full=Σ(W/Z)²`;
   `R_J=Σ−lnEC−target`, `R2=ΣEL−target`, `R_phi=ΣEphi−target`,
   `R_full=−lnC_full−target`, `H−L=ΣEH−target=(15−5)ln7−15lnθ`.
3. **Baselines reproduced** by the same evaluator: n6 K/K*, n3 L3,
   n9 shear, n12 K*⊕K* (`R2=.061494216,Rphi=.656389157,Rfull=.096342222`),
   matching Phases 27–29 lead/synthesis values.
4. **n15 direct sums verified** (`outputs/trie15.json`; components
   K6, K*, L3, n9shear):

   | n15 candidate | dimK | `|D|` | E[a] | `R_J` | `R2` | `R_phi` | `R_full` | `H−L` |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | K6⊕n9shear | 5 | 507 | 4.813531145 | .084826197 | **.196544232** | **.845251625** | −.062171216 | 1.470173177 |
   | K*⊕n9shear | 5 | 429 | 4.571635513 | −.041220690 | **.037037867** | **.844626153** | .051346896 | 1.470173177 |
   | K6⊕K6⊕L3 | 5 | 507 | 4.788822341 | .292548745 | **.461758157** | **.810130764** | −.049442791 | 1.470173177 |
   | K*⊕K*⊕L3 | 5 | 363 | 4.305031078 | .040454971 | **.142745427** | **.808879820** | .177593433 | 1.470173177 |
   | n12 K*⊕K*⊕L3 | 5 | 363 | 4.305031078 | .040454971 | .142745427 | .808879820 | .177593433 | 1.470173177 |
   | n9shear⊕K6 (order) | 5 | 507 | 4.813531145 | .084826197 | .196544232 | .845251625 | −.062171216 | 1.470173177 |

   Additivity residual max `≤1.4e−14` (all checks; mostly `≤9e−16`):
   - K6⊕n9shear: R2 `.196544231793` (=.190253473026+.006290758767),
     Rphi `.845251625348` (=.328820050559+.516431575), Rfull
     `−.062171215949`, RJ `.084826196800`.
   - K*⊕n9shear: R2 `.037037866742`, Rphi `.844626153262`, Rfull
     `.051346895947`, RJ `−.041220690059`.
   - K6⊕K6⊕L3: R2 `.461758157141` (=2×.190253473026+.081251211089), Rphi
     `.810130764072`, Rfull `−.049442790548`, RJ `.292548744887`.
   - K*⊕K*⊕L3: R2 `.142745427039` (=2×.030747107975+.081251211089), Rphi
     `.808879819899`, Rfull `.177593433246`, RJ `.040454971169`.
   All n15 candidates hit `{3,4}` (16,806 nonzero words checked each).
5. **Timing/cost:** half enumeration 2,187+6,561 offsets; syndrome matching
   and D construction `.012–.014 s` per candidate; full trie evaluation
   `.058–.063 s` per n15 candidate (pure Python/NumPy). No dense
   `|K⊥|=7^{10}` arrays allocated. For n6/n9/n12 D sizes13/39/121 etc. as
   known.
6. **Positivity:** all n15 direct sums have `R2>0` (`.037038–.461758`) and
   `R_phi>0` (`.808880–.845252`); `R_J` negative at K*⊕n9shear
   (`−.041221`); `R_full` negative at K6⊕n9shear and K6⊕K6⊕L3 while
   R_J/R2/R_phi positive. No `R2/R_phi≤0`; no general indecomposable 5D
   hitting search in this w1 deliverable; no proof; no unconditional Theta
   claim.

---

## 1. Formulas / implementation

`scripts/trie15.py`:
- `build_D_mitm(K,n)`: signed halves, mod-7 syndromes, syndrome bucket
  matching; returns `D` list of signed tuples and weights `W_d=u^wt`, `Z`.
- `trie_eval`: recursive prefix groups over D coordinates 0..n−1; accumulates
  EC, EL, EH, Ephi; computes E[a], target, C_full, R_J,R2,R_phi,R_full,H−L.
- `hits_34`: checks all `7^dimK−1` nonzero combinations (n15: 16,806).
- Verification `checks` in JSON compare every scalar (`Ea,target,RJ,R2,Rphi,
  Rfull,H−L`) against sum of component values; residuals listed.

The true gap identity matches to machine precision:
`H−L=10ln7−15lnθ=1.47017317685226`.

---

## 2. Status / missing

**Verified:** meet-in-the-middle D enumeration, trie DP, baselines, four n15
direct sums, hitting, additivity, timings, D sizes, H−L. All R2/Rphi positive
on these; R_J/R_full signs as tabulated.

**Not done here:** searching genuinely indecomposable 5D hitting K≤F7^15 /
twists / greedy column covers; no R2/Rphi≤0 counterexample. Global R2/Rphi
positivity proof open; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase30/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/trie15.py
```
New script `scripts/trie15.py` -> `outputs/trie15.json`. Uses copied
`phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git; writes
only this member directory.

---

## 4. Handoff to lead

- Meet-in-the-middle n15 D-trie works: halves 3^7+3^8=8748 matched by 5
  syndromes; D-filter `.012–.014 s`, total `.058–.063 s` per n15 candidate;
  D sizes 507/429/507/363 for the four direct sums.
- Verified n15 direct sums (R2/Rphi): K6+shear `.196544231793/.845251625348`;
  K*+shear `.037037866742/.844626153262`; K6+K6+L3
  `.461758157141/.810130764072`; K*+K*+L3
  `.142745427039/.808879819899`. Additivity residuals ≤1.4e−14; H−L
  `1.470173176852`.
- R_J negative at K*+shear `−.041220690059`; R_full negative at
  K6+shear `−.062171215949` and K6+K6+L3 `−.049442790548`; all R2/Rphi
  positive. No R2/Rphi≤0; no indecomposable 5D search in w1; no unconditional
  Theta claim.
