# c7-e-w1 — Phase 29: n=12 D-trie evaluator and direct-sum verification

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 29 (`task-155`) |
| Target | Implement n12 D-trie evaluator (`D=K⊥∩{0,±1}^12` filtered from `3^12=531441` offsets by 4 mod-7 constraints; weights `W_d=u^wt/Z`); verify n12 direct sums K6⊕K6, K*⊕K*, K6⊕K*, n9shear⊕L3 via tensor additivity; report D sizes/timings/values |
| Status | **Implemented and verified.** n12 D sizes `169,121,143,117`; D-filter times `.054–.072 s`, total `.061–.079 s` per candidate. All four direct sums reproduce tensor-additive values to `≤9e−16`: `R2=.380506946052/.061494215950/.221000581001/.087541969856`; `R_phi=.657640101119/.656389156946/.657014629032/.668922237954`; all positive. `H−L=1.176138541482=8ln7−12lnθ` for all. `R_full` negative at K6⊕K6/K6⊕K* (additive), positive at K*⊕K*/shear⊕line. No `R2/R_phi≤0` here |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase28.md](README_phase28.md), [README_phase27.md](README_phase27.md).
Natural logs. `p=uniform K⊥` (`|K⊥|=7^{12−4}=7^8`), `D=K⊥∩{0,±1}^12`,
`W_d=u^{wt(d)}`, `Z=Σ_D W_d`, row `K_x(x+d)=W_d/Z` (translation invariant),
`m=Z/|K⊥|`.

---

## 0. Outcome in one screen

1. **n12 evaluator implemented** (`scripts/trie12.py`): vectorized generation
   of all `3^12=531,441` signed offsets, filtering by four mod-7
   orthogonality constraints `k·d=0 (k∈K)`; keep D (~117–169 vectors).
   Weights `W_d=u^{wt}`; trie DP over d-prefixes computes `EC_i`,
   `E[−ln C_i]`, `EH_i`, `Ephi_i` once; `E[a]=Σ(W/Z)wt`,
   `C_full=Σ(W/Z)²`, `target=E[a]ln(1/u)`,
   `R_J=Σ−ln EC−target`, `R2=ΣE[−lnC]−target`,
   `R_phi=ΣEφ(C)−target`, `R_full=−ln C_full−target`,
   `H−L=ΣEH−target=(12−4)ln7−12lnθ`.
2. **Baselines reproduced** (D-trie): K6 n6 `R_J=.105648767,R2=.190253473,
   Rphi=.328820051,Rfull=−.065347001`; K* n6 `R_J=−.020398120,
   R2=.030747108,Rphi=.328194578,Rfull=.048171111`; L3 n3
   `R2=.081251211,Rphi=.152490663,Rfull=.081251211`; n9 shear
   `R2=.006290758767,Rphi=.516431575,Rfull=.003175785,RJ=−.020822570`,
   matching Phase-28 synthesis (Ea `2.801243956`, D=39).
3. **n12 direct sums verified** (`outputs/trie12.json`):

   | n12 candidate | dimK | `|D|` | E[a] | `R_J` | `R2` | `R_phi` | `R_full` | `H−L` |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | K6⊕K6 | 4 | 169 | 4.024574378 | .211297534 | **.380506946** | **.657640101** | −.130694002 | 1.176138541 |
   | K*⊕K* | 4 | 121 | 3.540783115 | −.040796240 | **.061494216** | **.656389157** | .096342222 | 1.176138541 |
   | K6⊕K* | 4 | 143 | 3.782678747 | .085250647 | **.221000581** | **.657014629** | −.017175890 | 1.176138541 |
   | n9shear⊕L3 | 4 | 117 | 3.565491919 | .060428641 | **.087541970** | **.668922238** | .084426996 | 1.176138541 |

   Additivity checks (parent vs sum of components; all residuals ≤`9e−16`):
   - K6⊕K6: R2 `.380506946052` (=2×.190253473026), Rphi
     `.657640101119` (=2×.328820050559), Rfull `−.130694001638`, RJ
     `.211297533798`.
   - K*⊕K*: R2 `.061494215950`, Rphi `.656389156946`, Rfull `.09634222216`,
     RJ `−.040796239919`.
   - K6⊕K*: R2 `.221000581001`, Rphi `.657014629032`, Rfull `−.017175889739`,
     RJ `.08525064694`.
   - n9shear⊕L3: R2 `.087541969856` (=.006290758767+.081251211089), Rphi
     `.668922237954` (=.516431575+.152490662954), Rfull `.084426996`,
     RJ `.060428641`.
   All four satisfy hitting `{3,4}` (2400 nonzero combos checked each).
4. **Timing/cost:** vectorized `3^12` offset generation/filter ~`0.054–0.072 s`
   (Python/NumPy); trie DP and accumulations total `0.061–0.079 s` per n12
   candidate on this machine. D sizes169/121/143/117; nodes `≤D·12`.
   No dense `|K⊥|=5,764,801` arrays were formed.
5. **Positivity:** all n12 direct sums have `R2>0` (`.06149–.38051`) and
   `R_phi>0` (`.65639–.66892`); `R_full` can be negative (K6⊕K6, K6⊕K*) while
   `R_J/R2/R_phi` stay positive (K*⊕K* has `R_J<0< R2<Rphi`). No
   `R2/R_phi≤0` found; no general indecomposable 4D hitting search in this
   w1 deliverable; no proof; no unconditional Theta claim.

---

## 1. D-trie formulas

```
D = {d in {0,±1}^n : v·d = 0 mod7 for all v in basis(K)}
W_d=u^{wt(d)}, Z=Σ_D W_d, m=Z/7^{n-dimK}
prefix probabilities over d: p_z=Σ_{d|prefix,z}W_d / Σ_{d|prefix}W_d
C_i=Σ_z p_z², H_i=-Σ_z p_z ln p_z, φ_i=φ(C_i), mass(prefix)=den/Z
EC_i += mass*C_i; EL_i += mass*(-lnC_i); EH_i += mass*H_i; Ephi_i += mass*φ_i
E[a]=Σ W_d wt(d)/Z; C_full=Σ (W_d/Z)²; target=E[a]ln(1/u)
R_J=Σ-ln EC_i-target; R2=Σ EL_i-target; R_phi=Σ Ephi_i-target
R_full=-ln C_full-target; H-L=Σ EH_i-target
```
The true gap identity holds numerically: `H−L=8ln7−12lnθ=1.17613854148181`.
Full EC/EL/EH/Ephi level arrays, nodes, Z, m, D-size, Cfull are in
`outputs/trie12.json`.

---

## 2. Status / missing

**Verified:** n12 vectorized D construction and trie DP; D sizes/timings;
n6/n3/n9 shear baseline values; n12 four direct sums and tensor additivity
for R2/Rphi/RJ/Rfull, H−L; all R2/Rphi positive; R_full/R_J signs as above.

**Not done here:** search of genuinely indecomposable 4D hitting K≤F7^12 /
shears; no R2/Rphi≤0 counterexample. Global R2/Rphi positivity proof open;
no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase29/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/trie12.py
```
New script `scripts/trie12.py` -> `outputs/trie12.json`. Uses copied
`phi_collision.py` and `entropy_lib.py`. No pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- n12 D-trie done: D sizes169(K6+K6),121(K*+K*),143(K6+K*),117(n9shear+L3);
  filter times .054–.072 s, total .061–.079 s each; `3^12` offsets filtered.
- Verified values (R2/Rphi): K6+K6 `.380506946/.657640101`; K*+K* `.061494216/.656389157`;
  K6+K* `.221000581/.657014629`; n9shear+L3 `.087541970/.668922238`.
  All positive; additivity residuals ≤9e−16; H−L `1.176138541482`.
- R_full: K6+K6 −.130694002, K*+K* +.096342222, K6+K* −.017175890,
  n9shear+L3 +.084426996; R_J: .211297534/−.040796240/.085250647/.060428641.
- No R2/Rphi≤0; no indecomposable 4D search in w1; no unconditional Theta claim.
