# c7-e-w1 — Phase 28: translation-invariant D-trie/prefix DP for uniform `K⊥`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 28 (`task-152`) |
| Target | Exact trie/prefix DP for uniform `K⊥` at n9 using `D=K⊥∩{0,±1}^9`, leaf weights `W_d=u1^wt/Z`; compute `R2,R_phi,E[a],H−L,EC/φ`; verify n6 K/K* and n9 direct sums |
| Status | **Implemented, fast and verified.** n6 K reproduces `R_J=.105648766899`, `R2=.190253473026`, `R_phi=.328820050559`, `H−L=.588069270741`; K* reproduces `R_J=−.020398119960<0`, `R2=.030747107975`, `R_phi=.328194578473`. n9 direct sums reproduce tensor additivity exactly: `K6⊕L3` `R2=.271504684115`, `R_phi=.481310713513`; `K*⊕L3` `R2=.111998319064`, `R_phi=.480685241426`; `L3³` `R2=.243753633266`, `R_phi=.457471988861`; all positive, no `R2/R_phi≤0` found here |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase27.md](README_phase27.md), [README_phase26.md](README_phase26.md).
Natural logs; `u=u1`, `θ=θ(u1)`, `n=3d`; `K≤F7^n` dim d hitting
`{3,4}`; `p=uniform K⊥`, `|K⊥|=7^{n−d}`;
`D=K⊥∩{0,±1}^n`, `W_d=u^{wt(d)}`, `Z=Σ_{d∈D}W_d`.

---

## 0. Outcome in one screen

1. **Translation-invariant trie DP implemented** (`scripts/trie_dp.py`).
   For x∈K⊥ and d=y−x∈D, row weight is independent of x:
   `K_x(x+d)=W_d/(|K⊥|m)=W_d/Z`, because
   `m=Z/|K⊥|`; row sum `Σ_d W_d/Z=1`. Prefix distribution over d has total
   weight `Σ_{d matching prefix}W_d/Z`; collision over symbols `y_i=x_i+d_i`
   equals collision over `d_i∈{0,±1}` (relabeling invariant). Hence one trie
   of D gives all levels for every x.
2. **D-trie recurrence** at node prefix `d_<i`:
   `p_z= (Σ_{d matching prefix,z} W_d)/(Σ_{d matching prefix}W_d)`,
   `C_i=Σ_z p_z²`, `H_i=−Σ_z p_z ln p_z`, `φ_i=φ(C_i)`,
   prefix mass `= (Σ matching W_d)/Z`; accumulate
   `EC_i=Σ_nodes mass·C_i`, `EL_i=Σ mass·(−ln C_i)`,
   `EH_i=Σ mass·H_i`, `Ephi_i=Σ mass·φ(C_i)`.
   `E[a]=Σ_d W_d wt(d)/Z`; `target=E[a]ln(1/u)`;
   `R_J=Σ−ln(EC_i)−target`, `R2=ΣEL_i−target`,
   `R_phi=ΣEphi_i−target`, `H−L=ΣEH_i−target`.
   Actual gap identity `H−L=(n−d)ln7−n lnθ` (`H(p)=(n−d)ln7`).
3. **Verification table** (`outputs/trie_dp.json`; lead values in bold):

   | candidate | n | dim K | `|D|` | `E[a]` | `R_J` | `R2` | `R_phi` | `H−L` |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | L3 line | 3 | 1 | 3 | .764247963 | .081251211 | .081251211 | .152490663 | .294034635 |
   | **K n6** | 6 | 2 | 13 | 2.012287189 | **.105648767** | **.190253473** | **.328820051** | **.588069271** |
   | **K* n6** | 6 | 2 | 11 | 1.770391558 | **−.020398120** | **.030747108** | **.328194578** | **.588069271** |
   | K6⊕L3 | 9 | 3 | 39 | 2.776535152 | .186899978 | **.271504684** | **.481310714** | .882103906 |
   | K*⊕L3 | 9 | 3 | 33 | 2.534639521 | .060853091 | **.111998319** | **.480685241** | .882103906 |
   | L3³ | 9 | 3 | 27 | 2.292743889 | .243753633 | **.243753633** | **.457471989** | .882103906 |

   Direct-sum additivity checks: K6 r2 `.190253473026` + L3 `.081251211089 =
   .271504684115`; phi `.328820050559+.152490662954=.481310713513`;
   K*: `.030747107975+.081251211089=.111998319064`,
   `.328194578473+.152490662954=.480685241426`; L3³ doubles/triples exactly
   (`R2=.243753633266`, `Rphi=.457471988861`). All reproduced to ≤`1e−12`.
4. **Costs:** D enumeration `3^n` offsets (n9=19683) times dim3 mod-7 dots;
   trie nodes total `|D|·n` worst; measured wall for n6 `0.001 s`, n9
   `0.025–0.028 s` per candidate (pure Python). No dense n9/W arrays used.
5. **Positivity:** n6 K*/K* values show `R_J` can be negative; `R2/R_phi`
   remain positive at all verified points. Direct sums remain positive
   (n9 `R2≥.111998`, `R_phi≥.457472`; `R_J≥.060853` for K*⊕L3; no
   `R2/R_phi≤0`). No general 3D hitting-plane search in this w1 deliverable;
   direct sums only; no proof; no unconditional Theta claim.

---

## 1. D-trie details and level values

- **n6 K:** `|D|=13`, `Z=ΣW=1.800?`; computed m=`Z/2401=θ^{-6}`;
  row support13 (matches Phase27). `EC=[.494144235971,.826584903129,
  .728297466966,.924794924653,1,1]`; `Ephi=[.725259719345,.253585173595,
  .428182141758,.106753693510,0,0]`; `H−L=.588069270741`.
- **n6 K*:** `|D|=11`; `R_J=−.020398119960` (negative), `R2=.030747107975`,
  `R_phi=.328194578473`, `H−L=.588069270741`; EC/φ arrays in JSON.
- **n3 L3:** line basis `(1,2,3)`; `|D|=3`; `R2=.081251211089`,
  `R_phi=.152490662954`, `H−L=.294034635370`.
- **n9:** `H(p)=ln7^6=6ln7`; `H−L=6ln7−9lnθ=.882103906111`.
  `K6⊕L3` D=39, `K*⊕L3` D=33, `L3³` D=27; E[a], EC/φ levels all saved.
  Notice `R_J(K*⊕L3)=.06085>0` while K* alone had negative R_J: adding L3
  makes R_J additive `.030747?` no, `R_J` adds `-.020398+.081251=.060853`,
  positive; R2/Rphi add positive and remain positive.

---

## 2. Status / missing

**Verified:** trie formula and translation invariance; n6 K/K* reproduction;
n9 direct-sum tensor additivity for `R2/R_phi`; costs; D sizes; EC/φ level
arrays. `R_J` negative at K* n6; no `R2/R_phi≤0`.

**Not done here:** search/classification of genuinely 3D indecomposable
hitting K≤F7^9; only direct-sum candidates were evaluated. Global proof of
R2/R_phi positivity remains open; no unconditional Theta claim; EOH out of
scope.

---

## 3. Reproduction

From `runs/phase28/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/trie_dp.py
```
New script `scripts/trie_dp.py` -> `outputs/trie_dp.json`. Uses copied
`phi_collision.py`, `entropy_lib.py`; no pycache/network/installs/git; writes
only this member directory.

---

## 4. Handoff to lead

- Exact D-trie DP implemented: n6 K reproduces lead `R_J .105648766899`,
  `R2 .190253473026`, `Rphi .328820050559`, `HL .588069270741`; K* reproduces
  `R_J −.020398119960<0`, `R2 .030747107975`, `Rphi .328194578473`.
- n9 direct sums: `K6⊕L3` R2 `.271504684115`, Rphi `.481310713513`;
  `K*⊕L3` R2 `.111998319064`, Rphi `.480685241426`; `L3³` R2
  `.243753633266`, Rphi `.457471988861`; all positive; D sizes39/33/27;
  wall .025–.028 s each; H−L `.882103906111`.
- `R2/R_phi` positive on all verified crystals; no general indecomposable n9
  search in w1; no unconditional Theta claim.
