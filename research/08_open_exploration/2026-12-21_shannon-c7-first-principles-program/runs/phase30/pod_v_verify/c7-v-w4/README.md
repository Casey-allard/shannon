# c7-v-w4 — Phase-30 audit: n15 5D hitting R2/Rφ all positive; best n15 R2 +.0370378667 K*⊕n9shear verified, best Rφ +.7775326458; n9 all-perm/13,909 eval strong search no lower R2/no negative

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-160`
Window 2026-12-21 19:21–19:24 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E30-01..03`, `S30-01..02`, `ALL30-01`) |
| [submission.md](submission.md) | full phase-30 audit report |
| `scripts/audit_n15_direct.py` | independent additive verification of n15 direct sums |
| `outputs/audit_n15_direct.out` | independent receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase30; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 updated pass=true discrepancies[].

**n15 5D hitting K≤F7^15:** K size16807 all nonzero hit `{3,4}`, K⊥ `7^10=282,475,249`, uniform p exact P15 u1 minimizer, m=Z/7^10, actual **`H−L=10ln7−15lnθ=1.47017317685226`**. **No R2≤0/Rφ≤0 anywhere.**

**Pod E w2 268 n15 planes:** any_R2_le0=false, any_Rphi_le0=false; min R2 `+.037037866742053` at direct **K\*⊕n9shear** (D429, Rφ `.844626153262`, **R_J `−.041220690059<0`**, Rfull `.051346895947`); min Rφ w2 `.808879819899`; w4 independent 311 shears/335 hits min R2 same `+.03703786674205345` at K\*+n9best, **overall n15 min Rφ `+.7775326457677765` at n12(K\*+2lines)+line_sh26** (D363,R2 `.283953109013`,Rfull `.177593433246`,Ea `4.30503107832`,target `2.535071818666`,Cfull `.066359705478`); negative_R2=[],negative_Rphi=[]; w5 PTC PASS3/3. n15 best R2 `.03703787` > n9 `.00629075877`; n15 best Rφ `.777532646` > n9 `.429682791`; no crossing.

**Independent `outputs/audit_n15_direct.out` (tensor additive, matches Pod E w1/w2/w4 ≤1e−14):** K\*⊕n9shear R2 `.037037866742053005`, R_J `−.04122069005942719`, Rφ `.8446261532617736`, Rfull `.05134689594733999`, Cfull `.06435040206813684`, Ea `4.5716355131516035`, target `2.692065200867086`, H−L `1.4701731768522608`, D429; leadK⊕n9shear R2 `.19654423179326894`, Rφ `.8452516253482903`, Rfull `−.06217121594935278`; K\*⊕K\*⊕line R2 `.142745427039`, Rφ `.808879819899`; K6⊕K6⊕line R2 `.461758157141`, Rφ `.810130764072`, Rfull `−.049442790548`. All R2/Rφ positive; R_J negative K\*⊕n9shear; Rfull negative some.

**Pod S n9 local:** w1 exact all9! permutation DP: min R2 `.006290758767102833` unchanged identity; min Rφ `.4640451913723722` at perm `[6,1,0,2,3,4,5,7,8]` (lower than baseline `.51643157`, positive); min R_J `−.020822570099733095`; max R_J `.437852308674024`; sign flips512 invariant maxdiff0; Rfull order-invariant `.003175784868794`. w4 strong search 13,909 n9 evaluated planes: best R2 `.006290758767102833` (0 lower,0 negative); best Rφ `.4296827911491303` unchanged (positive); perm baseline `.464045`; n6 thresholds R2 `.021955432225`,Rφ `.296847404341`. w2 row-edit hillclimb best `.47284029743645073`,R2 `.21319869023206017`,Rfull `−.124882544109`,D43 not beat. No R2≤0/Rφ≤0; baseline n9 strong local min R2; no proof.

Pod S w5 pass true discrepancies[]; Pod S root absent cutoff; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
