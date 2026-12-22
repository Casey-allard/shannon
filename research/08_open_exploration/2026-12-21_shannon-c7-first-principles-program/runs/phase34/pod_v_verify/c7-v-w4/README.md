# c7-v-w4 — Phase-34 audit: n18 6D hitting R2/Rφ all positive; min R2 +.012581517534 n9best⊕n9best independently additive; min Rφ +.961995953 w4 shear lower positive supersedes root headline .984583735; no drop below n9; RJ negative at best pair; no proof/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-172`
Window 2026-12-21 19:52–19:55 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E34-01..03`, `S34-01..02`, `ALL34-01`) |
| [submission.md](submission.md) | full phase-34 audit report |
| `scripts/audit_n18_direct.py` | independent additive verification n9best⊕n9best |
| `outputs/audit_n18_direct.out` | independent receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase34; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 early pass=false pending. **No R2≤0/Rφ≤0 and no drop below n9 R2 `.006290758767`/Rφ `.429682791149`.**

**n18 6D hitting K≤F7^18:** K size `343²=117649` nonzero117648 hit `{3,4}`, K⊥ `7^12=13,841,287,201`, uniform p exact P18 u1 minimizer, m=Z/7^12=θ^{−18}, **H−L=12ln7−18lnθ=1.764207812222711**. PG(5,7)19608 points/117648 vec,36 affine hyperplanes (n15 count30 corrected). w2 48 planes no R2/Rφ≤0; **min R2 `+.012581517534` at n9best⊕n9best** D1521,Q Rφ `1.032863149578`, R_J `−.04164514`, Rfull `.00635157`, Ea `5.602488`.

**Independent `outputs/audit_n18_direct.out`:** n9best⊕n9best R2 `.01258151753420389`, Rφ `1.0328631495780107`, R_J `−.04164514019946575`, Rfull `.006351569737586438`, Cfull `.03668280362492987`, Ea `5.602487911091449`, target `3.29909563007362`, D1521, Ksize117649, Kperp13841287201, H−L `1.764207812222711`; matches w1/w2/w4 ≤1e−14. w4 Rφ same pair `1.0328631494938345` differs ~8.4e−11 due φ approximation (minor; R2/RJ/Rfull match). w1 MITM9+9 verified direct sums incl n9rphi pair.

**Min n18 Rφ:** root headline `+.984583735418` at n6K*³ (D1331,R2 `.092241323925`); **w4 independent partial perms40 min R2 `.012581517534`, min Rφ `.973515619140342`; shears40/hits40 cur min Rφ `+.9619959532215581` at n9(K6+line)+n9(K*+line), R2 `.383503003`, Rfull `.145326532`, D1287; neg lists empty.** Root headline minRφ `.984583735` outdated/superseded by w4 lower positive `.961995953`; still > n9 `.429682791`. n18 min R2 `.01258152` > n9 `.00629076`; no crossing/drop; no proof.

w3 direct sums & Phase30 Rφ correction `.813278979→.843853625` (R2 `.028246191` unchanged). w5 PTC PASS3/3. Pod S root absent; w5 early pass=false pending w1/w2/w4 outputs; Pod S w4 search/w1/w2 scripts output absent cutoff; no Pod S negative claims. No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
