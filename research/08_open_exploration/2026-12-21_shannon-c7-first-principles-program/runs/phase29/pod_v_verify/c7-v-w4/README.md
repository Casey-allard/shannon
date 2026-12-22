# c7-v-w4 — Phase-29 audit: n12 4D hitting R2/Rφ all positive; best n12 R2 +.061494 direct verified, newer w4 shear +.0527025; R_J/R_full negative again; no proof/no counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-157`
Window 2026-12-21 19:15–19:18 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E29-01..02`, `S29-01..02`, `ALL29-01`) |
| [submission.md](submission.md) | full phase-29 audit report |
| `scripts/audit_n12_direct.py` | independent additive verification of n12 direct sums from n6/n3 receipts |
| `outputs/audit_n12_direct.out` | independent receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase29; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 early pass=false pending w4/w2 outputs (w2 present later, w4 absent).

**n12 4D hitting K≤F7^12:** K size2401 all nonzero hit `{3,4}`, K⊥ `7^8=5,764,801`, uniform p exact P12 u1 minimizer `W^{⊗12}p=θ^{−12}1`, m `5.6234929939e−7`, actual **`H−L=8ln7−12lnθ=1.1761385414818104`**. **No R2≤0/Rφ≤0 anywhere.**

**Pod E w2 132 planes:** any_R2_le0=false, any_Rphi_le0=false; min R2 `+.061494215949902`/min Rφ `+.656389156946` at **K\*⊕K\*** (D121, Ea `3.540783115212`, target `2.085034771661`, **R_J `−.040796239919<0`** only R_J≤0 plane, Rfull `.096342222157`); min Rfull `−.274558079785` greedy_66, Rfull≤0 on 125/132. w4 14 random planes R2 `.297–.737` positive R2/Rφ; w3 12 random twists positive.

**Independent `outputs/audit_n12_direct.out` (tensor additive, matches Pod E w1/w4 ≤9e−16):** K\*⊕K\* R2 `.06149421594990212`, Rφ `.6563891569455365`, R_J `−.04079623991938863`, Rfull `.09634222215709354`, Cfull `.11288598027214683`, Ea `3.5407831152117573`, target `2.0850347716605526`; K6⊕K6 R2 `.380506946052334`, Rφ `.65764010111857`, Rfull `−.130694001636292`; K6⊕K\* R2 `.22100058100111805`, Rφ `.6570146290320532`, Rfull `−.01717588973959923`; K\*+line+line R2 `.19324953015225643`, Rφ `.6331759043800694`, Rfull `.21067353325585214`; H−L `1.1761385414818104`. All R2/Rφ positive; R_J negative at K\*⊕K\*; R_full negative at K6⊕K6/K6⊕K\*; kills only those relaxations, not H−L/TRMI/Θ.

**Newer w4 shear minima (root `.0614942/.633176` superseded positive):** 693 shears evaluated, 798 hits; min R2 **`+.052702540200370684`** at K\*+K\*_shear312 basis `[[4,2,1,4,3,0,0..],[4,3,1,1,0,2,0..],[0..,4,2,1,4,3,0],[0..,4,3,1,3,0,2]]` (D121,Cfull `.112885980272`,Rfull `.096342222157`,Rφ `.655616628668`,hitting true); min Rφ **`+.6171444353532904`** at K6+line+line_shear123 (D99,R2 `.333537474830`,Rfull `.210673533256`,hitting true); negative_R2=[],negative_Rphi=[]. n12 minima > n9 minima R2 `.00629075877`/Rφ `.429682791`; no crossing.

**Pod S:** w2 K12=K9×0+span(u,L), L=(1,2,3), all 117649 cosets hitting; sampled 1745 shears per K9, u0 best R2 `.087541969856`/Rφ `.668922237744`/R_J `.0604286`, D117; no lower than direct; w3 direct products additive and r1 probes positive R2/Rφ; w4 output absent; w5 early pass false pending w4/w2. Pod E root honest but n12 min outdated; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
