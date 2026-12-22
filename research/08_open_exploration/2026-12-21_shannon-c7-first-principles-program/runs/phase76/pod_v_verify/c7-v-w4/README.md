# c7-v-w4 — Phase-76 audit: independently verified **NEW n21 ORDER RECORD `.9594114929005855`** D7633 rank7,piv[0,1,2,3,4,5,13], hit823542bad0, Z7.832192218161073, Ea7.539485984017253, target4.43972136265206, Cfull.019340037063971794, **R2 `.6098371161027671`**, **RJ `.43516182021203154`**, **Rφ `.9594114929005855`**, Rfull `−.4941434901343822`. Beats current D7633 baseline `.960679731741819` by `.00126823884123` (~.132%); **R2 also improves lower −.010002184014**, **RJ improves lower −.001072434327**, Rfull/Ea/target/Cfull/Z/D unchanged; pure order-only same subspace; positive not≤0 above n9 `.429682791149` by `.529728701752`; not global. **Derived n24 propagation from this n21⊕line(1,2,3): rank8, D22899, brute ALL5764800 nonzero bad0, Rφ `1.111902155854235`, R2 `.6910883271914656`, RJ `.5164130313012363`, Rfull `−.412892279045729`; beats Phase75 n24 record `1.1131703946951097` by `.001268238840874` and improves R2/RJ too.** PodE root also has distinct tied candidate piv[0..5,12] with same Rφ/R2/Rfull but worse RJ `.435179188262` (S76-05; w1-K better by `.000017368`); w1-K used for n24 derived. S root no-lower is S-only and stale vs PodE candidate. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase76 · **6 candidates** (`S76-01..05`, `ALL76-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates |
| [submission.md](submission.md) | full phase-76 audit/new records report |
| `outputs/audit_phase76_baseline_clean.json`, `.out` | independent baseline full MITM/brute/hist/EC |
| `outputs/audit_phase76_pode_order_959_clean.json`, `.out` | independent new n21 PodE w1-K order record |
| `outputs/audit_phase76_pode_root_candidate_clean.json`, `.out` | independent PodE root piv12 tie candidate/RJ difference |
| `scripts/verify_n24_prop959.py`, `outputs/audit_phase76_n24_prop959_clean.json`, `.out` | independent derived n24 propagation full MITM+brute |
| `outputs/audit_phase76_summary.json` | complete summary/receipt |

## FINAL ANSWER
**New n21 order record `.9594114929005855` D7633 rank7**, improving Rφ/R2/RJ lower; **derived n24 record `1.111902155854235` D22899 rank8**, beating Phase75 n24 `1.1131703946951097`. Both positive not≤0 above n9; not global proof/Θ.

- **S76-01 VALID baseline:** canonical K piv[0..5,13],rank7,hit823542bad0,D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.019340037063971794,R2 `.6198393001165208`,RJ `.43623425453914777`,Rφ `.960679731741819`,Rfull `−.4941434901343822`.
- **S76-02 VALID NEW n21 ORDER RECORD `.9594114929005855`:** PodE w1 state `.9594114929005713`/w2 `.9005704`; independent full MITM+brute rank7 hit823542bad0,D7633,R2 `.6098371161027671`,RJ `.43516182021203154`,Rfull `−.4941434901343822`; beats baseline by `.00126823884123`,R2 improves `.010002184`,RJ improves `.001072434`; pure order-only same subspace; positive not≤0 above n9 by `.529728702`.
- **S76-03 VALID DERIVED n24 RECORD `1.111902155854235` D22899 rank8:** K24=w1-K⊕line; brute ALL5764800bad0,full MITM D22899,Z10.509473441956604,Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899892,R2 `.6910883271914656`,RJ `.5164130313012363`,Rfull `−.412892279045729`; beats Phase75 n24 `1.1131703946951097` by `.00126823884087`; R2/RJ improve too; positive not≤0 above n9 by `.682219365`; pending cross-confirm but direct MITM+brute PASS.
- **S76-04 VALID other/monitor:** S w1 partial props1493 valid759 unique767 baseline; S w2 swaps local optimum/random+anneal/edits baseline; S w4 none lower; S root no-lower S-only stale vs PodE candidate; PodE w1/w2 live states `.95941149` completeFalse running; old targets stale; no Q_H²/108/Θ overclaim.
- **S76-05 VALID PodE root piv[0..5,12] tie candidate:** same Rφ `.9594114929005855`/R2 `.6098371161027671`/Rfull/D as w1-K but RJ `.435179188262` worse by `.000017368`; root values match≤2e−12; w1-K dominates on RJ. See `submission.md`.
