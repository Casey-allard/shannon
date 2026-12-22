# c7-v-w4 — Phase-33 audit: neither barG nor G3 distribution-free/all-n positive; worst barG=G2 short .000944107; G3 local n9 RJ+adj .006262482274>0; G4 numeric only not interval; Pod S interval certs pending

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-169`
Window 2026-12-21 19:42–19:46 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E33-01..02`, `S33-01..03`, `ALL33-01`) |
| [submission.md](submission.md) | full phase-33 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase33; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present honest, Pod S root absent cutoff; Pod S w5 early pass=false pending.

**barG worst-case = G2 exactly:** any `Y∈(0,ln3)` realizable by support-3 `q=(1−2t,t,t)`, `C=1−4t+6t²` spans `(1/3,1)`; all prefixes class s=3 gives `barG=G2` independent of m3. n9 worst `Σ=.019878462866`, **RJ+worst `−.000944107234<0`** short `.000944107234`; actual `ΣbarG=.027110716433`, RJ+ `.006288146333>0` relies crystal-specific s1/s2/s3. Explicit Gauss two-point adversaries L1 `.79296@.165619/.20704@.336584`; L2 `.10971@.017353/.89029@.570839`; L3 `.55499@.166521/.44501@.243341`; L5 `.15208@.048367/.84792@.361116`; moments residual≤1e−16. **barG cannot be distribution-free positive.**

**G3 moment-dependent:** constant Y gives `g=G3=0`, no universal positive constant. n9 raw `ΣG3=.02708508727192`, conservative `G3_adj=.0270850523742066`, **RJ+adj `.00626248227448>0`**, **c3 `.0006958313638>0`**, captures99.55% gap local only; uniform1e−8 adj RJ+ `.0062624771718`. All7 crystals conservative positive: H `.081251211`, n6 lead `.190225595`, n6 K* `.030747078`, n9 `.00626248`, n12 K*+K* `.061494156`, n15 K*+n9 `.037009545` (level10 nodes outside uses valid G2 fallback flagged; raw incl `.078230315`), n15 lead+n9 `.196488072`. n9 moment cone no obstruction; G3 not jointly convex/nodes can fail. Local only, no interval cert/all-n proof.

**Pod S w4 G4/G5 numeric (CONDITIONAL, not interval):** `ΣG4=.027110549883269303`, **RJ+G4 `.006287979783536301>0`**, residual2.7789837e−6; G5 `Σ=.027113359528806`≈atom-rounded gap `.027113359526384` vs assignment `.027113328867` diff~3.07e−8; RJ+G5 `.006290789429073`, diff−3.066e−8; dual max dense-grid violation ≤6.6e−8/5e−8 numeric NOT rational/interval; local n9 only, other crystals not recomputed. **Pod S w1/w2/w3 interval-cert outputs NOT delivered cutoff19:44:51 (scripts only); w5 early pass=false pending; only exact u1 cubic bracket `[554958132087/1e12,554958132088/1e12]` of `x³−2x²−x+1` verified Fraction — isolates u1, does NOT enclose barG/G3/G4.** Pod E w4 crashed OverflowError no output/docs; Pod E root honest; Pod S root absent; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
