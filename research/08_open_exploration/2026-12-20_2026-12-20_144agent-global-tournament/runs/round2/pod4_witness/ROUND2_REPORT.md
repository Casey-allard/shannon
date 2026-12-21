# Pod 4 witness lab — Round 2 support report (`task-20`)

**Workstream:** `runs/round2/pod4_witness/` · **Tree:** `c5f2cc0dd3e255de` · **Task:** `task-20`
**Status:** Round-2 support complete; standing by for T-1..T-4 outputs. **No new upper bound claimed.**

## 1. Lead directives executed
1. Initially attached the exact witness/counterexample lab to PO-1 and PO-2 and kept
   exact record verifiers available.
2. After the lead's 19:20 EST update (PO-1 and PO-2 refuted by Vrana monotonicity under
   gate v7), counterexample searches for those dead objects were stopped. Existing exact
   work was kept (`explore/`, `msquad/`). Capacity was reassigned to independently
   verifying the four co-homomorphism witness maps and recording exact verification.

## 2. Independent exact verification of the four co-homomorphism maps
Artifacts: `cohom_maps/verify_cohom_maps.py`, `cohom_maps/output.json`,
`cohom_maps/captured_output.txt`, `cohom_maps/README.md`.

Convention: `G ≤ H` iff there is a graph homomorphism `Ḡ → H̄`; a map
`f: V(G)→V(H)` must send every edge of `Ḡ` to an edge of `H̄`.

| relation | map `f` | `|E(Ḡ)|` checked | bad images | verdict |
|---|---|---:|---:|---|
| `P3 ≤ Kbar_2` | `[0,0,1]` | 1 | 0 | **PASS** |
| `C4 ≤ Kbar_2` | `[0,0,1,1]` | 2 | 0 | **PASS** |
| `P6 ≤ Kbar_3` | `[0,0,2,2,1,1]` | 10 | 0 | **PASS** |
| `P6 ≤ C7` | `[0,0,4,4,2,2]` | 10 | 0 | **PASS** |

The script checks every complement edge explicitly and records the full edge-by-edge
table. Independently recomputed P2-W04 corner values (HiGHS LP, float):
`phi(P3)=2.436977360452`, `phi(C4)=2.068510089292`, `phi(P6)=3.373720863911`,
`phi(C7)=3.278602262107`, `phi(Kbar_2)=2`, `phi(Kbar_3)=3`.

Confirmed strict violations: `P3≤Kbar_2` excess `+0.436977360452`;
`C4≤Kbar_2` `+0.068510089292`; `P6≤Kbar_3` `+0.373720863911`;
`P6≤C7` `+0.095118601804`. Map verification is exact discrete arithmetic; phi values
are a numerical LP cross-check (weights involve `c5^(-2.23)`).

## 3. Existing exact MS-QUAD work kept (stopped, negative search only)
Artifacts: `explore/` and `msquad/README.md`.

- Exact rational `q(G)=min_{x∈Δ} x^T(I+(4/7)A_G)x` computed by full support/KKT
  enumeration for **52** unlabeled graphs with n≤5 and **156** unlabeled graphs n=6
  (`explore/small_graphs_q.json`, `explore/small_graphs6_q.json`). Reproduces
  `q(C7)=61/201`, `q(Cbar7)=61/140`, `q(C5)=3/7`, `q(P6)=61/201`, etc.
- Numeric projected-gradient screen of **1450** graph pairs: **0 hits** for
  `q(G⊠H) < q(G)q(H)` (987 numerical ties ≤1e-9, one +1.53e-9 noise). This is a finite
  negative screen, not a proof. The n=6 pair scan crashed on a graph6 parsing bug and
  was not rerun after the stop directive.
- Status recorded as `numerical`; no submultiplicativity claim.

## 4. Retained Round-1 infrastructure
Round-1 directory `runs/round1/pod4_witness/` remains frozen and untouched; exact
record/counterexample verifiers (`p4-lead/verify_independent_set.py`,
`p4-lead/script.py`, staged `data/`) remain available. No asymptotic upper bound claimed.

## 5. Standby / blockers
No blockers. Pod 4 stands by for T-1..T-4 outputs and any further exact-verification requests.
