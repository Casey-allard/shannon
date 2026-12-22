# c7-e-w3 — Phase 40: systematic `G=[I7|C14]`; bad-vector universe, coverage fragility, and why general G has high R2/Rphi

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-188`) |
| Phase-40 target | theory systematic `G=[I7|C14]`, bad-vector universe, hitting after edits/shears/permutations; why general G has D9533/R2 1.0823 high vs direct; lowering mechanisms/local geometry; D-trie/MITM |
| Status | `partial` — systematic-form reduction and bad-vector coverage computed for the verified G. Bad universe is exactly `5^7−1=**78,124**`; the first7 identity columns auto-cover `745,418` vectors, leaving 78,124 requiring the 14 C-columns. Verified G covers all bad vectors (`0` uncovered); coverage multiplicity histogram has **min 1** (1,678 bad vectors covered by exactly one column), max12, mean4.32228; per-column bad coverage `31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,22300,22350,22324`. C has 49/98 nonzero entries, no line-row/block factorization; D=9533 near random expectation≈12700; high R2/Rphi explained by absence of negative-RJ / deterministic-tail cancellation. No local search/evaluation in this theory member (w1/w2/w4). No overclaim; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Systematic form and bad-vector universe (`scripts/01_systematic_theory.py` → `outputs/01_systematic_theory.json`)

Loaded `G` from `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json`: 7×21, rank7, first7 columns `I7`, `C=G[:,7:]` 7×14 with **49/98** nonzero entries (row nonzero counts `[5,14,11,7,3,7,9]`; C column counts `[1,1,2,1,3,3,4,3,4,5,5,5,5,7]`).

Any 7D K whose first7 coordinate columns are invertible can be put uniquely in systematic form `[I7|C14]` by GL(7,7) row operations (no K change). For `v∈F7^7`, `vG=(v, vC)`: the systematic coordinates themselves cover `v` iff some `v_i∈{3,4}={±3}`. The only vectors not auto-covered are `v_i∈D={0,±1,±2}` all i, nonzero:
`|B|=5^7−1=**78,124**` (out of `823,542`; `745,418` auto-covered).

**Hitting test reduces to:** all 78,124 bad vectors `v` must have some C-column `ℓ_j(v)=v·col_j(C)∈{3,4}`. Verified for G: **0 uncovered**. This is the `U0=78124` universe used in Pod S greedy construction; edits in C14 only need test B (or equivalent bitset), whereas arbitrary GL/RREF/column-permutation moves change pivot columns and require selecting new identity block/bad universe.

---

## 2. Coverage profile and fragility

For each of 14 C-columns, number of bad vectors it covers:
`[31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,22300,22350,22324]` (average ~22k/78k≈.286). The first columns (support sparse, e.g. col0 support1) cover 31,250=40% of bad vectors, above random 2/7=28.6%—C was greedily chosen to cover structured residues.

Coverage multiplicity over B (number of C columns hitting each bad v): histogram
`{1:1678, 2:7528, 3:15696, 4:19488, 5:16700, 6:10030, 7:4658, 8:1662, 9:542, 10:124, 11:16, 12:2}`;
min **1**, max12, mean4.32228. The 1,678 singleton-covered bad vectors make hitting **fragile**: changing an entry in the unique covering column can break coverage; local edits must be followed by full bad-vector test. Random column average coverage 2/7; 14 random columns would leave expected `78124*(5/7)^14≈?` (many); G's structured coverage achieves zero.

---

## 3. Why this general G has high R2 (1.0823) and Rphi (1.5946)

- D-trie: `D=K⊥∩{0,±1}^21` has size **9533**; random 7D K expectation `3^21/7^7=10,460,353,203/823,543≈12,700`; so 9533 is near generic, far above n9best D=39 or direct n21 min factors D3993–4563. `E[a]=8.334282936`, `C_full=.018688330383`, `target=4.907747567`; **R_J=.786685063193 is positive and large** (no negative-Jensen cancellation), so `R2=R_J+Σg=1.082317860029` and `Rphi=1.594580738673` are large. `R_full=−.927891573025` is negative (allowed relaxation), true `H−L=2.058242447593>0`.
- Low-R2 n9/n21 crystals rely on **block/line structure**: shared line row gives deterministic late conditional `C_i=1` and very small D (e.g. n9best D39), and optimized shears create high-collision/deterministic tails; R_J can be negative there while R2 is small (.00629). The systematic G has no shared line/block row (C row supports `[5,14,11,7,3,7,9]`, generic), intersection with other crystals generic, quotient trivial; its 14 C columns cover bad vectors via dense overlapping functionals rather than a triangular/shear algebra. Consequently conditional collisions remain high across many levels; no deterministic-tail cancellation, giving high R2/Rphi.
- **Lowering mechanisms:** to reduce R2 from G one would need edits/shears/permutations creating more concentrated row distributions/deterministic tails, smaller/structured D, or negative/less-positive R_J—analogous to n9 shear search; this is not achieved by simple local edits in this theory member. The bad-vector view explains the search landscape: hitting constraints only 78,124 vectors, but changing C entries can easily uncover singleton bad vectors; feasible moves are constrained, and low-R2 structures (block/shear) are a special algebraic locus, not generic dense C. No obstruction proof; w1/w2/w4 local search must be checked via full bad-universe and MITM evaluator.

---

## 4. D-trie/MITM and status

- `K⊥` dim14; `D=K⊥∩{0,±1}^21` via MITM10+11 (59049+177147 offsets; syndromes in F7^7 sum0); D=9533 at G. Row law translation-invariant: offsets d∈D weights W_d/Z; prefix trie computes R2/Rphi/RJ/Rfull. Pod V values reproduced from Phase39 synthesis; no new n21 D-trie evaluation in this theory member (w1/w2/w4).
- No local-search candidate/negative in this member; no proof mixtures/edits cannot lower; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase40/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_systematic_theory.py` → `outputs/01_systematic_theory.json`, `outputs/01_run.log` | G load/rank, C sparsity, bad-vector universe78124, per-column/coverage multiplicity hist, min1 fragility, systematic-form/MITM/high-R2 theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase39 Pod S `w1_new_G.json`, Phase39 synthesis, phase40 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Systematic `G=[I7|C14]`; bad universe `5^7−1=78124`; auto-covered745418; hitting iff all bad vectors covered by 14 C columns; G has0 uncovered, rank7 | exact enumeration | §1; `01_systematic_theory.json` |
| Coverage min1 (1678 singletons), max12, mean4.32228; per-column counts as listed; hitting fragile under C edits | exact numeric | §2; JSON |
| G D=9533 vs random≈12700, direct3993–4563; E[a]=8.334,target4.908,RJ=.7867>0,R2=1.0823,Rphi1.5946; no deterministic-tail/negative-Jensen cancellation, explaining high values | theory + Pod V values | §3 |
| Lowering requires structured edits/shears/order creating tails/smallD; no obstruction proof; no local search evaluation here | **OPEN** | §3–4; blocker |
| Any Θ(C7) corridor movement | none | — |
