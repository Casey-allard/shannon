# p92-w2 submission — independent exact n21 D7721 R_phi order verification

**Result:** no coordinate order beats the Phase77 n21 D7721 baseline
`R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336...`.
The identity order is a global R_phi optimum; Δ=0; no n30/n48/n51/n57/n60/
n42/n39/n36/n33/periodic record changes.

**Method:** independent MITM regeneration of D7721 (7721 rows), exact prefix-cost
decomposition, exact DP compressed to the closure lattice of coordinate
partitions (**108,506 closed states, 1,391,517 transitions**; pair-agreement
masks via superset-AND over 2^21), optimized C++ partition refinement with 8
threads (~19 s), **full 2^21-subset Boolean-lattice DP cross-check (same
optimum, diff 0; 311,351,040 optimal coordinate permutations)**.

**Optimal order(s)/ties:**
- identity `[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` is optimal;
- DP-reconstructed canonical optimal order
  `[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]`;
- **20 tight closed states, 67 tight edges, 165 canonical closed paths/orders**
  all tie the baseline to <1e-96 in Decimal(100). All 165 orders are in
  `outputs/02_tight_highprec.json`; 6 were re-evaluated through the full
  Decimal(100) sequential trie with diff `0E-99`.
- Minimum slack of any non-tight edge is **8.0000059920593003e-05** (mask 15,
  coord 5), far above double error (max tight-edge double-vs-Decimal diff
  4.441e-14; spot checks 1.33e-15).

**Validation:**
- own Decimal(100) identity R_phi agrees with brief through ~96 digits
  (precision limit of ~95 digits);
- same code on n12 D153: opt `2.9316374381884223` vs phase86
  `2.9316374381884263` (diff 4e-15); optimal-order count 25,920 = phase86's
  `25920` exactly;
- w1 phi one-branch bug avoided: code includes both m=3,k=1 and m=3,k=2 (and
  m=2); m>=4 support verified never better for C in [1/3,1].

**Artifacts:** `README.md`, `scripts/` (dp_closed.cpp, 01–04 scripts),
`outputs/` (dp_closed_result.json, dp_closed.log, tight_edges.txt,
tight_states.txt, 02_tight_highprec.json/log, 03_extra_checks.json/log,
dp_closed_n12_result.json/log, 04_propagation.json, D21.npy, D21.txt, D12.txt).
