# Round 2 — evolutionary reallocation after SYNC_01

**Barrier result:** 135 candidate manifests re-audited under gate v6; 34 formal
passes, **0 proof-verified survivors**. No Θ(C₇) bound moved. `SYNC_01.md` is
the source of truth for Round-1 verdicts; this brief executes its ORD-1..ORD-9.

All Round-2 work goes under `runs/round2/<workstream>/`. Round-1 artifacts are
frozen. Do not modify them. Do not edit protected paths. Do not commit/push.
Follow gate v6 in `checks/verify_candidate.py`; a formal pass is necessary,
never a proof. Every agent writes its own directory with `submission.json`,
runnable script(s), exact captured output, and `README.md`.

## Active workstreams

### PO-1 — global tensor closure of `P2-W04-CLOSEDWALK-FCC`
Directory: `runs/round2/po1_closedwalk_fcc/`.

Object (Round-1 manifest): for every finite graph G,
`N(G)=I+A_G`, `c_j(v,G)=((N(G))^j)_{vv}`, `w_v(G)=c4(v,G)^3*c5(v,G)^(-2.23)`,
and
`C(G)=D_{w(G)} QSTAB(G)^o ∩ STAB(G)^o`.
`φ(G)=1/max_{b∈C(G)} min_v b_v` passes the 14-key numeric gate v6 at C7=3.2786022621.
The missing requirement is a proof, for **all finite graphs G,H**, of
`C(G) ⊗ C(H) ⊆ C(G ⊠ H)` (and the Vrana validity/co-homomorphism axioms), or
an explicit verified counterexample pair. Do not accept more finite-gate tests
as proof; do not propose a replacement definition without a global proof.
Lead: p2-w04. Assigned: p2-w01,p2-w03,p2-w05,p2-w06,p2-w07,p2-w08,p2-w09,
p2-w10,p2-w11,p1a-addcomb,p1a-w3,pod1-limits,p1f-w2,p3-w04,p3-w05,p3-w07,
p3-w09,p3-w10,p3-w11,p3-w13,p3-w16.

### PO-1b — global definition of `POD1C-FINITE-POSET-ANSATZ`
Directory: `runs/round2/po1b_finite_poset/`.

Round-1 object: c=0.30685, `C(C7)=conv_down(TH(Cbar7)∪{c1})`,
`C(Cbar7)=TH(C7)∩{Σb≤1/c}`, `C(C5)=TH(Cbar5)`, and values on a finite poset;
it has no definition for all finite graphs and no closure proof. Either define
C(G) globally satisfying Vrana V1–V4 and prove closure, or exhibit an explicit
product/co-homomorphism violation. Lead: pod1-opspace. Assigned: pod1-opspace,
p1c-w1,p1c-w3; support p2-w04 if needed.

### PO-2 — global submultiplicativity of `P2-W22-MS-QUAD-47`
Directory: `runs/round2/po2_msquad/`.

Object: `φ(G)=1/min_{x∈Δ} x^T(I+(4/7)A_G)x`. Validity `φ≥α` is proved; it
passes all 14 gate-v6 keys with C7=201/61 and Cbar7=140/61. Missing: prove
`φ(G ⊠ H) ≤ φ(G)φ(H)` for all finite G,H, or find a verified counterexample.
No finite-range evidence counts as proof. Lead: p2-w22. Assigned: p2-w12,
p2-w13,p2-w14,p2-w15,p2-w16,p2-w17,p2-w20,p2-w21,p1a-w1,p1a-w2,p1c-w2,
p1f-w1,p1f-w3,p3-w17,p3-w19,p3-w21,p3-w22,p3-w15,p3-w06,p3-w08,p3-w14.
Pod-4 witness lab supports exact verification.

### T-1 — fresh auxiliary-polynomial / higher-order slice operation
Directory: `runs/round2/t1_auxpoly/`.
Owner: pod1-alggeom + p1b-w1..w3. Need a genuinely new all-d operation with
rate strictly below vartheta(C7), breaking the 5^d bound, not a restart of a
Bucket 1–28 family. If impossible, write a precise kill/falsifier.

### T-2 — fresh quantum/non-signaling global functional
Directory: `runs/round2/t2_quantum/`.
Owner: pod1-qinfo + p1e-w1..w3. Must break a named closed assumption; no flat/
Hilbert or fractional-packing collapse. If impossible, write a precise kill.

### T-3 — fresh all-d statistical-mechanics / entropy mechanism
Directory: `runs/round2/t3_statmech/`.
Owner: pod1-statmech + p1d-w1..w3. Must exhibit signed cancellation beyond
hard-core free energy and produce a nondecaying all-d bound or falsifier.

### T-4 — fresh all-d global-in-d obstruction on all 7^d coordinates
Directory: `runs/round2/t4_globald/`.
Owner: the 7 agents p3-w01,p3-w02,p3-w03,p3-w12,p3-w18,p3-w20,p3-w23.
Not another diagnostic on fixed records. Must pass Species-1 gate v6 and state
a genuine all-d theorem or its precise failure (including the corrected d=6
M=1118 benchmark).

## Retained infrastructure

- **Pod 4 witness lab** (`runs/round2/pod4_witness/`): attach exact verifier/
  counterexample infrastructure to PO-1 and PO-2; verify any candidate
  counterexample pair or record correction independently. Do not claim new
  upper bounds.
- **Pod 5 Lean** (`runs/round2/pod5_lean/`): formalize only claims that survive
  independent proof audit. No proof-verified survivor exists at the barrier, so
  do not formalize PO-1/PO-1b/PO-2 as theorems until the lead sends a verdict.
  Keep the scratch staging tree intact and its `.lake` cache uncommitted.
- **Pod 6 red-team**: remains the independent auditor. Do not inspect or accept
  Round-2 claims until the root sends the next sync signal.

## Falsifiers and report format

- PO-1 / PO-1b: an explicit graph pair plus exact vector(s) witnessing closure
  or co-homomorphism failure is a refutation; a general proof must cover all
  finite graphs. A finite check alone is only `numerical`.
- PO-2: an explicit G,H,x (or exact rational interval) showing
  `1/q(G⊠H) > 1/(q(G)q(H))` is a refutation; a proof must be all-graphs.
- T-1..T-4: passing gate v6 is provisional; all-d proof is mandatory for
  survivor status. Otherwise label `killed`/`numerical`.
- Return a short `ROUND2_REPORT.md`/`ROUND2_REPORT.json` per workstream and a
  concise message to the lead/root. Record exact paths, values, scripts, hashes.
