# Round 2 — Pod 2 assignments (ORD-7)

Timeline: tree=`c5f2cc0dd3e255de`; logical tasks=`r2-po1,r2-po2,reallocate` (not present as team-board ids at launch; progressing under these labels).
Campaign root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`.
Authoritative brief: `ROUND2_BRIEF.md`; Round-1 verdicts: `SYNC_01.md` / `SYNC_01.json`.
Round-1 artifacts are FROZEN — read them, never modify them. Write only inside your Round-2 contribution directory. No commits/pushes. No agent at any level may spawn further agents. Always run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; leave no `__pycache__` or binaries. This is a pure CPU/local task; never touch wick's GPU.

## PO-1 — global tensor closure of `P2-W04-CLOSEDWALK-FCC`
Workstream dir: `runs/round2/po1_closedwalk_fcc/`; lead: **p2-w04**.
Drive: `runs/round2/po2_msquad/`; lead: **p2-w22** (see below).

Frozen Round-1 object (`runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/`):
for every finite graph G, `N(G)=I+A_G`, `c_j(v,G)=((N(G))^j)_{vv}`, `w_v(G)=c4(v,G)^3*c5(v,G)^(-2.23)`,
`C(G)=D_{w(G)} QSTAB(G)^o ∩ STAB(G)^o`, `phi(G)=1/max_{b in C(G)} min_v b_v`.
Missing requirement: prove for ALL finite graphs G,H that `C(G) ⊗ C(H) ⊆ C(G ⊠ H)` and the Vrana validity/co-homomorphism axioms, OR give an explicit verified counterexample pair plus exact vector(s). Finite gate tests are never a proof.

PO-1 team (10 agents):
- `p2-w04` (lead): independent replication of 14-key numbers; attack global tensor closure; synthesize `po1_closedwalk_fcc/ROUND2_REPORT.json/md`.
- `p2-w01` (twisted_tensor): exact vertex enumeration of C(G) on small graphs (≤5–6 vertices) and explicit b⊗c membership tests; counterexample or structural obstruction.
- `p2-w03` (antiblocking_cuts): characterize whether the weighted STAB° intersection repairs the known STAB°-not-tensor-closed defect; proof via a tensor-closed subcone or explicit violation.
- `p2-w05` (gadget_composition): closure tests on C5,C7,Cbar7,P6,C9,Pet and small products/gadgets; exact rational certificates; propagation of any failure to Vrana axioms.
- `p2-w06` (hom_invariants): use N(G⊠H)=N(G)⊗N(H) and closed-walk/hom-count algebra to seek an algebraic proof or a counterexample to C(G)⊗C(H)⊆C(G⊠H).
- `p2-w07` (spectral_radius): spectral/rank analysis of QSTAB° and STAB° membership; construct extreme vectors supported on cliques/nonedges and test products.
- `p2-w08` (renyi_entropy): weighted fractional clique/independence cover interpretation; derive explicit product inequalities and test them on small graphs.
- `p2-w09` (coboundary_twist): verify Vrana P1–P4 for this phi on the minimal poset and small graphs; test P3/P4/co-hom monotonicity explicitly.
- `p2-w10` (weighted_clique_cover): exploit QSTAB°/fractional clique-cover structure to find a product clique/independent-set inequality violation, or prove the relevant covering inequality.
- `p2-w11` (magnetic_fourier): Fourier/spectral search on C7/C5 and products for extreme rays b,c and exact rational product violations.

Deliverables per PO-1 member: `runs/round2/po1_closedwalk_fcc/contrib/<agent>/` with `submission.json`, runnable script(s), exact captured `output.json`, `README.md` (claim, status from vocabulary, proof/counterexample/witness, exact paths). Lead p2-w04 additionally writes `runs/round2/po1_closedwalk_fcc/ROUND2_REPORT.json` and `.md`.

## PO-2 — global strong-product submultiplicativity of `P2-W22-MS-QUAD-47`
Workstream dir: `runs/round2/po2_msquad/`; lead: **p2-w22**.

Frozen Round-1 object (`runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/`):
`phi(G)=1/q(G)`, `q(G)=min_{x in Delta} x^T M_t(G) x`, `M_t(G)=I+t A_G`, `t=4/7` (`=1/(min x^T(I+4/7 A)x)`).
Validity phi≥alpha proved in Round 1. Missing: prove `q(G⊠H) >= q(G)q(H)` i.e. `phi(G⊠H) <= phi(G)phi(H)` for ALL finite G,H, OR give explicit G,H,x (exact rational interval) violating it. Note `M_t(G⊠H) = (1-t)I + t N_G⊗N_H` with `N_G=I+A_G`, and `M_t(G) = (1-t)I + t N_G`.

PO-2 team (9 agents):
- `p2-w22` (lead): attack the inequality directly (product distributions vs correlated distributions; convexity/tensorization; exact small-graph search); synthesize `po2_msquad/ROUND2_REPORT.json/md`.
- `p2-w12` (asymmetric_norms): matrix/operator inequality for M_t under strong product; PSD/Kronecker bounds, marginalization, Cauchy–Schwarz; proof or counterexample.
- `p2-w13` (tropical): support/extreme-point and minimax analysis; correlated support distributions; exact search on small graphs.
- `p2-w14` (polynomial_cones): copositive/SOS degree-2/4 lower bounds for x^T M_{G⊠H}x and whether they imply submultiplicativity; counterexample search.
- `p2-w15` (hybrid_envelope): exhaustively compute q on all small graphs (n≤7/8) and pair products; graph families Cn,Kn,Petersen; exact rational counterexample or proof of all checked pairs.
- `p2-w16` (graph_limits): circulant/fraction-graph/random graph tests; look for counterexample in structured families incl. C7^a × C7^b.
- `p2-w17` (nonconvex_union): characterize q via support/copositive structure; test whether correlated minimizers beat product of minimizers.
- `p2-w20` (rank_asymmetry): Cardoso convex quadratic stability number / Lagrangian literature and exact rational certificate construction; check known multiplicativity failures.
- `p2-w21` (entropic_channel): entropy/mutual-information view of distributions x on products; prove product-measure optimality or exhibit a mutual-information counterexample.

Deliverables per PO-2 member: `runs/round2/po2_msquad/contrib/<agent>/` with `submission.json`, runnable script(s), exact captured `output.json`, `README.md`. Lead p2-w22 additionally writes `runs/round2/po2_msquad/ROUND2_REPORT.json` and `.md`.

## Support (write under `runs/round2/pod2_vrana/contrib/<agent>/`)
- `p2-w23`: independent Round-2 auditor. Verify every PO-1/PO-2 proof claim or counterexample witness (exact rational arithmetic where possible); re-run gate v6 where relevant; check no finite-test-as-proof claim; maintain `ROUND2_AUDIT.json/md` in own contrib dir; scan `contrib/*` as they appear.
- `p2-w02`: exact feasibility/closures support for PO-1: compute `C(G)` exactly on small graphs, compare phi values, test whether P1–P4/co-hom hold, and seek a quick proof-level violation.
- `p2-w18`: poset/axiom stress test for BOTH phi objects (PO-1 and PO-2) on {K2,P6,C5,C7,Cbar7,C9,Pet} and small co-homomorphisms: check validity, strong-product subadditivity/submultiplicativity, P3 disjoint union, P4 contravariance with exact witnesses; any violation is a proof-level refutation.
- `p2-w19`: orbit/lp counterexample support for both objects: exact/reduced computation of phi on C5^2,C7^2,C7×Cbar7 and small products; search orbit-constrained extreme vectors; check P1 concavity.

## Reporting
- Report any proof-level verdict (proof of closure/submultiplicativity, or an explicit verified counterexample / axiom violation) IMMEDIATELY via `send_message` to `pod2-vrana` with exact witness and file path.
- Lead `pod2-vrana` writes `runs/round2/pod2_vrana/ROUND2_REPORT.json` and `.md`, aggregates all contrib dirs, and notifies the root.
- Status vocabulary: `proved (written proof)`, `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`. A numeric failure is not a proof of a global inequality; keep it separate from an explicit counterexample.
