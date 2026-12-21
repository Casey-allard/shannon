# Pod 2 report — `pod2-vrana` (bare-axiom Vrana dual-corner search, Species 2)

Generated: 2026-12-21T00:00:53.662192+00:00  
Timeline: tree=`c5f2cc0dd3e255de`; tasks=`pod2-vrana`; shared task=`task-2`  
Pod root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana`  
Shared verifier used: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py` (GATE_VERSION `2026-12-20-v6`)

## Headcount and roster

- Expected 24 members (lead + exactly 23 workers); complete member directories: **24/24** (roster_complete=True).

| agent | subteam | status | is_candidate | gate_passed | files complete |
|---|---|---|---|---|---|
| `pod2-vrana` | lead | numerical | False | False | True |
| `p2-w01` | twisted_tensor | killed | False | False | True |
| `p2-w02` | poset_closure | numerical | True | True | True |
| `p2-w03` | antiblocking_cuts | killed | True | True | True |
| `p2-w04` | vertex_weighted | numerical | True | True | True |
| `p2-w05` | gadget_composition | killed | True | False | True |
| `p2-w06` | hom_invariants | killed | False | True | True |
| `p2-w07` | spectral_radius | killed | False | False | True |
| `p2-w08` | renyi_entropy | killed | False | False | True |
| `p2-w09` | coboundary_twist | proved (written proof) | True | True | True |
| `p2-w10` | weighted_clique_cover | proved (written proof) | True | True | True |
| `p2-w11` | magnetic_fourier | killed | True | False | True |
| `p2-w12` | asymmetric_norms | killed | False | False | True |
| `p2-w13` | tropical | killed | False | False | True |
| `p2-w14` | polynomial_cones | killed | False | False | True |
| `p2-w15` | hybrid_envelope | numerical | True | True | True |
| `p2-w16` | graph_limits | killed | False | False | True |
| `p2-w17` | nonconvex_union | killed | True | True | True |
| `p2-w18` | poset_stress | computer-assisted (exact arithmetic) | True | True | True |
| `p2-w19` | orbit_sdp | numerical | True | False | True |
| `p2-w20` | rank_asymmetry | killed | False | False | True |
| `p2-w21` | entropic_channel | killed | True | True | True |
| `p2-w22` | lagrangian | numerical | True | True | True |
| `p2-w23` | audit_kill_ledger | computer-assisted (exact arithmetic) | False | False | True |

## Candidate / gate counts (central v6 rerun)

- Candidate dirs discovered (unique candidate_id): **94**.
- Formal shared-gate PASS: **18**; gate FAIL/killed: **76**.
- Provisional survivors (gate PASS and not scientifically refuted/invalid/control): **2** — ['P2-W04-CLOSEDWALK-FCC', 'P2-W22-MS-QUAD-47'].
- Gate-passing scientific kills (PASS numeric gate but refuted/invalid/finite-feasibility control): **16**.
- Rounding-loop suspects: [].

### Gate-passing scientific kills

| candidate_id | owner | category | reason |
|---|---|---|---|
| `P2-W01-BUDGETRAY` | `p2-w01` | refuted | Uniform-ray corner control only: violates Vrana P3 disjoint-union entropy on C5 sqcup K1 at p=5/6 (mismatch 0.4561059663 bits); passes the 14-key numeric gate but is not a functorial/spectral point. |
| `P2-W01-DIAGTWIST` | `p2-w01` | refuted | Positive clique-weighted diagonal twist on window rational rays is non-associative (C7^3 coordinate (0,0,2): left factor rho=9/5, right factor 1) and the generated C7^2 corner is not Aut(C7^2)-invariant, so C4 fails; refuted as spectral point. |
| `P2-W02-POSET-CLOSURE-01` | `p2-w02` | control | Finite partial functional (311-value LP feasibility certificate on the <=13-vertex closure; C7=33/10, Cbar7=9/4): passes the 14-key numeric gate but is not a full graph functional/spectral point and no all-graph extension is proved. |
| `P2-W03-CLIQUE-OH-CUTS` | `p2-w03` | refuted | v6 gate pass, killed by Vrana C3/P4 co-hom contravariance on K2 <= Cbar7 (hom bar(K2)=empty2 -> bar(Cbar7)=C7 constant): e_0 in C(Cbar7) pulls back to (1,1) on K2, sum 2 > 2/phi(K2)=1.972465. C5^2 tensor closure holds (62-vertex exact check). |
| `P2-W03-THETA-GEOM-CAP` | `p2-w03` | refuted | v6 gate pass at lambda=0.0395267644; killed by C3/P4 on K2 <= Cbar7 (uniform sum 2 > 1.945948) and by C2 tensor closure on C5 x C5 (v=(3-sqrt5,3-sqrt5,sqrt5-2,sqrt5-2,sqrt5-2) in C(C5) but v tensor v has weight 10-4*sqrt5=1.055728>1 on an independent 5-set). |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-04` | `p2-w06` | invalid | v6 gate pass (C7=3.3074708207 margin 0.0101964; submultiplicativity equalities hold; looped-hom-density monomial is strong-product multiplicative) but globally INVALID: phi(C6)=2.834974989140985 < 3 = alpha(C6) (exact rational 37837139753802046252294586250/13346551521171244873049750417). |
| `P2-W09-GATE-MIRAGE-ALPHAOMEGA` | `p2-w09` | refuted | v6 gate pass (C7=3.2908720335, Cbar7=2.1270957755) but scalar-gate mirage F=F_theta+0.02*log2(omega/alpha)*1_{theta>alpha}: fails P2 on C7 x C7 (residual +0.0030400619 bits), P3 on C7 sqcup K1 at p=1/2 (signed residual -0.0141503750 bits), P4 at C5 <= C7 (residual +0.0116992500 bits). |
| `P2-W10-004` | `p2-w10` | invalid | v6 gate pass (omega-power odd-hole LP with alpha/n floor: C7=3.27, Cbar7=2.333333) but globally INVALID off-gate: on K4 sqcup C5 (n=9, omega=4, alpha=3), phi=2.855249745158 < 3 = alpha (deficit 0.144750255); also K3 sqcup C7 gives 3.8 < 4. |
| `P2-W15-CHIBARF-RATIO-T016` | `p2-w15` | invalid | v6 gate pass (C7=3.280148026) but globally falsified upper bound: phi(C9)=4.027612819 < sqrt(alpha(C9^2))=sqrt(18)=4.242640687 <= Theta(C9). |
| `P2-W15-THETA-RATIO-T004` | `p2-w15` | invalid | v6 gate pass (C7=3.264293271, Cbar7=2.144415167) but globally falsified upper bound: phi(C9)=4.240862703 < sqrt(18)=4.242640687 <= Theta(C9) (deficit 0.001778). |
| `P2-W15-THETA-REFLECT-T097` | `p2-w15` | invalid | v6 gate pass (C7=3.272923031, Cbar7=2.138760959) but globally falsified upper bound: phi(C13)=6.187187676 < sqrt(39)=6.244997998 <= Theta(C13). |
| `P2-W17-BULGE-THRESH` | `p2-w17` | refuted | v6 gate pass (C7=125/38=3.2894736842, Cbar7=266/125=2.128) but tensor closure C2 fails on C7 (x) C7 -> C7^2 (fiber coordinate r=0.304 > max(1/theta7,r^2)=0.3014166) and on C7 (x) Cbar7 -> C7 boxtimes Cbar7 ((r1)(x)e0 column restricts to r*1_7 not in TH(Cbar7)). |
| `P2-W17-RAW-UNION` | `p2-w17` | refuted | v6 gate pass same values as BULGE-THRESH; raw non-convex union killed by convexification gap F_union-H_conv=0.0021603249 nats at P_tilt and H-F_union concavity violation 0.0021787741 nats; C2 fails. |
| `P2-W18-POSET-FEAS-01` | `p2-w18` | control | Explicit finite poset-consistency feasibility witness for the target window (C7=3.29, Cbar7=2.15, 38/38 v6 checks); explicitly NOT a construction of a spectral point (no all-graph functional or tensor closure). |
| `P2-W19-WINDOW-POINT` | `p2-w19` | control | 14-number finite value-system feasibility witness (C7=3.30, Cbar7=7/3.30=2.1212121); explicitly only a feasibility reference, not a constructed cone/functional/spectral point. |
| `P2-W21-ENTROPY-MIXTURE-T0081` | `p2-w21` | refuted | v6 gate pass (C7=3.308907409, Cbar7=2.134666151) but fails P1 concavity at K2: F_t(uniform)=-0.081 < (F_t(delta_1)+F_t(delta_2))/2=0; not spectral. |

### All candidates

| candidate_id | owner | gate | category | failed checks (first few) |
|---|---|---|---|---|
| `P2-W01-BUDGETRAY` | `p2-w01` | True | refuted | - |
| `P2-W01-DIAGTWIST` | `p2-w01` | True | refuted | - |
| `P2-W01-GEOMEAN` | `p2-w01` | False | gate_failed | gate0.known_lower_bound.C5_sq, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.C7_x_Cbar7, gate3.C7_below_vartheta (+1) |
| `P2-W01-MIXDIAG` | `p2-w01` | False | gate_failed | gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7, gate3.C7_below_vartheta (+1) |
| `P2-W02-POSET-CLOSURE-01` | `p2-w02` | True | control | - |
| `P2-W03-BASE-STAB` | `p2-w03` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W03-CLIQUE-OH-CUTS` | `p2-w03` | True | refuted | - |
| `P2-W03-FRAC-CLIQUE` | `p2-w03` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W03-THETA-CORNER` | `p2-w03` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W03-THETA-GEOM-CAP` | `p2-w03` | True | refuted | - |
| `P2-W04-CLOSEDWALK-FCC` | `p2-w04` | True | provisional | - |
| `P2-W04-DEG-FCC` | `p2-w04` | False | gate_failed | gate0.known_lower_bound.C4 |
| `P2-W04-DELETED-THETA` | `p2-w04` | False | gate_failed | gate0.known_lower_bound.P3, gate3.C7_below_vartheta |
| `P2-W04-MAXIS-FCC-112` | `p2-w04` | False | gate_failed | gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 |
| `P2-W04-ORBIT-THETA` | `p2-w04` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W04-PINNED-FCC-050` | `p2-w04` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.P3, gate1.validity.Kbar_2, gate1.validity.Kbar_3 (+4) |
| `P2-W04-ROOTWALK-FCC-MEAN` | `p2-w04` | False | gate_failed | gate0.known_lower_bound.P3, gate3.C7_below_vartheta |
| `P2-W05-ALPHA` | `p2-w05` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W05-CHIBARF` | `p2-w05` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W05-COMP-THETA` | `p2-w05` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9 (+6) |
| `P2-W05-CONE-THETA` | `p2-w05` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W05-JOIN-COMP-THETA` | `p2-w05` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W05-MONO-COMP-ARTIFACT` | `p2-w05` | False | gate_failed | gate0.known_lower_bound.P3, gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W06-LOOPED-HOM-MONOMIAL-01` | `p2-w06` | False | gate_failed | gate0.known_lower_bound.Pet, gate0.monotonicity.Cbar7_le_C5 |
| `P2-W06-LOOPED-HOM-MONOMIAL-V5-02` | `p2-w06` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5 |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-03` | `p2-w06` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5 |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-04` | `p2-w06` | True | invalid | - |
| `P2-W06-TURAN-CLIQUE-BOUND-02` | `p2-w06` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 |
| `P2-W07-DEGPLUS1-NULLITY` | `p2-w07` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9 (+1) |
| `P2-W07-DEGREE-PLUS-ONE` | `p2-w07` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9 (+4) |
| `P2-W07-HOFFMAN` | `p2-w07` | False | gate_failed | gate0.known_lower_bound.P3, gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq (+2) |
| `P2-W07-INERTIA` | `p2-w07` | False | gate_failed | gate0.known_lower_bound.C7, gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq (+2) |
| `P2-W07-MAX-HOFFMANC-INERTIA` | `p2-w07` | False | gate_failed | gate0.known_lower_bound.C7, gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq (+1) |
| `P2-W08-COVER-ENTROPY-K` | `p2-w08` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W08-LP-NORM-PCC-2` | `p2-w08` | False | gate_failed | gate0.known_lower_bound.C5_sq, gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.C7_x_Cbar7 (+11) |
| `P2-W08-RENYI-CKLMS-Q2` | `p2-w08` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W08-RENYI-DUAL-Q132` | `p2-w08` | False | gate_failed | gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W08-RENYI-MAXENT-ALPHA` | `p2-w08` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W08-TSALLIS-PCC-108` | `p2-w08` | False | gate_failed | gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W09-DEGREE-POTENTIAL` | `p2-w09` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W09-FT-REFLECTION-DUPLICATE` | `p2-w09` | False | gate_failed | gate0.known_lower_bound.P3, gate0.known_lower_bound.P6, gate0.known_lower_bound.Pet, gate1.validity.Kbar_2 (+2) |
| `P2-W09-GATE-MIRAGE-ALPHAOMEGA` | `p2-w09` | True | refuted | - |
| `P2-W10-001` | `p2-w10` | False | gate_failed | gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 |
| `P2-W10-002` | `p2-w10` | False | gate_failed | gate1.submultiplicative.C7_sq |
| `P2-W10-003` | `p2-w10` | False | gate_failed | gate0.known_lower_bound.P3, gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W10-004` | `p2-w10` | True | invalid | - |
| `P2-W11-ASYMMETRIC-MODE-WEIGHTED` | `p2-w11` | False | gate_failed | gate0.known_lower_bound.C5_sq, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W11-MAGNETIC-PEIERLS-RATIO` | `p2-w11` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+1) |
| `P2-W11-NONEVEN-HERMITIAN-DELSARTE` | `p2-w11` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W11-PURE-MAGNETIC-SINE` | `p2-w11` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W12-CUTNORM-CIRC` | `p2-w12` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W12-DIAGSIM-SCHATTEN-CIRC` | `p2-w12` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W12-EIGSCHATTEN-CIRC` | `p2-w12` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W12-HYPERBOLIC-PENCIL-KILL` | `p2-w12` | False | gate_failed | gate0.known_lower_bound.P3, gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W12-TWOSIDED-FACTOR-NUCLEAR` | `p2-w12` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W12-WEAKSCHATTEN-CIRC` | `p2-w12` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+1) |
| `P2-W13-MAXPLUS-DEG` | `p2-w13` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.C9, gate0.monotonicity.Cbar7_le_C5 |
| `P2-W13-MAXPLUS-DEGC` | `p2-w13` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C9, gate0.monotonicity.Cbar7_le_C5 |
| `P2-W13-TROP-CCPOWER` | `p2-w13` | False | gate_failed | gate0.known_lower_bound.P3, gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W13-TROP-DDTHETA` | `p2-w13` | False | gate_failed | gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7, gate3.C7_below_vartheta |
| `P2-W13-TROP-FCCLASS` | `p2-w13` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W13-TROPDET` | `p2-w13` | False | gate_failed | gate0.known_lower_bound.C5_sq, gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.C7_x_Cbar7 (+8) |
| `P2-W13-TROPPERM` | `p2-w13` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W14-CUBIC-ALPHA` | `p2-w14` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W14-SLOTCOP-R080` | `p2-w14` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W15-CHIBARF-RATIO-T016` | `p2-w15` | True | invalid | - |
| `P2-W15-CHIF-CHIBARF-GEO-T025` | `p2-w15` | False | gate_failed | gate0.known_lower_bound.C7, gate0.monotonicity.Cbar7_le_C5 |
| `P2-W15-THETA-RATIO-T004` | `p2-w15` | True | invalid | - |
| `P2-W15-THETA-REFLECT-T090` | `p2-w15` | False | gate_failed | gate0.known_lower_bound.C7 |
| `P2-W15-THETA-REFLECT-T097` | `p2-w15` | True | invalid | - |
| `P2-W16-FRACLIMIT` | `p2-w16` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W16-WBLOWUP` | `p2-w16` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W17-BULGE-THRESH` | `p2-w17` | True | refuted | - |
| `P2-W17-RAW-UNION` | `p2-w17` | True | refuted | - |
| `P2-W17-SELECT-ALPHA-COVER` | `p2-w17` | False | gate_failed | gate0.known_lower_bound.C7, gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C7_sq |
| `P2-W17-UNION-CHAIN` | `p2-w17` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W17-UNION-THETA-FRAC` | `p2-w17` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W18-POSET-FEAS-01` | `p2-w18` | True | control | - |
| `P2-W19-ORBIT-THETA` | `p2-w19` | False | gate_failed | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `P2-W19-WINDOW-POINT` | `p2-w19` | True | control | - |
| `P2-W21-CLIQUESIZE-TILT-S0081` | `p2-w21` | False | gate_failed | gate0.known_lower_bound.P3, gate0.known_lower_bound.C4, gate0.known_lower_bound.P6 |
| `P2-W21-DEGREE-PRIOR-TILT` | `p2-w21` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+1) |
| `P2-W21-ENTROPY-MIXTURE-T0081` | `p2-w21` | True | refuted | - |
| `P2-W21-FRACTIONAL-CLIQUE-S0000` | `p2-w21` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W21-NORMALIZED-CLIQUE-TILT` | `p2-w21` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W21-STAB-TH-KL-TILT` | `p2-w21` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W22-FRAC-COVER-CHIBAR` | `p2-w22` | False | gate_failed | gate3.C7_below_vartheta |
| `P2-W22-LOGLIN-ALPHA-CHI-04` | `p2-w22` | False | gate_failed | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9 (+5) |
| `P2-W22-LOGLIN-ALPHA-CHIBAR-04` | `p2-w22` | False | gate_failed | gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 |
| `P2-W22-LOGLIN-N-CHIBAR-05` | `p2-w22` | False | gate_failed | gate0.monotonicity.Cbar7_le_C5, gate3.C7_below_vartheta |
| `P2-W22-MS-PURE-ALPHA` | `p2-w22` | False | gate_failed | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7 (+3) |
| `P2-W22-MS-PURE-OMEGA` | `p2-w22` | False | gate_failed | gate0.known_lower_bound.C5_sq, gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.C7_x_Cbar7 (+9) |
| `P2-W22-MS-QUAD-060` | `p2-w22` | False | gate_failed | gate0.known_lower_bound.C7 |
| `P2-W22-MS-QUAD-47` | `p2-w22` | True | provisional | - |

## Per-mechanism summary

- **`pod2-vrana`** (lead, status `numerical`): Exact invariant table for the nine Species-2 gate graphs and a log-linear gate-feasibility LP showing the numeric gate plus all exact poset/monotonicity consequences leaves phi(C7) in [sqrt(10), vartheta(C7)) and phi(Cbar7) in (vartheta(Cbar7), 7/3], with an explicit gate-passing tuple that no graph functional realize—so the 60-second gate is necessary but not sufficient and Po
- **`p2-w01`** (twisted_tensor, status `killed`): Swept non-standard composition rules on convex corners (Kronecker, diagonal/Hadamard, symmetric, exterior/skew, Z2-super sign, cocycle twists, geometric/power/min/max/harmonic/arithmetic means, positive diagonal weights) on the 9 Species-2 gate graphs. Kronecker is the unique positive bilinear associative commutative rule compatible with the pinned perfect-graph simplices; all 
- **`p2-w02`** (poset_closure, status `numerical`): Finite linear-feasibility closure of the Vrana P1-P4 uniform-type axioms on the strong-product/disjoint-union/co-homomorphism closure of the minimal poset {K2,P6,C5,C7,Cbar7,C9,Pet} (311 isomorphism classes ≤ 13 vertices) gives exact intervals phi(C7) in [3686^(1/7),4] and phi(Cbar7) in [2, 2^((7/5)(2-h(2/7)))] without analytic upper anchors, tightened to [3.232272032089434,3.5
- **`p2-w03`** (antiblocking_cuts, status `killed`): Starting from the maximal anti-blocking cone STAB(G)^circ, the theta-geometric uniform-cap cut family at lambda=0.0395267644 and the clique+odd-hole orbit-invariant linear cut family at lambda=0.02 both pass the shared v5 14-key Species-2 gate and land in the target window (phi(C7)=3.258840754685, phi(Cbar7)=2.148003086661; and phi(C7)=3.287770301321, phi(Cbar7)=2.129102509743)
- **`p2-w04`** (vertex_weighted, status `numerical`): Closed-walk weighted fractional-clique-cover corner C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ with w_v=c4(v)^3*c5(v)^(-2.23), c_j(v)=((I+A)^j)_{vv}, passes the current shared Species-2 gate (2026-12-20-v6, 14 keys): phi(C7)=3.2786022621 < vartheta(C7)=3.3176672074 with margin 0.0390649, phi(Cbar7)=2.4062548822 > 2.1099162642 with margin 0.2963386, phi(C5)=2.5516105846 >= sqrt(5),
- **`p2-w05`** (gadget_composition, status `killed`): Fixed-gadget compositions of C5/C7/Cbar7/Kbar_m by joins, disjoint unions, lexicographic products, cones, Mycielski constructions and K_r adjacency satisfy exact identities theta(G join H)=max(theta(G),theta(H)), theta(G disjoint_union H)=theta(G)+theta(H), theta(G[H])=theta(G)theta(H) and the analogous alpha/omega/chi_bar_f identities; six quantitative candidate functionals we
- **`p2-w06`** (hom_invariants, status `killed`): No valid homomorphism-count/flag-density/quantum-homomorphism multiplicative invariant meeting gate v6 was found. Looped hom densities q_T(G)=hom(T,G^circ)/n are exactly strong-product multiplicative, but every monomial n*prod_T q_T^{b_T} over connected T<=5 that passes the full v6 gate is refuted by C6: the v6-passing candidate P2-W06-LOOPED-HOM-MONOMIAL-V6-04 has phi(C7)=3.30
- **`p2-w07`** (spectral_radius, status `killed`): Systematic exact-spectrum audit of 49 classical spectral/inertia formulas (Hoffman ratio and complement, Cvetkovic inertia and shifts, signless/Laplacian/Seidel inertia, graph energy, Estrada index, spectral radius, eigenvalue-multiplicity/rank bounds, and asymmetric G-vs-Gbar mixtures including max(H(Gbar),I(G)) and a quadratic-rank 'spectral parabola') on all 14 v5 Species-2 
- **`p2-w08`** (renyi_entropy, status `killed`): Six Renyi-order-q / Tsallis / entropy-regularized fractional-cover functionals were evaluated on all 14 v6/v5 gate graphs. No candidate passes or is valid: the two nonlinear covers that passed the old nine-key gate now fail Gate-0 known lower bounds at C4 and P6 (TSALLIS: C4=1.892115<2, P6=2.999986191<3; RENYI-DUAL: C4=1.889537<2, P6=2.999982581<3), while the entropic order-q c
- **`p2-w09`** (coboundary_twist, status `proved (written proof)`): All natural coboundary/skew-splitting perturbations of the Lovasz point F_theta fail Vrana P1-P4 or normalisation with explicit witnesses: graph-only shifts are killed by P3 (c(G+K1)=p c(G) for all p forces c=0); the P3-compatible span of {H,F_theta(G),F_theta(bar G)} is 1-dimensional along h1=F_theta(bar G), which fails normalisation on K2/P6 and P4 at Cbar7<=C5; the prior kil
- **`p2-w10`** (weighted_clique_cover, status `proved (written proof)`): Every STAB-valid weighted clique + induced-odd-hole LP (arbitrary nonnegative graph-dependent clique/hole weights and multipliers) satisfies phi(C7^2) >= |V(C7^2)|/omega(C7^2) = 49/4 = 12.25, so together with submultiplicativity it forces phi(C7) >= 7/2 = 3.5 > vartheta(C7); hence no such valid LP can pass Gate 1 and Gate 3. Four quantitative weighted candidates were run throug
- **`p2-w11`** (magnetic_fourier, status `killed`): Non-even/magnetic Hermitian Fourier PSD symbol LPs collapse exactly to Lovasz theta by reflection symmetrization (phi_NE=phi_even=theta on all 14 v5 gate graphs; max LP gain 1.24e-14); pure imaginary-odd symbols give the trivial bound |V|; magnetic Peierls flux cannot beat theta(C7) (min at zero flux) and its ratio bound fails strong-product submultiplicativity; asymmetric mode
- **`p2-w12`** (asymmetric_norms, status `killed`): All six non-self-dual operator/Banach tensor-norm families tested on E-fitting matrices are killed by the shared gate (v6): the lead-flagged non-Hermitian hyperbolic real-spectrum pencil is locked at vartheta(C7) with strict margin 0 (rounded 8.88e-16 false positive; also P3=1.5<2 validity fail); two-sided conjugate-exponent Schatten factorization collapses to nuclear norm/trac
- **`p2-w13`** (tropical, status `killed`): Seven tropical/max-plus candidates were defined, evaluated on all fourteen gate-v5 graphs and run through the shared gate v5 (2026-12-20-v5). All seven fail the formal gate: TROP-DDTHETA, TROP-FCCLASS, TROPPERM, TROPDET fail as before; TROP-CCPOWER fails gate0 P3/C4/P6 (1.889494<2, 1.889494<2, 2.834241<3); MAXPLUS-DEG fails gate0 C7/C7^2/C9 (3<3.2588400662, 9<10, 3<4); MAXPLUS-
- **`p2-w14`** (polynomial_cones, status `killed`): Asymmetric slot-weighted degree-4 cosquare and degree-3 x^2*x polynomial cones placed in the Lovasz-theta dual corner reduce exactly to phi(G)=alpha(G)/r (r=w_d/w_0^2) and phi(G)=alpha(G); no parameter passes the Species-2 gate-v5/v6 simultaneously (Gate 2 needs r<=0.894427191, Gate 3 C7 needs r>0.9042498275), and relaxing the non-edge zeros or using a clique-local PSD sparse-s
- **`p2-w15`** (hybrid_envelope, status `numerical`): Exact obstruction ledger for all classical scalar bounds on the nine Species-2 gate graphs: theta, Schrijver theta' and Szegedy theta+ sit on the vartheta boundary (both strict Gate-3 inequalities fail with margin 0); chi_bar_f and fractional Haemers fail only C7<vartheta by -0.182333; Hoffman fails all three product submultiplicativities; alpha, omega, chi_f, theta(Gbar) and i
- **`p2-w16`** (graph_limits, status `killed`): Fraction-graph exact-ratio covers E_{7k/2k} give theta(E_{7k/2k})=theta(C7) and theta(bar E_{7k/2k})/k=theta(bar C7) exactly (LP/SDP residual <=1.5e-14), so the fraction-limit functional collapses to Lovasz theta with zero residual asymmetry; unequal orbit-weight blow-ups C7[Kbar_w] have min_w theta(B_w)/(W/7)=vartheta(C7) at uniform weights among all 128 binary w (no value bel
- **`p2-w17`** (nonconvex_union, status `killed`): Non-convex unions of anti-blocking corners are always concave in P but fail convexification/H-F concavity and convex tensor closure; exhaustive graph-dependent selection among the three known valid corners (729 assignments, 0 pass) cannot pass Species-2 v5, while a mixed bulge/threshold family at r=38/125 passes all 14 v5 keys with safe margins yet is refuted by explicit Kronec
- **`p2-w18`** (poset_stress, status `computer-assisted (exact arithmetic)`): Exact homomorphism counting on {K2,P6,C5,C7,Cbar7,C9,Pet} plus complements yields 55 P4 co-homomorphism inequalities (7 covers); with P3 additivity, complement duality, certified bounds and exact small-strong-product hom results these do not exclude phi(C7)<vartheta(C7), phi(Cbar7)>1+sec(pi/7); an explicit finite value table passes the 14-key Species-2 gate with C7=3.29, Cbar7=
- **`p2-w19`** (orbit_sdp, status `numerical`): Exact Aut-orbit/suborbit tables of the six core gate graphs, a 374-orbit census of independent sets of C7 x Cbar7 showing only its unique 14-element maximum-independent-set orbit pins theta(C7)=3.3176672073940954, orbit-reduced theta SDPs that collapse identically to theta with CLARABEL residuals <=4.2e-8, and orbit-level feasibility/sensitivity LPs showing the finite asymmetri
- **`p2-w20`** (rank_asymmetry, status `killed`): All asymmetric-rank / field-weighted / multiset-rank Haemers variants tested either reduce to closed Buckets 2/8/11/16/23/28 (failing Gate 3 at C7: plain minrank 4, fractional Haemers 7/2 in every field/division ring) or fail Gate 1 validity/submultiplicativity or Gate 2 with exact witnesses; notably the new order-asymmetric triangular fitting rank attains C7=3 over GF(2) (orde
- **`p2-w21`** (entropic_channel, status `killed`): Six channel/entropy corner functionals with graph-dependent cost tilts were defined and gate-tested on all 14 Species-2 keys. No valid spectral point below vartheta(C7) survives. The entropy mixture F_t=(1+t)F_chi-tH at t=0.081 PASSES the full v6 gate (C7=3.308907<vartheta(C7), Cbar7=2.134666>vartheta(Cbar7), product 7.063413>=7) but is not a spectral refinement: on K2 it equal
- **`p2-w22`** (lagrangian, status `numerical`): The asymmetric quadratic Motzkin-Straus tilt phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x is a proved-valid upper bound phi>=alpha for every graph and PASSES the shared v6 gate on all 14 keys (C5=7/3, C7=201/61=3.295081967<vartheta(C7)=3.317667207, Cbar7=140/61=2.295081967>vartheta(Cbar7), C7*Cbar7=28140/3721=7.562483>=7, C5_sq=56/11<=49/9, C7_sq=7182/671<=40401/3721, C7_x_Cbar7=
- **`p2-w23`** (audit_kill_ledger, status `computer-assisted (exact arithmetic)`): Independent Buckets 1-28 duplicate audit of the 22 ROSTER mechanisms (16 closed/duplicate, 3 legitimate new twists, 3 unclear), a clean-room Species-2 gate v5 verifier (audit_gate.py; 2026-12-20-v5, 14 keys including P3/C4/P6/C9/Pet, gate0 lower bounds, strict margin 1e-9) that rescans runtime candidate directories and checks manifest metadata, all 14 finite keys, Kbar validity

## Duplicate-audit summary (p2-w23)

- Status tally: `{"computer-assisted (exact arithmetic)": 2, "killed": 14, "numerical": 6, "proved (written proof)": 2}`
- Closest-bucket tally across submissions: `{"1": 13, "10": 5, "11": 1, "13": 2, "14": 3, "15": 2, "16": 8, "17": 4, "18": 2, "2": 5, "20": 2, "21": 4, "22": 1, "23": 2, "24": 6, "25": 1, "26": 1, "27": 2, "28": 2, "3": 17, "4": 1, "6": 3, "7": 7, "8": 1, "9": 3}`
- p2-w23 counts: `{"buckets_total": 28, "buckets_with_at_least_one_roster_mechanism": 26, "buckets_without_direct_roster_list": [11, 12], "buckets_without_direct_roster_mechanism": 2, "closed_duplicate": 16, "legitimate_new_twist": 3, "roster_assignments": 22, "roster_bucket_links": 73, "unclear": 3}`
  - p2-w01 (twisted_tensor): **legitimate_new_twist**; closest buckets [6, 14, 24]
  - p2-w02 (poset_closure): **closed_duplicate**; closest buckets [3, 27]
  - p2-w03 (antiblocking_cuts): **unclear**; closest buckets [1, 14]
  - p2-w04 (vertex_weighted): **closed_duplicate**; closest buckets [3, 17, 21]
  - p2-w05 (gadget_composition): **legitimate_new_twist**; closest buckets [4, 7, 28]
  - p2-w06 (hom_invariants): **closed_duplicate**; closest buckets [6, 19, 22]
  - p2-w07 (spectral_radius): **closed_duplicate**; closest buckets [3, 9, 13, 23]
  - p2-w08 (renyi_entropy): **closed_duplicate**; closest buckets [3, 7, 24]
  - p2-w09 (coboundary_twist): **legitimate_new_twist**; closest buckets [3, 10, 24]
  - p2-w10 (weighted_clique_cover): **closed_duplicate**; closest buckets [1, 8]
  - p2-w11 (magnetic_fourier): **closed_duplicate**; closest buckets [3, 5, 9, 22]
  - p2-w12 (asymmetric_norms): **closed_duplicate**; closest buckets [2, 4, 13, 15, 23, 24]
  - p2-w13 (tropical): **closed_duplicate**; closest buckets [1, 10, 28]
  - p2-w14 (polynomial_cones): **closed_duplicate**; closest buckets [6, 24, 27]
  - p2-w15 (hybrid_envelope): **closed_duplicate**; closest buckets [1, 3, 7]
  - p2-w16 (graph_limits): **unclear**; closest buckets [3, 9, 18, 27]
  - p2-w17 (nonconvex_union): **unclear**; closest buckets [1, 5, 10, 24]
  - p2-w18 (poset_stress): **closed_duplicate**; closest buckets [3, 14, 27]
  - p2-w19 (orbit_sdp): **closed_duplicate**; closest buckets [3, 20, 25, 26, 27]
  - p2-w20 (rank_asymmetry): **closed_duplicate**; closest buckets [2, 8, 16, 23, 28]
  - p2-w21 (entropic_channel): **closed_duplicate**; closest buckets [3, 7, 17]
  - p2-w22 (lagrangian): **closed_duplicate**; closest buckets [1, 9]
- p2-w23 verifier note: audit_gate.py (clean-room Species-2 re-implementation of gate v5 2026-12-20-v5: 14 finite keys, gate0 known lower bounds, strict margin 1e-9; no candidate imports)

## Exact paths

- pod_root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana`
- roster: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/ROSTER.md`
- shared_graphlib: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/shared/graphlib.py`
- aggregate_script: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/shared/aggregate.py`
- classification: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/shared/classification.json`
- lead_script: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/pod2-vrana/script.py`
- lead_output: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/pod2-vrana/output.json`
- reports: `['/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/POD_REPORT.json', '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/POD_REPORT.md']`
- candidates_root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/candidates`
- verifier: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py`

## Per-member directories

- `pod2-vrana`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/pod2-vrana`
- `p2-w01`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w01`
- `p2-w02`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w02`
- `p2-w03`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w03`
- `p2-w04`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w04`
- `p2-w05`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w05`
- `p2-w06`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w06`
- `p2-w07`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w07`
- `p2-w08`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w08`
- `p2-w09`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w09`
- `p2-w10`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w10`
- `p2-w11`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w11`
- `p2-w12`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w12`
- `p2-w13`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w13`
- `p2-w14`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w14`
- `p2-w15`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w15`
- `p2-w16`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w16`
- `p2-w17`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w17`
- `p2-w18`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w18`
- `p2-w19`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w19`
- `p2-w20`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w20`
- `p2-w21`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w21`
- `p2-w22`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w22`
- `p2-w23`: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w23`
