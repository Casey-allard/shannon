# SYNC_02 — Round 2 hard-sync audit (Pod 6 red-team)

## 1. Surviving candidates (proof-verified)

**Zero proof-verified survivors.** Gate v7 (`sha256 428ac551…`, selftest 17/17) was rerun fresh in new processes on all 50 candidate manifests (47 Round-2 manifests plus 3 frozen Round-1 provisional originals). All runs were deterministic; the independent Pod-6 v7 checker agreed with the shared verifier on all 50 manifests. Round-2 workstreams T-1/T-2/T-3/T-4 produced no proof-verified survivor; both Round-1 provisional candidates are refuted.

| workstream | candidates / manifests | v7 formal passes | proof-verified survivors | verdict |
|---|---:|---:|---:|---|
| PO-1 `P2-W04-CLOSEDWALK-FCC` | 10 manifests: frozen original + 9 copies (all fail identically) | 0 | 0 | REFUTED: 4 monotonicity failures + tensor-closure counterexamples |
| PO-2 `P2-W22-MS-QUAD-47` | 10 manifests: frozen original + 9 copies (all fail identically) | 0 | 0 | REFUTED: `P6_le_Kbar_3` only |
| T-1 auxiliary polynomials | 0 | — | 0 | killed; no candidate |
| T-2 quantum / non-signaling | 6 | 0 | 0 | killed; all 6 fail v7 |
| T-3 statistical mechanics / entropy | 18 | 0 | 0 | killed; all 18 fail v7 |
| T-4 global-in-d diagnostics | 3 | 3 | 0 | gate-only finite d=4..7 diagnostics; no all-d certificate |
| PO-1b finite-poset ansatz | Round-1 object rechecked | 1 | 0 | blocked/open, no global definition or closure proof; not admitted |
| Round-1 recheck `P3-BOHR-LINF` | copy under refutation_audit | 1 | 0 | Round-1 finite diagnostic, unchanged gate-only |

### Gate-only passers (NOT survivors)

| candidate_id | species | d4 | d5 | d6 | d7 | classification |
|---|---|---:|---:|---:|---:|---|
| `T4-BOHR-LINF-1118` | species1 | 0.6846130348 | 0.6740633834 | 0.6438110948 | 0.6924822314 | gate-only finite-level diagnostic (not an all-d bound) |
| `T4-ENTROPY-FOURIER` | species1 | 0.08223016171 | 0.07169059888 | 0.08288019288 | 0.07957766303 | gate-only finite-level diagnostic (not an all-d bound) |
| `T4-SHEARER-TC-1118` | species1 | 0.08212801572 | 0.07153620971 | 0.08218899396 | 0.07750629893 | gate-only finite-level diagnostic (not an all-d bound) |

Paths: `runs/round2/t4_globald/contrib/p3-w23/candidates/T4-BOHR-LINF-1118/`, `…/p3-w18/candidates/T4-ENTROPY-FOURIER/`, `…/p3-w06/candidates/T4-SHEARER-TC-1118/` (each manifest.json + evaluate.py + output.json; fresh v7 pass 21/21 species-1 checks). All three claims state finite-level/numerical only; no all-d theorem. Rechecked Round-1 gate-only items: `POD1C-FINITE-POSET-ANSATZ` passes v7 42/42 but has no global C(G) definition/closure; `P3-BOHR-LINF` passes v7 21/21 unchanged as a finite diagnostic. Neither is admitted.

### Refuted Round-1 provisional candidates (removed from the pool)

**PO-1 `P2-W04-CLOSEDWALK-FCC` — REFUTED.** Independent LP reproduces the frozen values: phi(P3)=2.436977360452, phi(C4)=2.068510089292, phi(P6)=3.373720863911, phi(C7)=3.278602262107, phi(Kbar_2)=2, phi(Kbar_3)=3. Against the verified co-homomorphisms these violate `P3≤Kbar_2`, `C4≤Kbar_2`, `P6≤Kbar_3`, `P6≤C7` (fresh v7 gate: exactly these four failed checks, exit 2). Tensor closure is also false: C7⊠C7 exact rational witness weight `40729/40000 = 1.018225 > 1` (J size 10), algebraic witness `1+4(W−1)^2 > 1` with `W=19^3/51^(223/100) > 427/400`; C9⊠C9 uniform witness `(8/9)w0^2 = 1.01299219… > 1` (J size 18); C17⊠C17 uniform witness `17/16 = 1.0625 > 1` (J size 68). All four J are zero-conflict independent sets.

**PO-2 `P2-W22-MS-QUAD-47` — REFUTED.** Exact Fraction KKT/support enumeration gives `q(P6) = 61/201`, `phi(P6) = 201/61 = 3.295081967213115`, while `q(Kbar_3)=1/3`, `phi(Kbar_3)=3`. P6 and Kbar_3 are co-homomorphism equivalent (`P6≤Kbar_3` via `[0,0,1,1,2,2]`/`[0,0,2,2,1,1]`, `Kbar_3≤P6` via independent `{0,2,4}`), so monotonicity forces phi(P6)=3; the exact gap is `18/61`. Fresh v7 gate fails exactly `gate0.monotonicity.P6_le_Kbar_3` for every copy. Exact witnesses `x=(61,0,49,21,21,49)/201` and `x=(49,21,21,49,0,61)/201` both give objective 61/201.

Exact machine-readable verdicts, copies, hashes and paths: `SYNC_02.json`; full audit: `runs/round1/pod6_redteam/sync2_audit_results.json`; independent math checks: `round2_math_results.json`; Round-2 file snapshot: `round2_snapshot.json` (962 files).

## 2. Newly compiled Lean lemmas

**None.** Pod 5 was on standby in Round 2 (no `runs/round2/pod5_lean` compilation report); no new Lean files or axiom checks were produced. The Round-1 staging library (25 scratch files, 262 axiom checks) remains intact.

## 3. Newly proved impossibility theorems proposed for the master map

Only independently verified entries are listed; full wording/evidence is in `MASTER_OBSTRUCTION_MAP_APPEND_02.md` (proposed append; master map not edited).

- **E1_v7 (gate_addendum):** Gate v7 (sha256 428ac551..., selftest 17/17) adds four verified co-homomorphism monotonicity checks: P3<=Kbar_2 via [0,0,1], C4<=Kbar_2 via [0,0,1,1], P6<=Kbar_3 via [0,0,1,1,2,2] (also [0,0,2,2,1,1]), P6<=C7 via [0,0,2,2,4,4] (also [0,0,4,4,2,2]). Together with Kbar_m anchors and independent sets {0,2} in P3/C4 and {0,2,4} in P6, every spectral point is forced to phi(P3)=phi(C4)=2 and phi(P6)=3. All maps verified edge-by-edge on complements; corner values independently reproduced by an LP for the P2-W04 object.
- **E2_PO1 (candidate_refutation):** P2-W04-CLOSEDWALK-FCC REFUTED. Independent LP reproduces phi(P3)=2.4369773604518072, phi(C4)=2.068510089292281, phi(P6)=3.373720863910995, phi(C7)=3.278602262107158, phi(Kbar_2)=2, phi(Kbar_3)=3: violates P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7. Tensor closure C(G)xC(H) subset C(G boxtimes H) is false: exact C7xC7 rational witness weight 40729/40000=1.018225>1 (J size 10); algebraic witness 1+4(W-1)^2>1 with W=19^3/51^(223/100)>427/400; C9xC9 uniform witness (8/9)w0^2=1.01299219...>1 (J size 18); C17xC17 uniform witness 17/16=1.0625>1 (J size 68). All four J are exact zero-conflict independent sets.
- **E3_PO2 (candidate_refutation):** P2-W22-MS-QUAD-47 REFUTED by Vrana co-homomorphism monotonicity: P6 and Kbar_3 are co-homomorphism equivalent (hom complement(P6)->K3 maps [0,0,1,1,2,2]/[0,0,2,2,1,1]; independent set {0,2,4} gives Kbar_3<=P6), forcing phi(P6)=phi(Kbar_3)=3, but exact KKT/support enumeration gives q(P6)=61/201 so phi(P6)=201/61=3.2950819672131146, margin 18/61>0. Exact witnesses x=(61,0,49,21,21,49)/201 and x=(49,21,21,49,0,61)/201 both give objective 61/201. Validity phi>=alpha is intact; the failed axiom is monotonicity.
- **E4_T1 (reviewed_no_go):** T-1 verified no-gos: (a) matrix-valued auxiliary polynomials give an explicit F7 design with d=1 block-convolution matrix rank 7 (rank/r=7/2=3.5), hence all-d rate (7/2)^d=3.5^d > vartheta(C7); the exact optimum equals closed fractional Haemers H_f^F(C7^d)=(7/2)^d (Bucket 16). (b) k-variable total-degree slice-rank for k<=5 has rate >= Gamma_7(4/5)=3.431078214893738 > vartheta(C7) (verified minimization), so no such certificate can beat vartheta. The p1b-w1 'Theorem 1' partition-rank floor has a flagged proof gap and is NOT certified or appended.
- **E5_T3 (reviewed_no_go):** T-3 verified no-go: I_Cbar7(lambda)=1+7lambda+7lambda^2 and I_C5(lambda)=1+5lambda+5lambda^2, so I_Cbar7-I_C5=2lambda+2lambda^2>0 for every lambda>0; positive hard-core / annealed log-partition functionals violate monotonicity Cbar7<=C5 for all lambda>0. All 18 T-3 candidate manifests fail gate v7 (0/18); no T-3 survivor.

No new all-d Θ(C₇) upper bound, corridor move, or survivor was obtained. Workstream statuses excluded from theorems: T-2 6/6 fail v7 (no survivor), T-4 three finite gate-only diagnostics, PO-1b blocked/open, p1b-w1 Theorem 1 proof gap uncertified.

## 4. Reallocation orders for dead sub-teams / residual blockers

PO-1 and PO-2 are closed/refuted; T-1, T-2, T-3 are killed with no survivors; T-4 has only three finite gate-only diagnostics (proof obligations PO-T4a/b/c, no all-d proof); PO-1b is blocked/open. Pod4 witness lab and Pod5 Lean are retained. Residual blockers: (i) no all-d global mechanism below ϑ(C₇) exists; (ii) PO-1b lacks a global C(G), closure/contravariance proof and has 8 inconclusive co-hom tests; (iii) p1b-w1 Theorem 1 partition-rank floor proof gap must be decided or retracted; (iv) T-4's three diagnostics require all-d proofs to become anything more than gate-only; (v) the certified corridor is unchanged: 3.258840066218353 ≤ Θ(C₇) ≤ 3.3176672070940954.

| order | workstream | status | reallocation |
|---|---|---|---|
| ORD2-1 | PO-1 (22 agents) | closed/refuted | 10 → Round-3 fresh task T-5; 6 → retained exact-audit pool; 6 → PO-1b closure audit |
| ORD2-2 | PO-2 (14 agents; 8 p3 agents moved to T-4) | closed/refuted | 10 → T-5; 3 → retained exact-audit pool; 1 → T-4/T-5 support |
| ORD2-3 | T-1 (4) | killed | 2 (`p1b-w1`,`p1b-w2`) → proof-gap audit only; 2 → T-5 |
| ORD2-4 | T-2 (4) | killed (0/6 v7) | 4 → T-5 |
| ORD2-5 | T-3 (4) | killed (0/18 v7) | 4 → T-5 |
| ORD2-6 | T-4 (15) | 3 gate-only diagnostics | `p3-w23`,`p3-w06`,`p3-w18` → PO-T4a/b/c all-d proofs; 5 → T-5; 7 → retained audit/T-5 support |
| ORD2-7 | PO-1b (3) | blocked/open, not survivor | 3 → resolve 8 inconclusive co-hom tests + global definition; else retire |
| ORD2-8 | Pod4 / Pod5 / pod2 support (pod2-vrana,p2-w02,w18,w19,w23) | retained, not dead | Pod4 exact witness verification; Pod5 formalizes only independently surviving claims; pod2 support retained for audit |

Exact agent lists and task statements are in `SYNC_02.json` `reallocation_orders`. No files of other pods or the master map were modified; no commits/pushes were made.

