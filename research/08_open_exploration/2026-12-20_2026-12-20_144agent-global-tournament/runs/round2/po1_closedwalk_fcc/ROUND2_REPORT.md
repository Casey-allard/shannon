# PO-1 ROUND 2 REPORT — global tensor closure of `P2-W04-CLOSEDWALK-FCC`

**Workstream:** PO-1 (ORD-7) · **Lead:** `p2-w04` · **Tree:** `c5f2cc0dd3e255de` · **Task:** `task-13` · **Date:** 2026-12-20
**Verdict:** **REFUTED / KILLED** — proof-level counterexamples, exact arithmetic. **No proof-verified survivor. Θ(C₇) corridor unchanged.**
**Stop order:** root `ROUND2_REDIRECT.md` (19:20 EST, gate v7). No closure-search after STOP.

## 1. Frozen object
$N(G)=I+A_G$, $c_j(v,G)=((N(G))^j)_{vv}$, $w_v(G)=c_4^3 c_5^{-2.23}$,
$C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap\operatorname{STAB}(G)^\circ$,
$\varphi(G)=1/\max_{b\in C(G)}\min_v b_v$.
Round-1 files in `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` were **not modified**; gate v7 was rerun on a private copy.

## 2. Gate v7 failure (Vrana P4 / co-homomorphism monotonicity)
`2026-12-20-v7` returns `passed=false` with exactly four failed checks (`contrib/p2-w04/v7_recheck/gate_result_v7.json`):

| check | observed | required |
|---|---|---|
| `gate0.monotonicity.P3_le_Kbar_2` | φ(P3)=**2.4369773604518072**, φ(K̄2)=2 | P3 ≤ K̄2 |
| `gate0.monotonicity.C4_le_Kbar_2` | φ(C4)=**2.068510089292281**, φ(K̄2)=2 | C4 ≤ K̄2 |
| `gate0.monotonicity.P6_le_Kbar_3` | φ(P6)=**3.373720863910995**, φ(K̄3)=3 | P6 ≤ K̄3 |
| `gate0.monotonicity.P6_le_C7` | φ(P6)=**3.373720863910995**, φ(C7)=**3.278602262107158** | P6 ≤ C7 |

Exact complement-homomorphisms (edge-verified): `P3≤Kbar_2` `[0,0,1]`; `C4≤Kbar_2` `[0,0,1,1]`; `P6≤Kbar_3` `[0,0,2,2,1,1]`; `P6≤C7` `[0,0,4,4,2,2]` (identity on 0..5 also valid). Exact certificates: `21^223>729^100`, `61^223>21^300`, `19^300·7^223·4^100 > 5^100·9^300·17^223`. Also verified `P3≤C4`, `P3≤Cbar7`.

## 3. Tensor closure is FALSE: `C(G)⊗C(H) ⊄ C(G⊠H)`

| pair | agents | witness | independent set / weight |
|---|---|---|---|
| C7⊠C7 | p2-w11, p2-w08, p2-w07, pod1-limits | b=c=(H,L,L,L,L,L,H), L=2(w−1), H=5−4w, w=19³/51^{2.23}, 1<w<6/5; b/w explicit edge-cover λ_{06}=6/w−5, λ_e=1−1/w, Σλ=1 | J size 10; H²+4HL+5L² = **1+4(w−1)² = 1.01824017 > 1** |
| C7⊠C7 | p2-w05, p2-w06, p1a-addcomb | exact rational b=(27/200,73/100,73/100,27/200,27/200,27/200,27/200) (rotation variants); μ sum 427/400<w | I size 10; **40729/40000 = 1.018225 > 1** |
| C9⊠C9 | p1f-w2 | b=(2w₀/9)·1₉, α(C9)=4, w₀<9/8 | J size 18; **(8/9)w₀² = 1.01299219 > 1** (exact `8^50·6859^100 > 9^50·51^223`) |
| C17⊠C17 | p2-w04 | b=c=(1/8)·1₁₇; α(C17)=8; exact `(16·19³)^100 ≥ 17^100·51^223` ⇒ s≥17/16 and b/w∈QSTAB° | I size **68**; **68/64 = 17/16 = 1.0625 > 1** |

In every case $b\otimes c\in C(G)\otimes C(H)$ but $b\otimes c\notin STAB(G\boxtimes H)^\circ$, hence not in $C(G\boxtimes H)$.
Lead's exact C17 witness: `contrib/p2-w04/counterexample_c17.py` → `output_c17.json` (68 points, 0 bad pairs). Lead independently audited the p2-w11 C7 algebra and the pod1-limits/p2-w02 exact certificates (`contrib/p2-w04/audit_team_refutations.py` → `output_audit.json`).

## 4. Other Vrana axioms also fail
- **P4 pullback (p2-w02, p2-w09):** uniform $b=c\mathbf1_7\in C(C_7)$ pulled back along $\bar P_6\to\bar C_7$ fails $C(P_6)$: weighted QSTAB sum over independent $\{0,2,5\}$ = **1.029011936856 > 1** (exact certificate). Point-mass witness: $e_0\in C(C_7)$ but $e_0\notin C(P_6)$ since $w_{P_6}(0)=0.820689<1$; $F(P_6,\delta_0)=0.285092848>0=F(C_7,\delta_0)$.
- **P3 disjoint union (p2-w02, p2-w09):** φ(P6)+φ(K2)=**4.373720863911** > φ(P6⊔K2)=**4.319778510637** (defect 0.053942353274); p2-w09 residuals −0.022198523 bits (C7⊔Cbar7), −0.014740037 bits (C5+C7).
- **P2 chain rule (p2-w09):** G=C5,H=K2,P=δ_{(0,0)}: product F=0 vs F(C5,δ)=0.029480073, I=0; second P2 inequality fails by +0.029480073 bits.
- **Normalization/range (p2-w09):** $F(\overline{C_7},\delta)=0.044397047>0=H(\delta)$; exact sign certificate $c_4^{300}<c_5^{223}$; similarly C5,C4,Pet,P6.
- P1 concavity holds; insufficient.

## 5. Team contributions (scan at report finalization)
`submission.json` present: `p1a-addcomb`, `p1a-w3`, `p1f-w2`, `p2-w04`, `p2-w05`, `p2-w06`, `p2-w08`, `p2-w09`, `p2-w11`, `pod1-limits`.

- **p1a-addcomb** — refuted: C7 tensor counterexample (b in Q(w), mass polynomial >1 exact).
- **p1a-w3** — exploratory (`explore.py`, `explore_round2.out`, submission).
- **p1f-w2** — refuted: co-hom exact values + C9 uniform tensor counterexample; own ROUND2_REPORT.
- **p2-w01** — vertex enumeration/exploratory; 1378 pairs / 90100 tests, hits=[]; no submission.
- **p2-w02** (support; `runs/round2/pod2_vrana/contrib/p2-w02` + `refutation_audit`) — P4 pullback, P3 disjoint-union, reduction φ=max(α,τ(1/w)).
- **p2-w03** — exploratory scripts only (`work/`), no submission.
- **p2-w04** (lead) — C17 tensor counterexample, independent audits, v7 rerun, KILL_ADDENDUM + report.
- **p2-w05** — refuted: exact rational C7 witness 40729/40000>1.
- **p2-w06** — refuted: C7 rational witness, structural reduction (D_w, QSTAB° tensor-closed; failure in STAB° intersection).
- **p2-w07** — C7 tensor witness b=(a,s,s,s,s,s,a), c=shift₃(b), 1+4(w−1)²>1; no submission.json at scan.
- **p2-w08** — refuted: C7 witness b*, 1+4(w−1)²>1; submission/README/output.
- **p2-w09** — refuted: P1–P4 witness set (P4 e0 pullback, P3, P2, normalization); key lemma max_{b∈C(G)} b_v=min(1,w_v).
- **p2-w10** — C7 rational counterexample script; no submission.json; `__pycache__` present in its contrib dir (hygiene note).
- **p2-w11** — refuted: exact algebraic C7 witness, 1+4(w−1)²>1; independently audited.
- **pod1-limits** — refuted: P4 monotonicity violations + direct C7 tensor counterexample.
- **p3-w04,w05,w09,w11,w13,w16** — exploratory scripts only; **p3-w07,p3-w10** no files; no proof-level claims recorded at scan.

No agent claimed a surviving all-graph proof. No new Θ(C₇) bound.

## 6. Key paths and hashes (sha256)
- Round-1 frozen: `manifest.json e6f3080c…`, `evaluate.py e2cc487d…`, `output.json 3fd5f7de…`.
- Lead: `contrib/p2-w04/counterexample_c17.py 45c52fca…`, `output_c17.json e38b792b…`, `audit_team_refutations.py c617bae3…`, `output_audit.json 25535357…`, `v7_recheck/gate_result_v7.json 82f607b4…`.
- Team: p2-w11 `verify_counterexample.py 95bbfd34…`; p2-w05 `exact_counterexample.py 8f6ede1c…`; p2-w08 `verify_counterexample.py 03b4213c…`; p2-w09 `script.py eead58bf…`; pod1-limits `script.py f25f3e55…`; p1f-w2 `script.py 2e3e01f1…`; p2-w06 `script.py b7605cc8…`; p2-w07 `verify_counterexample.py 0e16dc70…`; p2-w10 `verify_counterexample.py f72f80b6…`; p1a-addcomb `verify_po1_counterexample.py de66e364…`.
Full hash table in `ROUND2_REPORT.json`.

## 7. Deliverables
- `ROUND2_REPORT.json`, `ROUND2_REPORT.md` (this file)
- `KILL_ADDENDUM.json`, `KILL_ADDENDUM.md`
- `contrib/p2-w04/`: `submission.json`, `README.md`, `counterexample_c17.py`, `output_c17.json`, `audit_team_refutations.py`, `output_audit.json`, `search_closure.py`, `v7_recheck/gate_result_v7.json`
- `runs/round2/refutation_audit/contrib/p2-w04/`: `script.py`, `output.json`, `README.md`, `submission.json`
- Shared task `task-13`: marked complete with refutation.
