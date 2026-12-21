# p2-w02 — independent refutation-audit reproduction (PO-1 / P2-W04-CLOSEDWALK-FCC)

**Agent:** `p2-w02` · **Pod:** `pod2_vrana` · **Round 2**, task from `ROUND2_REDIRECT.md`.
**Object:** frozen Round-1 candidate `P2-W04-CLOSEDWALK-FCC` with `N=I+A_G`, `c_j(v,G)=((N)^j)_{vv}`, `w_v=c4^3 c5^{-2.23}`, `C(G)=D_w QSTAB(G)^o ∩ STAB(G)^o`, `phi(G)=1/max_{b∈C(G)} min_v b_v`.
**Verdict:** `refuted` — the two assigned co-homomorphism monotonicity violations are independently reproduced with exact Decimal values, explicit edge-verified homomorphism maps, and exact integer certificates.

## 1. `P3 <= Kbar_2` violation

- Co-homomorphism certificate: `\bar{P3} -> \bar{Kbar_2}=K2` given by `0->0, 2->1, 1->0`. `\bar{P3}` has exactly the edge `{0,2}` (P3 is the path `0-1-2`), which maps to the edge `{0,1}` of K2; isolated vertex 1 maps to 0. All edges verified in `output.json` (`hom_verified_all_edges: true`).
- Exact values: `w_P3(0)=w_P3(2)=9^3·21^{-223/100}=0.82068878950488356…`; P3 is perfect with max independent set `{0,2}`, so `phi(P3)=1/w_P3(0)+1/w_P3(2)=2.43697736045180725…`. For edgeless `Kbar_2`, `w=1`, `phi(Kbar_2)=2` exactly.
- Violation: `phi(P3)-phi(Kbar_2)=0.43697736045180725… > 0`, contradicting P4 monotonicity `phi(H)<=phi(G)` for `H<=G`.
- Exact integer certificate for `phi(P3)>2`: `w_P3(0)<1 ⇔ 9^3<21^{223/100} ⇔ 9^300 < 21^223`, which is **TRUE**.

## 2. `P6 <= C7` violation

- Co-homomorphism certificate: `\bar{P6} -> \bar{C7}` given by `0->0, 1->0, 2->4, 3->4, 4->2, 5->2` (P6 vertices 0-1-2-3-4-5). All 10 complement edges verified in `output.json` (`hom_verified_all_edges: true`).
- Exact closed-walk counts: `c4(P6)=[9,18,19,19,18,9]`, `c5(P6)=[21,46,51,51,46,21]`; `c4(C7)=[19]*7`, `c5(C7)=[51]*7`. Hence `w_P6(0)=9^3·21^{-223/100}=0.82068878950488356…`, `w_P6(2)=w_C7=19^3·51^{-223/100}=1.06752808672514894…`.
- P6 (perfect) has max-weight independent set `{0,2,5}` for weights `1/w`: `phi(P6)=2/w_P6(0)+1/w_P6(2)=3.37372086391099534…`. C7 is regular vertex-transitive with `χ̄_f(C7)=7/2`, so `phi(C7)=7/(2 w_C7)=3.27860226210715832…`.
- Violation margin `phi(P6)-phi(C7)=0.09511860180383703… > 0`.
- Exact integer certificate: `2/w0+1/w2 > 7/(2w2) ⇔ w2/w0>5/4 ⇔ (19/9)^3(7/17)^{223/100}>5/4 ⇔ 19^300·7^223·4^100 > 5^100·9^300·17^223`, which is **TRUE**.

## 3. Files / reproduction

- `script.py` — self-contained deterministic reproduction (80-digit Decimal, exact integer arithmetic; does not import any other evaluator); writes `output.json`.
- `output.json` — exact captured values, hom maps, edge verification booleans, exact integer certificates.
- `README.md` — this note.
- `submission.json` — Round-2 submission metadata (`status: "refuted"`).

Reproduce: `cd` here and run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`. No `__pycache__`, no Round-1 files modified, no commits.

My earlier full PO-1 support artifacts (P4 corner-vector counterexample, P3 disjoint-union witness, small-graph φ table) remain finalized in `runs/round2/pod2_vrana/contrib/p2-w02/`.
