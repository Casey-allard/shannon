# PO-2 partial artifacts — `p1a-w1` (search stopped by lead)

**Status: PARTIAL / SEARCH STOPPED.** Per the lead's Round-2 update, PO-2 (`P2-W22-MS-QUAD-47`) is refuted by Vrana co-homomorphism monotonicity under gate v7 (`P6 <= Kbar_3` but φ(P6)=201/61 > 3=φ(Kbar_3)); PO-2 searches are cancelled. No further PO-2 search was performed after that message. The independent refutation audit is in `runs/round2/refutation_audit/p1a-w1/`.

## What was already done before the stop

- `probe_exact.py` — exact rational KKT support-enumeration solver for `q_t(G)=min_{x∈Δ} x^T(I+tA_G)x`, `t=4/7` (Fraction arithmetic; all nonempty supports; singular KKT count printed).
- `explore_small.py` / `explore_small_out.txt` — all unlabeled graphs up to n=5 (1,2,4,11,34) with exact `q_t`; exact list of tight graphs (`q=1/alpha`); floating screen of all unordered pairs (1326) with product sizes ≤25 found no ratio below 1 (floating screen only, not a proof).
- `probe_n6.py` / `probe_n6_out.txt` — all 156 unlabeled graphs on n=6; exact `q_t` (0 singular KKT supports); 59 tight graphs; self-products up to 36 vertices checked for supermultiplicative α via `scipy.optimize.milp`; none found.
- `probe_tight_pairs.py` / `probe_tight_pairs_out.txt` — partial pairwise α-supermultiplicativity check among tight graphs n=2..6 (killed at ~2000/3321 pairs when the STOP order arrived; no supermultiplicative pair printed in the completed prefix).

## Already-verified side observation (exact, saved in `partial_counterexample.json`)

Independent of the monotonicity refutation, the candidate's global **strong-product submultiplicativity also fails**, with exact rational witness:

- `G = C5[Kbar_2]`: blow-up of the 5-cycle replacing each vertex by an independent pair (10 vertices, 20 edges).
- Exact KKT enumeration over all `2^10-1 = 1023` nonempty supports (0 singular): `q_{4/7}(G)=1/4`, so `φ(G)=4`.
- `G ⊠ G` has 100 vertices. The set `{((t,2t) lifted by all four fibre choices) : t∈Z5}` is an explicit independent set of size **20**; for `x` uniform on it, `x^T M_{G⊠G} x = 1/20`.
- Since `1/20 < 1/16 = q(G)^2` (i.e. `16 < 20`), `q_t(G⊠G) < q_t(G)^2` and `φ(G⊠G) ≥ 20 > 16 = φ(G)^2`: submultiplicativity fails. (No claim about the exact value of `q_t(G⊠G)` beyond this upper bound is made.)

This is left only as a partial PO-2 record; the authoritative Round-2 disposition of `P2-W22-MS-QUAD-47` is the lead's gate-v7 monotonicity refutation verified in `runs/round2/refutation_audit/p1a-w1/`.
