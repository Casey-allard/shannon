# lq-p2-w18 — Subgroup-quotient discrete codes Z_7^11 / H (d=11)

**Task:** task-23, tree=tree-cf3b9aaf4be9b9c1, pod=pod2_torus_highd.
**Assignment:** `Z_7^d / H` in d=11, target M >= 440,246 (must beat certified baseline 3.2588407547461085).
**Outcome:** NO record-beating quotient code found. Best exact verified quotient code:
**M = 235,298 = 2*7^6** (`k=6`, rate 235298^(1/11) = 3.07843), from an exhaustive-alpha-2
certificate. Threshold 440,246 is not reached; full obstruction numbers below.

## Formulation
C = union_{r in I} (r+H), H k-dim F7-subspace of F7^11, B={-1,0,1}^11.
Zero-conflict on C7^{boxtimes 11} iff (1) H ∩ B = {0} and (2) I is independent in
Cay(G, F\{0}), G=F7^11/H, F = pi(B) = image of the cube, |C|=|I|*7^k.
Thresholds: k=4 -> |I|>=184; k=5 -> |I|>=27; k=3 -> |I|>=1284; k=6 -> |I|>=4 (|H|=117649);
k=7 would need |I|=1 but is impossible: 7^7=823543 > theta(C7)^11 ~ 535,9xx, so no
7-dim H with H∩B={0} exists by alpha(C7^11) <= theta(C7)^11.

## Structural facts obtained
- **k=6 existence (new).** Valid H (H∩B={0}) with dim 6 EXIST. Equivalently 11 "dissociated"
  columns in F7^5 with no nontrivial {-1,0,1} relation; found by greedy ternary-sum-set growth
  (`probe_dissociated.py`, first trial). For n=4 (7-dim H) greedy stalls at 10 columns (consistent
  with the theta obstruction). So k=6 is the largest realizable quotient.
- **k=6 is nearly complete.** For the explicit H=ker(P) with
  P columns = decode(VS), VS=[4677,3806,6337,5282,13621,1475,358,3511,5966,15429,10873]:
  |G|=16807, |F|=16723, complement A=G\F has size 84 (all nonzero), so the allowed-difference
  Cayley graph has degree 83. Exhaustive enumeration over A: **0 triangles and 0 four-cliques**
  (with 0 as base point; translation invariance covers all independent sets). Therefore
  **alpha = 2** and max code size for this H is **2*7^6 = 235,298**.
- Hyperplane family: any valid k=6 H built from 10 dissociated columns in a hyperplane
  U~F7^4 plus one column w outside has T=S_10=U (all 10 found have |T|=2401) and
  F=U u (w+U) u (-w+U), three cosets of U; quotient coordinates give alpha <= alpha(C7)=3,
  M <= 3*7^6 = 352,947 (not reached as a valid H here; structural bound).
- **k=5 (most promising by threshold):** valid H are common (~8/17 random 5x11 matrices:
  H∩B={0}). For 8 sampled H: |F| = 82,499..99,045 of |G|=117,649 (density 0.70..0.84),
  random-order greedy |I| = 6..9 (all exact-checked independent; best M_greedy = 151,263 at
  |I|=9, trial 4 in k5_probe_output.jsonl). Need |I|>=27; first-moment random-graph estimate
  for alpha is ~15-16, Hoffman bound via FFT of 1_F is 3,773..7,435 (vacuous). No local-search
  to 27 was completed before hard stop.
- **k=4:** random valid H: |F|=158,503..168,803, greedy |I|=48..53 (best M_greedy=127,253),
  Hoffman bound ~101,372 (vacuous). Need |I|>=184. Block-folded example H=span{(2,1) blocks}
  has |F|=64,827 but F = F7^4 x {-1,0,1}^3, so alpha <= alpha(C7^3)=33 (M<=79,233).
- **k=3:** block example |F|=83,349, greedy |I|=239 (M=81,977); need 1284. k=2 block
  |F|=107,163, greedy |I|=2048 (M=100,352); need 8978.

## Exact certificates and verification (d=11, k=6)
- `witness_k6_M235298.json` : explicit 235,298 points in Z7^11, sha256
  `718a82ead4c09da08738302d2ac29d79967efc2defdf2d8f8244f0c69d816178` (8,235,813 bytes).
- `certificate_k6.json` : P (5x11), H basis (6x11), I={0,564}, F_size=16723, A_size=84,
  exhaustive triangle count 0, 4-clique count 0, claimed_M=235298.
  sha256 `7161f65beaade82b4f42a74cdf0dc132008077c7247ab0c86bc7d6bce140d7a3`.
- `certificate_k6_receipt.json` : hashes + checks.
- `verify_materialized.py` -> `verify_materialized.json`: exact check on the explicit points:
  count/distinct/range OK; every point maps under P to {0,564}, exactly 117,649 each;
  H∩B={0} (P b != 0 for all nonzero b in B); pairwise rep differences avoid F.
  Since any x-y in B would map to F and (I-I)∩F={0} implies equal labels, then x-y in H∩B={0};
  hence explicit points are zero-conflict. **zero_conflict_proved: true**.
  Bound check: M=235298 does NOT beat baseline; threshold_d11=440246; root_float=3.0784275.
- Shared tool `tools/pod2_exact.py verify_discrete` on the 8.2MB witness: kdtree periodic run
  was attempted with a 40s bound and did not finish (d=11 > bitset d<=10 cutoff, pair method
  n<=6000 cutoff; no method completed within bound). Algebraic exact checks above are the
  certificate. (Method limitation noted, not a pass.)

## Commands (all with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP/OPENBLAS/MKL_NUM_THREADS=1
and /opt/homebrew/opt/python@3.15/bin/python3 -B -W error)
- `probe_random.py 4 4 101` -> random k=4 F_size ~158k-165k, greedy 48-52.
- `probe_k5.py > k5_probe_output.jsonl` -> k=5 valid rate 8/17, |F|, greedy, Hoffman.
- `probe_spectrum.py` -> FFT spectrum/Hoffman for k=4 H (random & block).
- `probe_dissociated.py` -> n=4 best_len 10; n=5 found 11 dissociated columns in 0.24s.
- `k6_build.py` -> P, |F|=16723, greedy |I|=2 M=235298, spectrum lam_min=-70.446, Hoffman 70.50.
- `k6_clique.py` -> |A|=84, exhaustive 4-cliques = 0.
- `build_certificate_final.py` -> certificate_k6.json, witness_k6_M235298.json, receipt.
- `verify_materialized.py` -> verify_materialized.json (zero_conflict_proved true).
- `probe_long_dissoc.py` -> max greedy dissociated length 12 in F7^5; S_11=16541..16701
  on trajectories (so alpha gains from long prefixes limited).
- `k6_find10.py`, `k6_hyper2.py`, `probe_structured.py`, `k6_search.py` -> supporting negative probes.

## Conclusion
Best exact verified quotient code: **M=235,298 (k=6, d=11)**, rate 3.07843 < baseline 3.25884075.
Record threshold 440,246 NOT reached. k=6 must have |I|>=4, but explicit valid H has alpha=2
(exhaustive); hyperplane family caps at alpha<=3. k=5 is the plausible route (need |I|>=27 vs
greedy 9 / random estimate ~15); k=4 needs |I|>=184 vs greedy 53. No quotient record.
