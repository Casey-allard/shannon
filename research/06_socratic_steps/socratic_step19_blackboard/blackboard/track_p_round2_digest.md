# Track P round-2 digest (lead-verified)

**Verified:** lead re-ran everything with `verify/v_trackp.py`, which shares no code with track_p/.
- m=4 code `track_p/m4_code.txt`: 59 words, 0 conflicts, W = 18,185,404,993.
- T=4 skeleton family `track_p/skel_T4_m12.json`:
  - m=8: 1,101 words, 0 conflicts, rate 367.36830
  - m=12: 6,327 words, 0 conflicts, rate 367.41475
- Best verified: W^{1/m} = 367.4156 at m=64, using products of the m=12 family. That gives Θ(C₇) ≥ 3.2586036, which is BELOW C23.
  The target is 367.549380 per letter.

**Marked skeletons (Track P's construction).** Words have the form g0* l1 g1* … lt gt*, with light letters A/V/H/D and gap marks B or N.
- One finite skeleton set is a code for every m at once.
- Validity is decidable by a two-tape search, and brute force up to m ≤ 2T is complete.

**Trend.**
- W/Z_m falls by about 0.999 per coordinate at m=12→16, which is worse than the kill rate of 0.999575.
- Core efficiency w(K_s)/α_w(Q^s) is 0.990, 0.970, 0.959 for s = 3, 4, 5. That is 45.36 and 45.23 per core position, below the needed 45.549.

**Obstruction: the top relation.**
- Single-pair words at a V/H position j must all use one A/D partner, namely the dominating element of S∖{j}.
- At s=3, the optimum 94,453 needs the partners to form a 3-cycle. Otherwise the cap is 94,005.
- SAT check: for m = 5–8, no relation system pairs every 4-set as a perfect matching. So Lovász-product (2089-type) codes cannot sit on all 4-sets at once.
- CP-SAT: at m=4, "every pattern of size ≤ 3 optimal" together with "4-pattern ≥ 4,321,937" is infeasible.

**Open lead:** pairing rules that split typical patterns into SHORT cycles instead of one long "next element around the cycle" cycle.
**Open number:** α_w(H₆⁴) ∈ [18,185,407,553 (unsaved), 18,233,657,876].
