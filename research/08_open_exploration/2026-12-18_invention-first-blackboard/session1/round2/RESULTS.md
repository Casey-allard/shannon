# Round 2 — unverified results ledger (chair)

Status: all claims below are development claims, not yet independently checked or
prior-art checked.  Round 3 is the first check round.  Sources: `lead-U.md`, `lead-P.md`,
`lead-X.md`, `calculator.md`, and the three sceptic notes.

## Lead U — umbrella / Bessel defect

- `W7` (the umbrella weight body of A8) is compact and convex but not a polytope; a PSD
  membership criterion is given via a 7x7 matrix completion.
- Clique-supported vectors `q_K = 1_K` (K a vertex or edge of C7) are extreme points.
- The uniform vector `a*=(1/theta,...,1/theta)` is in W7 and maximizes total weight
  `sum_i a_i = 7/theta`.
- For the explicit n=2 ten-point code C10, **U(C10)=1** (exact, via a nonuniform
  clique-edge family `a^(p)`); its uniform value is `10/theta^2 = 0.9085197228...`.
  The same holds for the n=1 triple `{0,2,4}` (U=1) and one-word `{0}` (U=1).
- `U({(0,2)})=1/4` — a non-saturated code, by Bessel for the nonadjacent pair.
- Localization obstruction: any code containing a word in `K^n` for a fixed clique K has
  U(C)=1; `U=1` can be carried by one unseen codeword, so it gives no size lower bound.
- **Open dispute:** the U sceptic claims U(C)=1 for **every** nonempty code (argument:
  translate C to contain 0^n and use q_{edge}); but the lead's `U({(0,2)})=1/4` and
  `U(A0^n)=1` with rate 3 vs theta already contradict a blanket U=1.  Resolution is
  assigned to Round 3.  (The translation argument is suspect because `U(C)` uses the
  same local weight vector in every coordinate; coordinate-wise translations do not
  preserve W7-optimization in that sense.)

## Lead P — proximity–Fourier and separation density

- Exact diagonal Fourier transform: `P_S(t) = (1/|S|) sum_k p_S(k) prod_i
  (7 1_{k_i=0} + (t-1) lambda_{k_i})`, with coefficient/support-strata triagonal
  identities.  Checked on n=1,2 examples.
- **A-I3 is false**: the two-point code `{(0,0),(2,2)}` has `P=(1+t^2)/2`; an explicit
  maximum 33-point code in G3 has `P=(216+392t+448t^2+33t^3)/1089` with negative
  discriminant.  Exhaustive n=2 enumeration: 1,796,859 codes; complex roots occur for
  sizes 2..8.  Every n=2 code of size >=9 is real-rooted (a threshold theorem).
- Separation density: `p_i(C)<=2/3`, `W(C)<=2n/3`, hence `P_C'(1)>=n/3`; equality
  forces uniform marginals on maximal independent triples; maximum codes have strict
  slack.
- Honest obstruction: real-rootedness/Newton/Hankel inequalities do not constrain
  codes universally (a family of nonnegative polynomials with nonpositive roots
  realizes arbitrary M).

## Lead X — critical-edge census and slicing

- n=2 exact enumeration: 980 labelled maximum 10-codes, 20 orbits, three
  full-symmetry orbits of sizes 392,392,196; **all have `q=(16,16)`** (critical-edge
  census), and all contain the origin after translation: 200 contain the origin.
- C9 alone forces the n=2 row/column profile (seven rotations of 1,1,2,1,2,1,2) and
  hence q=(16,16); escape census N1=32,N2=13.
- n=3: C9 slack is 4, 210 two-sided profiles; A-I1 does not prune sizes.  The explicit
  33-code has q=(73,70,81).  Tight fibres yield maximum (n-1)-codes, a candidate next
  gluing constraint.  Some earlier natural slicing formulas were corrected by the
  sceptic (adjacent-source / close-target terms).
- No exponential-rate quantity was established; q_i>=1 gives no positive private
  fraction lower bound.

## Cross-checks already done by the calculator/sceptics

- 980-code census agrees between calculator and Inventor A.
- A-I4 (uniform umbrella) is true; A-I1 and A-I3 checks on the explicit 10-code.
- Fourier identity verified numerically to 1e-15; C2 defect 2/3 for {0,1,3}.
- Sceptic P supplied the 25-word n=3 counterexample to A-I3 (same phenomenon as the
  33-code; see lead-P for the maximum-code version).
