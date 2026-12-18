# Where Θ(C₇) stands after Step 19 (plain-language summary, 2026-12-15)

The technical write-up is `r7_tight_fill.md` (§0–13, reviewed in §11). This file is the summary.

## The question

The 7-cycle's Shannon capacity Θ(C₇) lies between 3.2588 (the best code ever found) and
ϑ(C₇) = 3.3177 (Lovász's bound). Either answer would be new mathematics:
- **A:** Θ = ϑ, so Lovász's bound is exact;
- **B:** Θ < ϑ, so some new invariant beats Lovász on C₇.

C₅ was settled in 1979 by a "finite coincidence": one code of 5 words in C₅², plus √5 squared being an
integer.

## What we proved this session

1. **No finite proof of Θ = ϑ built from C₇ and its relatives (R7, R8).**
   - **What it covers:** any finite set of exact relations between disjoint unions of powers of C₇, its
     complement, C₅, G₂₇, Kneser, Paley or perfect graphs, with or without multipliers.
   - **Statement:** no such set can prove Θ(C₇) = ϑ(C₇).
   - **Reason, which is Galois theory:** ϑ(C₇) is a cubic number with a second positive conjugate, 1.274.
     That conjugate defines a curve that every such relation must respect, and the curve dips below ϑ.
   - **Why C₅ was different:** √5's only conjugate is −√5, so its curve is trivial and a finite proof could
     exist.
2. **Adding "gadgets" mostly doesn't help either (R9–R11).**
   - Gadgets are graphs that aren't vertex-transitive, such as the 42-vertex subgraphs of C₇⊠C₇ that keep
     the full ϑ. We built a new invariant from ϑ and its Galois conjugate: the "Galois entropy", and its exact
     version the "Galois affinity".
   - It shows that finite certificates still fail, to all orders, as long as:
     - each right-hand piece contains at most one "non-proportional" gadget; and
     - the gadgets pass a Galois sign test ("admissible").
3. **Supporting results.**
   - The ϑ-cores are genuinely new objects: their fractional clique cover is 12, against 12.25 for C₇⊠C₇.
   - They cannot be built exactly from powers of C₇.
   - Gadgets used on one side only can be eliminated.
   - The 2-zone H₆ code record is 367.453 per letter. That is below C23 and does not decide anything.

## What it means

- **If Θ(C₇) = ϑ(C₇) is true,** its proof cannot be a finite combinatorial identity among C₇-like graphs, as
  C₅'s was. It must be either:
  - a genuinely infinite argument, such as a sequence of codes approaching ϑ (no existence method yet can
    tell C₇ apart from G₂₇, where ϑ is known to be beaten); or
  - a finite identity that uses exotic gadgets in exactly the ways left open below.
- **The two branches meet in one object.** A monotone "derivation" at ϑ that lowers C₇ is a first-order
  Θ < ϑ object. Showing it exists on *all* graphs would close every finite route to Θ = ϑ. This is a boundary
  case of Tobias Fritz's Vergleichsstellensatz theory that, as far as we found, is open in the literature.
- **On Θ < ϑ:** the only known way to beat ϑ (Haemers on G₂₇) needs every non-adjacent pair to look alike.
  C₇ provably has two kinds of non-adjacent pair, so any proof of Θ < ϑ needs something structurally new.

## What is genuinely open (finite routes to Θ = ϑ)

1. Right-hand products of two or more non-proportional gadgets, for example two 42-vertex cores.
2. Gadgets that fail the Galois sign test.
3. Gadgets whose number fields don't embed compatibly.

Plus the infinite routes, which nothing here rules out.

## Honest bottom line

- Θ(C₇) is not solved. The bounds 3.2588 ≤ Θ ≤ 3.3177 are unchanged.
- What changed: we now know, as theorems, why it can't be closed the way C₅ was, and exactly which narrow
  doors remain for a finite proof that ϑ is the answer.
- Those theorems (R7–R11) look publishable as structure results in their own right, independent of the
  final answer.
