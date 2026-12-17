# BUBBLE TRELLIS PROBE (2026-12-17)

Recommendation from 2026-12-17: use the six relative offsets around x as six tones, the 15 two-of-six chords as transition labels, and compute the chord-lift automaton's Perron/zero-error rate.

## Formalization tried

1. At a state x∈Z7 the six other vertices x±1,x±2,x±3 are the six tones; a chord is a 2-subset of these. The one-step chord channel has vertices the 15 chords, and two chords confusable when they share a tone. This is exactly the Johnson graph J(6,2), already computed: degree 8, spectrum 8,2⁵,−2⁹, α=3, Hoffman/θ=3. So the state-free 2-of-6 chord channel has **zero Lovasz gap and Θ=3**.
2. A degenerate stateful lift: state (x,c), c={a,b}, moves to (x+d,c) for d∈c (emits d) staying in the same chord component. That is a Cayley digraph with step set c on Z7; every vertex has outdegree 2, so its spectral radius is exactly 2 (constant eigenvector; for the difference-one chord also 2cos(π/7) at k=1 but k=0 gives 2) < 3.25884. It is not the leader.
3. The nondegenerate zero-error trellis framework is the Stage 17 synchronized-confusion product (A ⊠conf A; no diverged walk from (root,root) to (root,root)). Prior Stage 17 trellises reach ρ=√10 (8 states), 3.16823 (async 9·len2+33·len5), 3.18199 (9·len2+367·len7), and the best 34-state hole-punched automaton 3.2144680 — below the 3.25884 frontier. The Bell relation does not by itself produce a state-splitting rule that exceeds these; any candidate needs new state transitions.

## Reading

The direct Beat-theta-free interpretation of Bell 2-of6 in a trellis is exactly the already-known J(6,2). That graph is theta-tight in both the graph and its complement. So the bubble-trellis proposal needs a *non-translation-invariant state* (a memory that tracks deferred chord conflicts). The one obvious memory (stay inside the chosen chord) gives <1.81. A new state-splitting design is therefore the next needed object.

Checks: `checks/bubble_trellis_channel_check.py`.
