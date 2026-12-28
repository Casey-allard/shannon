# Move 98 · Partial cosets of the seven-cycle cube

Started 2026-12-27 local time. Active. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [GitHub main history](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. Gemini [G01](G01.md) from 9a9c5fe8f via agy, conversation ef024531-8417-4135-acc3-a31efc431cdd, PID 2390, Codex session 22791. No Wick job. Use GitHub main as the source of truth. Preserve both the equality and strictness questions until a proof resolves one.

**Last result.** [B56](EXTRACTION.md) requires exponential trellis width in every order for an exponential separation. [The extension](DENSITY.md) covers arbitrary dense partial fibers under a product mixture hypothesis. [The graph reformulation](EXTRACTION.md#exact-reformulation-for-unrestricted-supports) reduces the unrestricted problem to an integral biclique cover of nonedges and an alternating matrix on edges.

**Background.** [Move 97](../2026-12-27_move97-localized-extraction/REPLACEMENT.md) closed the proposed repair of the full-line test. In S4 the [exact shift criterion and dense-fiber theorem](FIBERS.md) allow arbitrary partial cosets. With one shared parity, every admissible support already has polynomial complement minrank in characteristic seven. The [triangle](FIBERS.md#one-parity-and-the-remaining-extraction-problem) defeats a global path-sum coloring.

**Next question.** For every sequence of supports $S\subseteq Q^n$ and coefficients $c\in\mathbb F_7^n$ with $\sum_i c_i\nu(y_i-x_i)\ne0$ on every distinct confusable pair, must $\alpha(Q^{\boxtimes n}[S])\ge |S|e^{-o(n)}$ uniformly? Recover G01 and check its construction against B56 and [the multiplicity constraint](EXTRACTION.md#a-necessary-overlap-condition-on-nonedges) before assigning further work. If it supplies no family, work on the equivalent graph problem. Can a graph on N vertices have both representation costs O(log N) and independence at most N^(1−ε) for fixed ε>0? In particular test whether the many zero-label nonedges forced in every large subset can be combined into one large independent set. A low-rank matrix or a bound on cliques alone does not establish this implication.

**Decisions.** A proof reduces the one-parity rate to ordinary quotient capacity. Then address a growing number of checks, tracking the total loss. An exponential counterexample would disprove this extraction strategy. Compare its absolute support rate with the ordinary quotient lower rate before trying to amplify it. An internal separation alone gives no new C7 lower bound. Avoid repeating the quotient square, a finite keyed switch or the scalar small-field searches.

## Evidence

- **M98.1, 2026-12-28 UTC.** [Written proof](FIBERS.md) and [independent finite checks](checks/shifts.py). A separate Codex reviewer verified the full-fiber projection argument and sharpened its coefficient count by grouping rows. Codex reproduced the factorization. The theorem is conditional on average fiber density for the asymptotic conclusion. No numerical corridor change.
- **M98.2.** The one-parity polynomial and the nonzero triangle sum are derived directly in the proof. The triangle explains why an edge label cannot simply be integrated to a global vertex color. Repetition with equal coefficients fails by cancellation.
- **Prior work.** [B48 and the quotient](../2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md), [scalar minrank](../2026-12-23_move11a-s4-qh-minrk-decision/README.md), [keyed blowups](../2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/README.md), [earlier conflict cleaning](../../06_socratic_steps/socratic_step19_blackboard/review/04_stage26_integration_primal_synth.md#L868). The changed premise is actual coupled shifts across partial cosets, with a density cost that can be measured asymptotically.

- **M98.3, written proof independently reviewed.** [Product and trellis extraction](EXTRACTION.md#products-and-cuts). A separate Codex reviewer verified coverage for ambiguous state paths. Nonzero shift constraints survive recombination only when the number of independent conflicting factors is small.
- **M98.4, written proof and local certificate.** [Graph representation](EXTRACTION.md#exact-reformulation-for-unrestricted-supports). A linear number of nonedge bicliques and a linear-rank alternating matrix suffice. The [direct verifier](checks/representation.py) checks every local determinant and the sharp binary example. The reduction preserves exponential separation up to constants in length, with no guarantee on the absolute rate.
- **M98.5, written proof independently reviewed.** [Average fiber density](DENSITY.md). Codex and a separate reviewer checked the local channel entropy identity, the conditional disjointness and the trace decomposition. The reviewer supplied the sharper multiplicity cost. No minimum density or common kernel is assumed.

- **M98.6, written argument.** [Separation counts](EXTRACTION.md#a-necessary-overlap-condition-on-nonedges) use the simultaneous representation, beyond the earlier single-letter Schur biclique enumeration. Every exponentially large subfamily has zero-label nonedges separated in linearly many positions. The exact local check crosses three powers of seven. Pairwise existence leaves the extraction question open.

## Reproduction

From this directory run `python3 -B -W error checks/shifts.py` and `python3 -B -W error checks/representation.py` under the project environment. Run the calibration suite from the root. The proof specifies the controls and the precise missing inference.
