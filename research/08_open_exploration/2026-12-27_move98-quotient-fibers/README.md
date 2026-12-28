# Move 98 · Partial cosets of the seven-cycle cube

Started 2026-12-27 local time. Active. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [GitHub main history](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. No outstanding Gemini or Wick jobs. Use GitHub main as the source of truth. Preserve both the equality and strictness questions until a proof resolves one.

**Last result.** [Move 97](../2026-12-27_move97-localized-extraction/REPLACEMENT.md) closed the proposed repair of the full-line test. In S4 the [exact shift criterion and dense-fiber theorem](FIBERS.md) allow arbitrary partial cosets. With one shared parity, every admissible support already has polynomial complement minrank in characteristic seven. The [triangle](FIBERS.md#one-parity-and-the-remaining-extraction-problem) defeats a global path-sum coloring.

**Next question.** For every sequence of supports $S\subseteq Q^n$ and coefficients $c\in\mathbb F_7^n$ with $\sum_i c_i\nu(y_i-x_i)\ne0$ on every distinct confusable pair, must $\alpha(Q^{\boxtimes n}[S])\ge |S|e^{-o(n)}$ uniformly? Codex should attack the extraction implication using the actual allowed differences. Give Gemini [G01](G01.md) for the opposite construction after checking the current revision and the two prior-art indexes. A low-rank matrix or a bound on cliques alone does not establish this implication.

**Decisions.** A proof reduces the one-parity rate to ordinary quotient capacity. Then address a growing number of checks, tracking the total loss. An exponential counterexample would disprove this extraction strategy. Compare its absolute support rate with the ordinary quotient lower rate before trying to amplify it. An internal separation alone gives no new C7 lower bound. Avoid repeating the quotient square, a finite keyed switch or the scalar small-field searches.

## Evidence

- **M98.1, 2026-12-28 UTC.** [Written proof](FIBERS.md) and [independent finite checks](checks/shifts.py). A separate Codex reviewer verified the full-fiber projection argument and sharpened its coefficient count by grouping rows. Codex reproduced the factorization. The theorem is conditional on average fiber density for the asymptotic conclusion. No numerical corridor change.
- **M98.2.** The one-parity polynomial and the nonzero triangle sum are derived directly in the proof. The triangle explains why an edge label cannot simply be integrated to a global vertex color. Repetition with equal coefficients fails by cancellation.
- **Prior work.** [B48 and the quotient](../2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md), [scalar minrank](../2026-12-23_move11a-s4-qh-minrk-decision/README.md), [keyed blowups](../2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/README.md), [earlier conflict cleaning](../../06_socratic_steps/socratic_step19_blackboard/review/04_stage26_integration_primal_synth.md#L868). The changed premise is actual coupled shifts across partial cosets, with a density cost that can be measured asymptotically.

## Reproduction

From this directory run `python3 -B -W error checks/shifts.py` under the project environment. Run the calibration suite from the root. The proof specifies the controls and the precise missing inference.
