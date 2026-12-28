# Move 98 · Partial cosets of the seven-cycle cube

Started 2026-12-27 local time. Active. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [GitHub main history](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. No active Gemini or Wick jobs. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth. [Evidence](#evidence) · [Reproduction](#reproduction)

**Last result.** [Product construction](PRODUCT.md) settles all six B57 tests. One parity permits fixed positive bias in every length for the theta relaxation. [Exact shift equations](BALANCE.md) exclude equal treatment of the six nonzero residual shifts at any biased letter. The gap is realizing actual words at the required rate.

**Live mechanism.** Use [the induced graph bound](SUPPORT.md) on actual one-check supports. Persistent marginal bias at the quotient theta rate requires exponentially large theta of the complement of the induced graph. This test retains adjacency of actual words. It also handles omissions of letters quantitatively.

**Next question.** Is $\log\vartheta(\overline G)=o(n)$ uniformly for one-check supports of length $n$? Codex should try to control the negative sums of twisted Gram matrices using both low alternating rank and the nonedge biclique cover. The triangle rules out assuming positivity. A competing construction must meet both graph costs and exhibit a PSD witness, beyond G01's exponential degree.

**Decisions.** A subexponential bound forces marginal uniformity, then pursue joint support constraints. An exponential family refutes uniform extraction on an induced subset. Check its absolute rate before treating it as an equality candidate. The generic encoding alone has root at most two. Reopen the diagonal question only with a new constraint inherited by actual near-rate codes. Neither branch by itself gives the exact capacity.

## Evidence

- **M98.1, 2026-12-28 UTC.** [Written proof](FIBERS.md) and [independent finite checks](checks/shifts.py). A separate Codex reviewer verified the full-fiber projection argument and sharpened its coefficient count by grouping rows. Codex reproduced the factorization. The theorem is conditional on average fiber density for the asymptotic conclusion. No numerical corridor change.
- **M98.2.** The one-parity polynomial and the nonzero triangle sum are derived directly in the proof. The triangle explains why an edge label cannot simply be integrated to a global vertex color. Repetition with equal coefficients fails by cancellation.
- **Prior work.** [B48 and the quotient](../2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md), [scalar minrank](../2026-12-23_move11a-s4-qh-minrk-decision/README.md), [keyed blowups](../2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/README.md), [earlier conflict cleaning](../../06_socratic_steps/socratic_step19_blackboard/review/04_stage26_integration_primal_synth.md#L868). The changed premise is actual coupled shifts across partial cosets, with a density cost that can be measured asymptotically.

- **M98.3, written proof independently reviewed.** [Product and trellis extraction](EXTRACTION.md#products-and-cuts). A separate Codex reviewer verified coverage for ambiguous state paths. Nonzero shift constraints survive recombination only when the number of independent conflicting factors is small.
- **M98.4, written proof and local certificate.** [Graph representation](EXTRACTION.md#exact-reformulation-for-unrestricted-supports). A linear number of nonedge bicliques and a linear-rank alternating matrix suffice. The [direct verifier](checks/representation.py) checks every local determinant and the sharp binary example. The reduction preserves exponential separation up to constants in length, with no guarantee on the absolute rate.
- **M98.5, written proof independently reviewed.** [Average fiber density](DENSITY.md). Codex and a separate reviewer checked the local channel entropy identity, the conditional disjointness and the trace decomposition. The reviewer supplied the sharper multiplicity cost. No minimum density or common kernel is assumed.

- **M98.6, written argument.** [Separation counts](EXTRACTION.md#a-necessary-overlap-condition-on-nonedges) use the simultaneous representation, beyond the earlier single-letter Schur biclique enumeration. Every exponentially large subfamily has zero-label nonedges separated in linearly many positions. The exact local check crosses three powers of seven. Pairwise existence leaves the extraction question open.

- **M98.7.** [G01](G01.md) via Gemini Neon High on 9a9c5fe8f returned boundary examples. [The checked results](BOUNDARIES.md) include the exponential-degree family, diamond estimate and line ceiling. The example's independence ratio is exactly one half. Codex also ruled out a direct norm graph by its large nonedge cover cost. No probabilistic impossibility claim from the reply is assumed.
- **M98.8.** [Quotient face](FACE.md) with exact rank and deletion certificates. A separate Codex reviewer derived the quantitative weighted stability estimate. Codex verified the finite ranks, constructed the positive spectrum and adapted the Stage 26 argument to all powers.
- **M98.9.** [Sector projection](SECTORS.md) and the affine dimension for arbitrary check subgroups. An independent Codex review verified the extension and sharpened the statement to prescribed physical marginals and weights. The all-length necessity and six-mode reduction are written derivations by Codex. M98.10 settles the limiting amplitude question.

- **M98.10.** [All-length theorem](PRODUCT.md). Codex constructed the telescoping extension with mixing weight up to $1/50$ for any number of active letters and any linear check system. The proof uses the unique shift on quotient edges. It gives no code. Codex closed the independent [Gemini G02](G02.md) attempt after deriving the general theorem. G02 supplied no verdict. Do not repeat that construction request.
- **M98.11.** [Residual shift balance](BALANCE.md). An exploratory numerical search for a nonnegative extension motivated treating nonzero shifts alike. [Exact elimination](checks/balance.py) rules out that premise at nonzero bias. Entrywise nonnegativity alone remains unresolved.
- **M98.12.** [Induced graph estimate](SUPPORT.md). A weighted bound and a converse obstruction to uniform extraction on some subset. The exponential-growth question is open. A separate Codex reviewer checked M98.10–12 at [f85cb6371](https://github.com/Casey-allard/shannon/commit/f85cb6371) including sector normalization, exact elimination and the weighted estimate. These are written proofs with finite checks, outside Lean.

## Reproduction

Run the five standard-library checks under the project environment from this directory.

```sh
python3 -B -W error checks/shifts.py
python3 -B -W error checks/representation.py
python3 -B -W error checks/boundaries.py
python3 -B -W error checks/face.py
python3 -B -W error checks/balance.py
```

Run the calibration suite from the root. The optional numerical searches use NumPy and CVXPY with SCS. Run `python3 -B deletion.py quotient` for the ordinary quotient (reported scale seven) and `python3 -B deletion.py` for the physical deletion test. The latter imposes all nonzero sectors via the symmetry $(a,b,c)\mapsto(c,-a,b)$, multiplying the line direction by three. After correcting the rotation sign in the initial prototype all six nontrivial sectors agree. The physical search is numerical. Only the ordinary quotient has a strict rational deletion certificate. The proofs are outside Lean.
