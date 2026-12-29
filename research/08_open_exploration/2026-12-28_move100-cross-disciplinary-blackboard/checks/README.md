# Reproduce the checks

Use the project CPU settings and run from the Move 100 directory. Python 3.10+ with NumPy and SciPy suffices. The only download is pinned data, authenticated before parsing. The tests do not execute downloaded code.

```sh
set -e
cert=$(mktemp)
trap 'unlink "$cert"' EXIT
curl -fsSL 'https://raw.githubusercontent.com/champagnej/c7-matching-9a/57c1bb18934af4b8b1a687f8e63d58e58edd6140/sixty/iter.json' -o "$cert"
python3 -B -W error checks/cover.py "$cert"
python3 -B -W error checks/sixty.py "$cert"
python3 -B -W error checks/waves.py "$cert"
python3 -B -W error checks/transposition.py
python3 -B -W error checks/board_square.py
python3 -B -W error checks/phase_rows.py
python3 -B -W error checks/phase_partial.py
python3 -B -W error checks/band.py "$cert"
python3 -B -W error checks/trace_cover.py
python3 -B -W error checks/prediction.py
python3 -B -W error checks/transport.py
python3 -B -W error checks/odds.py
python3 -B -W error checks/supports.py
python3 -B -W error checks/focus.py
python3 -B -W error checks/pressure.py
python3 -B -W error checks/reassembly.py
python3 -B -W error checks/observer.py
python3 -B -W error checks/branches.py
python3 -B -W error checks/five.py
python3 -B -W error checks/cuts.py
python3 -B -W error checks/history.py
python3 -B -W error checks/adaptive.py
python3 -B -W error checks/council.py
python3 -B -W error checks/frontier.py
python3 -B -W error checks/branchwidth.py
python3 -B -W error checks/melody.py
python3 -B -W error checks/coupling.py
python3 -B -W error checks/unary.py
python3 -B -W error checks/mixing.py
python3 -B -W error checks/network.py
python3 -B -W error checks/slices.py
python3 -B -W error checks/fourth.py
python3 -B -W error checks/asymmetric.py
python3 -B -W error checks/relation.py
python3 -B -W error checks/boundary.py
python3 -B -W error checks/residual.py
python3 -B -W error checks/six_quotients.py
python3 -B -W error checks/overlaps.py
python3 -B -W error checks/regular.py
python3 -B -W error checks/forest.py
python3 -B -W error checks/surplus.py
python3 -B -W error checks/feed.py
python3 -B -W error checks/vertical.py
python3 -B -W error checks/middle.py
python3 -B -W error checks/lift_entropy.py
python3 -B -W error checks/guard.py
python3 -B -W error checks/balance.py
python3 -B -W error ../2026-12-27_move99-configuration-entropy/checks/constants.py
```

[All triangles](../phase1_moves/TRIANGLES.md) uses the local enumeration and the two [fifth-order certificates](fifth.txt). For the exhaustive replay on Wick use `TMPDIR=/home/callard/shannon/scratch OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ../../../.venv/bin/python -B -W error checks/asymmetric.py --all`. This compiles the C++17 OpenMP verifier in temporary storage, uses 32 threads there and then up to 24 separate single-threaded LP workers. The solver only proposes integer coefficients. [Relation](relation.py) tests the distinct question of dependent output blocks.

Open [the offline cube](slices.html) and compare frequency zero to +1. [Slices](slices.py) verifies the physical example. [Fourth](fourth.py) verifies both sides of the moment threshold. Add `--family` on Wick for all 12150 normalized cases.

[Middle](middle.py) checks the two middle directions, signed pairings and terminal implications. [Lift entropy](lift_entropy.py) verifies the local weights, triple windows and both entropy inequalities. The asymptotic proofs are in [lift entropy](../phase1_moves/LIFT_ENTROPY.md) and [distance](../phase1_moves/DISTANCE.md).

[Grid](grid.py) checks [B143](../phase1_moves/GRID.md) with `python3 -B -W error checks/grid.py`. [B144 replay](../phase1_moves/LINES.md) runs [line weights](line_tilt.py) with the modified cone verifier.

[Residual rows](port_gain.py) checks [B154](../phase1_moves/PORT_GAIN.md) with `python3 -B -W error checks/port_gain.py`. The [root checker](root_law.py) also certifies the B156 counting slack.

[Shared ternary lift](latent.py) checks [pair balancing and all operator bounds](../phase1_moves/SHARED_LETTERS.md) with `python3 -B -W error checks/latent.py`. The extension checker also verifies the [adjacent pair excess](../phase1_moves/JOIN.md).

[Extension](extension.py) checks the [two-port correction and restricted norms](../phase1_moves/EXTENSION.md) and the [final translated bounds](../phase1_moves/TWO_CORES.md) with `python3 -B -W error checks/extension.py`.

[Joint law](root_law.py) checks [phases and activity](../phase1_moves/ROOT_LAW.md) and [off-span frequencies](../phase1_moves/MATCHED.md) and [restoration costs](../phase1_moves/RESTORE.md) with `python3 -B -W error checks/root_law.py`. The B129 norm replay below supplies strict interior witnesses.

[Cancellation](cancellation.py) checks the [single-board dual, two-board envelope and exceptional triple costs](../phase1_moves/CANCELLATION.md) with `python3 -B -W error checks/cancellation.py`.

[Pool projections](pool_tail.py) checks the [hard slots, fiber transform and star phases](../phase1_moves/POOL_TAIL.md) and the [replacement kernel](../phase1_moves/PLATEAU.md) with `python3 -B -W error checks/pool_tail.py`.

[Loop mass](loop_mass.py) checks the one-site inequalities, fourth-moment subspaces and support differences for [dense](../phase1_moves/LOOPS.md), [perturbed](../phase1_moves/NOISE.md) and [folded](../phase1_moves/FOLD.md) spectra plus the [one-pool order](../phase1_moves/CORE.md), [Jensen factor](../phase1_moves/PARTIAL.md), [loop cost](../phase1_moves/ZERO_ROWS.md) and [linear cutoffs](../G64.md) with `python3 -B -W error checks/loop_mass.py`.

[Quadratic control](quadratic_control.py) verifies the spectrum and both binary ranks in [G62](../G62.md#review-and-strengthened-control).

[Paths](paths.py) runs on Wick only with `.venv/bin/python -B -W error` from the repository root and the path to the script. [Edge factors](edge_factors.py) and [pools](pools.py) run locally. [Path proof](../phase1_moves/PATHS.md) · [pool proof](../phase1_moves/POOLS.md).

[B129](../phase1_moves/NORM.md#arithmetic-and-replay) gives the paired replay command for [interval coefficients](anneal.py) and [global cones](anneal.cpp). Run both stages together.

[Balance](balance.py) checks the original cuts and the redistributed row masses in [B128](../phase1_moves/BALANCE.md).

[Mixed rows](feed.py) verifies port counts, the tail collision, triple probabilities and the two G59 controls. [Vertical](vertical.py) verifies all slab inclusions and six integer moment separators.

[Surplus](surplus.py) checks the hard directions, finite tree recursion and local clique comparisons. The asymptotic counting argument is in [the proof](../phase1_moves/SURPLUS.md).

[Forest](forest.py) verifies all five four-row residuals. The local overlap and regular checks cover elementary cases only. Run the full certificates on Wick from this campaign with single-threaded BLAS per worker. The overlap run uses eight workers.

```sh
../../../.venv/bin/python -B -W error checks/overlaps.py --all
../../../.venv/bin/python -B -W error checks/regular.py --all
```

[Residual](residual.py) checks all separating triples, exceptional overlaps and the finite rate gap. [Six quotients](six_quotients.py) checks the independent physical classification. On Wick run `../../../.venv/bin/python -B -W error checks/residual_four.py` to check the 684-column equality example.

[Boundary](boundary.py) checks the signed cycle, the unary prices and the linear lifting test. On Wick use `../../../.venv/bin/python -B -W error checks/network.py --independent` to verify the independent center forms with 590 basis columns.

The [network checker](network.py) verifies private incidences, sign assignments, cycle thresholds and the [overlap basis](star_basis.txt). Use `../../../.venv/bin/python -B -W error checks/network.py --triangles` on Wick to replay the 420 triangle cases.

On Wick run `../../../.venv/bin/python -B -W error checks/mixing.py --pairs` from this campaign for all 13305 two-output certificates. [Mixing](mixing.py) alone checks both positive first letters, the completion and the tournament control. [Unary](unary.py) checks the harmonic classification, covers and G53 examples.

[Coupling](coupling.py) checks 16 integer dual certificates, 48 harmonic slices, a row separator and all seven-point functions up to translation. [Melody](melody.py) verifies the 44-line classification, the two distinct theta tests and all 343 phrases. Open [the offline player](melody.html) in a browser to hear pairs. [Branchwidth](branchwidth.py) verifies the 25-seed tree induction. [Frontier](frontier.py) verifies the 388 orbits, width-two potential and G52 counterexamples. [Council](council.py) checks two-level correction walks and runs the fiber checks and verifies edge splittings, a rational matrix bound, S2 and four-edge interval estimates, the shift tags, detection counts through dimension three, 49 derivative graphs, the G50 clique lift and the embedded cycle. Move 99 constants verify the biased quotient input. The asymptotic arguments are written proofs. [Fibers](fibers.py) checks the two random restriction estimates, the G46 threshold, and the 15- and 31-point joint cut certificates. [Adaptive](adaptive.py) checks the [two observations and twelve score tests](adaptive_dual.txt) under both original rate profiles and the shorter suffix profile, the frame ranks, reference averages, tree contraction, transcript gain and site menu thresholds. [History](history.py) verifies the conditional pair factors, [four entropy tests](history_dual.txt), [endpoint prices](endpoint_dual.txt), [likelihood savings](savings_dual.txt), radii and shared triple obstruction with outward decimal intervals. [Cuts](cuts.py) checks the spectral and measurement inequalities, incident-edge sums and sampling estimate. [Five](five.py) checks the pinned entropy and overlap, all split costs, the divergence witness, the nine role templates, adapted block gains, the reward interpolation, Fourier masks and hidden assignment inverse using rational enclosures. [Branches](branches.py) checks endpoint and rectangle tables, conditional shift laws, sparse scores, cycle returns and clique bounds. [Observer](observer.py) checks the 29-word example, runs, all decoder tables and redraw margins. [Reassembly](reassembly.py) checks the clique laws, branching tree, private-site obstruction, projections and conjugate signs. [Pressure](pressure.py) checks the moment and entropy constants, signed cubic identities, affine frequency rays and punctured neighborhoods. [Focus](focus.py) checks the G38 crossing example, finite conditional counts, focus choices, slopes and threshold margins. [Supports](supports.py) checks the mixed-block margins, local Gram, pentagon controls and singleton encoding. [Odds](odds.py) checks the sharp-cut example, chord bounds and the simultaneous seven-row Gram. [Transport](transport.py) checks the entropy constants with fractions, the Gram examples numerically and the seven-word splits exactly. [Cover](cover.py) checks the integer weights and inclusion. [Sixty](sixty.py) rebuilds the separation relations, mask counts and terminal weight of the outside construction. [Band](band.py) verifies the rational enclosure of the Fourier estimate and pentagon controls. [Trace](trace_cover.py) checks translation overlaps and the two sufficient lengths. Without the input, cover and band test only the parts independent of the external data. See [the review](../phase3_audit/REVIEW.md) for the proof scope.

[Refill square](refill_square.py) checks the 23-word exclusion for [mixed-kernel conversion](../phase1_moves/HARDENING.md). Run `python3 -B checks/refill_square.py` in this campaign.

[Profile moments](profile_moments.py) replays all square entries at four rational prices. Run `python3 -B checks/profile_moments.py` in this campaign. The [general argument](../phase1_moves/PROFILES.md) is symbolic.

[Gram angle bounds](gram_angles.py) verifies the constants in the [weighted comparison](../phase1_moves/GRAM_TEST.md) using rational arithmetic. Run `python3 -B checks/gram_angles.py` here.

Run `python3 -B checks/catalyst.py` from the campaign for the [21-word result](../G82.md#a-finite-test-of-removing-one-copy). It compiles the C++17 search in a temporary directory and checks a positive control.

For the first [binomial increment](../phase1_moves/BINOMIAL.md#the-first-step-genuinely-mixes-lengths), run `python3 -B checks/binomial.py` for the lower certificate and `python3 -B checks/catalyst.py` for the matching upper bound.

[Seven shifts](waves.html) runs offline. [Waves](waves.py) verifies the embedded sets and patterns against the pinned input, checks all set separations and certifies the three response comparisons in [Waves](../phase1_moves/WAVES.md).

[Phase rows](phase_rows.py) proves the two-note upper bound by propagation. [Partial phrases](phase_partial.py) checks the rational counts and joint marginal exclusions in the [proof](../phase1_moves/PHASE_ROWS.md).
