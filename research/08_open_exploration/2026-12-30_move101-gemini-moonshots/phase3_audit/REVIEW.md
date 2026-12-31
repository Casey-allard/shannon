# Independent checks and limits

The construction specialist checked the pending suffix levels
and first-return equation, then reviewed the switching proof.
The unique normalized coloring is required to pass from the
displayed matrix family to every full-support assignment. The
integer scan establishes this separately. Wick reproduced the
114688 cases and the exact eight-level comparison.

[Exploratory CP-SAT model](../scripts/synth.py) allows all 49
positions including omissions. Each 2 by 2 cyclic box times a
source clique has capacity one. These cliques cover all pair
conflicts. Each source clique projects to a separated square of
size at most 10. Rotation of the emitted axis permits a root
occurrence at emitted zero. The fixed positive column is the
displayed Perron column rounded to millionths. Wick reported
OPTIMAL at 3164247 in millionths. This is solver evidence about
one column only. No upper bound on other supports follows.
The emitted witness by rows was

    22 30 43 51
    14 64
    03 24
    02 35
    01 45
    10 56
    16 66
    05

The Opus review questioned preservation of the full numerator
under deletion. The [envelope proof](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ENVELOPE.md)
now spells out the inequalities and the reviewer's Lovász gap.
The proposed correction at .647 conflated two implications.
The [interior formula](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/INTERIOR_SLOPE.md)
gives about 3.2375 there. The stronger 3.259 comes separately
from [erasure](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ERASURE.md).

## G275 returns

Six Gemini sessions and one Opus review returned their main
reports. The two-part index went through B179 and S6. Follow-up
exchanges addressed the Ocean mixing rule and Fourier inversion.
These are checks of selected arguments. A session's receipt of
the index does not establish a full read of all linked proofs.

* **Phase.** The Gemini projection test inverts by Vandermonde
  on each overlap. Codex added the normalized inverse loss and
  the signed lifts. A specialist independently checked the
  arbitrary-length argument and another checked the fixed-length
  constants. Gemini confirmed the pullback identity. The
  [regression](../checks/phase_loss.py) compares physical and
  recovered residuals, the single slice and the hard correlations
  at lengths 1 through 3. This floating-point check supplements
  the algebra. Summing only the unweighted matrix defect has no
  justified rate transfer. A proposed flatness argument using
  a final Fourier tag controlled a vector norm, not each entry.
  The written proof needs only the unitary norm inequality.
* **Rigidity.** The proposed slice Gram telescoping uses the
  suffix marginal after deleting a prefix. A confusable suffix
  pair can have separated prefixes. Hence zero off-diagonal
  adjacent entries cannot be carried through the telescoping
  argument. The continuous-noise proposal still needs a positive
  extensive gap at nearly uniform marginals.
* **Geometry.** The [independent checker](../checks/twisted.py)
  uses seven cycle rows. Keep ordinary strong-product contacts
  except across row 6 to row 0, where contact means twice the
  first row-6 digit minus the row-0 digit belongs to {0,±1}.
  The optimum is 11 versus 10 without the twist. The fractional
  clique cover is 77/6 by explicit primal and dual certificates.
  Their ratio 7/6 is a lower bound on imperfection. Neither the
  ratio nor the extra point on this changed graph gives a
  physical gain. Require a legal return map paying for the seam.
* **Register.** Variable return depths and nonlinear terminal
  partitions need a common state compatibility rule at every
  duration. The suggested 367-word seed lacks a replacement
  with certified positive net growth. Retain the resolvent test.
* **Audit.** Gemini independently reconstructed the register
  characteristic polynomial, giving the cubic factor
  $x^3-2x^2-4x+1$ of the displayed quartic. Its numerical replay
  agrees on the envelope and shortening margins. We checked the
  one-site curvature proof and used unbiased grid rounding in
  [the shorter envelope](../phase1_moves/SMALLER_ENVELOPE.md).
  The suggested fourth-power cutoff assumed an upper bound of
  108. The [benchmark](https://teorth.github.io/optimizationproblems/constants/9a.html)
  cites a construction. We did not use that cutoff.
* **Ocean.** The immediate gain Gemini predicted from affine
  local improvements was unproved. Nonlinear later compositions
  and floors matter. The specialist proposed convex interpolation,
  which gives a componentwise induction. The coin uses the
  mixture's deterministic mean, never a realized denominator.
  A second reviewer checked the disjoint copies, aligned filters,
  two hull algorithms, round index and scales. The first attempt
  at the alternate replay hit an unused empty width. Returning
  an empty list there restores the original map semantics.
  The proposed extra isometry $(a,b,c,d,e)\mapsto
  (2-b,2-c,2-d,2-e,a)$ preserves the full 1352-word library
  as a set. Closing the pinned seed and lists under this map and
  the existing order-four map on Wick left 1352 words and zero
  misses of the 372 cover. The hull proof uses only the original
  four sign coordinates.

Run the two additional checks here from the campaign directory
with a single CPU thread and NumPy available for the first.

    python3 -B -W error checks/phase_loss.py
    python3 -I -B -W error checks/twisted.py

The supplementary grid and curvature margins use rational arithmetic.

    python3 -I -B -W error checks/smaller_envelope.py
