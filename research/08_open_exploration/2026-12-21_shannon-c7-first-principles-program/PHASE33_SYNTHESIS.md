# Phase 33 synthesis — distribution-free envelope fails; rigorous local G3 certificate

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-33 ledger: 30 entries, **0 solution claims** (after the late re-audit).

## Distribution-free obstruction

Any `Y∈[0,ln3]` is realizable by a support-3 conditional
`q=(1−2t,t,t)`; `C=1−4t+6t²` spans `[1/3,1]`.  An adversary that puts all
prefix mass in support class 3 makes the support-conditioned envelope
`barG` equal the two-moment `G2` exactly.  At n9:

`ΣG2=.019878462866`, `R_J+ΣG2=−.000944107234<0`.

So neither `barG` nor the G3 envelope can be made distribution-free/all-n
positive from these ingredients; the n9 positive certificates rely on
crystal-specific support-class/moment structure.  No moment-cone
obstruction was found (HK, Hankel and m3 bounds all satisfied).

## Local moment certificates

The cubic Hermite envelope (first 3 moments) at the n9 baseline gives
the conservative numeric bound
`R_J+ΣG3_adj=.006262482274>0` (c3 `.000695831364`; the rational certificate
below gives the slightly weaker rigorous value).  Raw G3 is also positive;
adjusted values are the safe ones.  All seven tested crystals
pass, with a flagged G2 fallback at one n15 level whose Gaussian nodes
leave `[0,ln3]`.  This remains moment-dependent and local, not uniform.

The four-moment numeric envelope gives `R_J+G4=.0062879798>0`, close to
the actual R2 but still not c0; the raw five-moment closure slightly
exceeds the actual gap because rounded six-decimal atom probabilities
were used and is not a valid exact lower bound.

## Rigorous interval certificate for G3 (late result, independently re-audited)

After the initial Phase-33 audit, Pod S w2 saved a complete rational
interval certificate (outward-rounded 1e−18 grid, exact Fraction inputs,
sqrt/exp/ln enclosures with remainders).  Pod V independently reran the
script and reproduced the certificate byte-for-byte; its earlier `L3`
objection was a dead assignment and is withdrawn.

Certified intervals:

- `R_J∈[−.020822570210624846,−.02082256958379069]`;
- `ΣG3∈[.027084888837970462,.027085285701556237]`;
- `R_J+ΣG3∈[.006262318627345616,.006262716117765551]`.

Therefore `R2 ≥ .006262318627345616 > 0` is **rigorously certified at the
n9 best-R2 baseline**; `c3≥.00069581318081618`.  The actual R2 is not
fully certified (shortfall ~3.16e−6), and the certificate is local to the
n9 baseline.  barG and G4 remain numerical only; the raw rounded G5
closure is not exact.

No R2/R_phi counterexample exists; no Θ(C7) bound moved.

No R2/R_phi counterexample exists; no Θ(C7) bound moved.
