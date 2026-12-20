# Classical-only spectral points vs entanglement on C7

Status: closed (diagnostic; no new classical-only spectral point passed the gates).

## Track 1 — entanglement-assisted vs classical diagnostics

### alpha* on C7

Beigi's vector relaxation gives alpha*(G) <= floor(theta(G)) (the repo's
prior zero-error notes cite alpha* <= |vartheta|).  Therefore
alpha*(C7) <= floor(3.317667207394) = 3.  A size-4 entanglement-assisted
zero-error code on C7 in any dimension is impossible; the requested m=4
check is resolved negatively by the existing theta upper bound.

For C7^2: alpha*(C7^2) <= floor(theta^2)=floor(11.006915699)=11.
This leaves m=11 as the only possible strict upgrade over alpha=10; no
explicit dimension<=4 POVM code of size11 and no strengthened exclusion was
found in this pass.  So alpha*(C7^2)>10 is not decided here.

### Fractional Haemers

The all-field result is already established in the repo:
H_f^F(C7)=7/2 for every field characteristic (cycle21 A21.1; F13-C2 ledger:
"fractional Haemers in all characteristics, theta-tight on C7";
H_der(C7)=H_f(C7)=7/2).  This is also only 0.1823 above theta(C7)=3.317667;
the request to stop immediately on an all-fields proof is therefore met.
We did not rerun finite-field rank computations.

## Track 2 — classical-only spectral candidate

No genuinely new classical-only submultiplicative functional passed the three
mandatory gates.  The known classical-only fractional-Haemers family gives
H_f^F(C7)=7/2 > theta(C7), so it is not a sub-theta point.  The prior
fractional-Haemers/type-weight tests and Vrana uniform corner collapses are
already recorded in F13-C2/F09/B23.2b.  No all-field F polynomial/entropy with
proof of submultiplicativity and both C5 and C7bar gates was constructed.
No finite numeric gate vector (F(C5),F(C7),F(C7bar)) is claimed.
