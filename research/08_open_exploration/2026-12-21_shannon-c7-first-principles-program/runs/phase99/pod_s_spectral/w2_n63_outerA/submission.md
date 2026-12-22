# Phase 99 submission — n63 outer-A structured cosets: no effective rate below gamma

**Worker:** c7-s-w2 (timeline solve-phase99).

## Result
gamma=.04507545880914533,p*=.5260475418008436. Ranks current nested K63=21,
blockdiag Kbd=21. Direct n21 cosets: 0 size7721 R=.9468978101682337, ±t*
size7517 R=.9463024739104684. Structured R42(a42=0,b∈0,±t*) R0=1.89349982543634,
Rmin=1.8929044891785722; q34 nonzero=.5227389043.

**(a) blockdiag K42⊕K21:** R0=2.8403976356045737, Rmin achievable=2.8392069630890404,
delta=.00119067251553. Effective rate at p*=.04507573468658 > gamma by2.76e−7;
required p=.5406445685>p*=.52604754. Witness Kbd coset row verified low syndrome.

**(b/c) current nested K63 A=n21,B=n42:** R0=2.840086430180287 (record
2.8400864301790016, diff1.3e−12). Exact nested min over b=0,±t42*, all
a∈F7^7: **2.8394910939225193 at (a=0,b=±t42*)**. Effective at p*=
.04507576595247 > gamma by3.07e−7; required p=.5585502307>p*. No record.
Global bound2.839206963 not achieved because q34 nonzero=.5227389.

**(d) A=n42/B=n21:** same structured family; no effective lower.

## Coverage/caveats
Structured b∈{0,±t42*} all a exactly; other cosets not exhaustive. Witnesses/K
rows in JSON; Decimal80 rate audit; floats O1e−12. Required p exceeds p* and max
feasible pmax; no propagation/new record. Recurrence-only; no exact rational
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_n63_structured.py`
- `outputs/01_n63_structured.json`, `02_summary.json`, `run.log`
