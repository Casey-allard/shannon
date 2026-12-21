# Phase 6 / Pod S / c7-s-w2 — Paley(13) audit and rigorous H3 lower bound

**Write scope:** this directory only (`runs/phase6/pod_s_spectral/w2_paley13_audit/`).
No git/installs/pycache/other-pod writes.

## Result

`C >= 13/(3000053/1000000)^2 = 1.4443934087598571` **rigorously** (rational dual
certificate + exact rational LDL^T), improving the Phase-5 numerical Paley13 bound
`13/9 = 1.444444...` to a certified interval and far above the Phase-4 Q bound 1.3082
(numerical).

## Paley(13) audit

- Definition verified: vertices `Z13`, edges when difference is a nonzero quadratic
  residue; residues `{1,3,4,9,10,12}` (`= ±1, ±3, ±4`), 6-regular, 39 edges.
- `alpha(P13)=3`: explicit independent triple `[0,2,7]`; exhaustive check of all 715
  4-subsets finds an edge in each (no independent 4-set). So alpha=3 exactly.
- `theta(P13)=sqrt13`: Paley13 is vertex-transitive and self-complementary; Lovász's
  identity `theta(G)theta(Gbar)=|V(G)|` for vertex-transitive G gives `theta^2=13`;
  SDP (13x13) CLARABEL `3.6055512991`, SCS `3.6055598`, closed form `3.6055512755`.
  Theta is multiplicative under strong product, so `theta(P13^2)=13`.
- `alpha(P13^2)=13` **exact**:
  * witness: 13 vertices `[2,20,38,43,61,66,84,102,107,125,130,148,166]` of P13²
    (169 vertices, 4056 edges) checked: all **156 pairs 0 conflicts**;
  * upper: `alpha(P13^2) <= theta(P13^2)=13`;
  * also an exact HiGHS MILP run (169 vertices, status 0 optimal, 81.0 s) returned
    alpha=13 with the same witness (reproducible by `scripts/00_p13sq_witness.py`).
  Hence `alpha(P13^2)=13` and `Theta(P13)=sqrt13` (theta-tight).

## Rigorous rho_2(P13) upper bound

Level-2 Lasserre SDP on P13 (basis independent subsets |S|<=2: 53 basis elements;
3 invariant variables; moment matrix 53x53, value numerically 3.0000000188, α=3 lower).
The dual SDP is `min <Y,M0>` s.t. `<Y,M_i>=-c_i (i=0..2), Y>=0`; by Aut(P13) averaging
an optimal dual is invariant, and the invariant algebra has 27 orbit variables with an
exact integer constraint matrix `A` (3x27). We round the orbit values at denominator
`D=10^7`, fix the objective orbit to exactly 3, and solve 4 variables exactly over Q so
that `A y = -c` holds with zero residual. Adding `delta I` (`delta=10^-6`) gives a
strictly positive definite rational matrix `Y_rat+delta I`, verified by **exact rational
LDL^T** (all 53 pivots >0, 0.88 s). Since `|mu_U|<=1` for all independent `U`, weak
duality with `Y_rat` gives

```
rho2(P13) <= <Y+delta I, M0> + delta * sum_i tr(M_i) = 3.000001 + 52*10^-6 = 3.000053
= 3000053/1000000.
```

The exact certificate audit (integer orbit constraints, residual = 0 exactly, exact
positive pivots) is in `outputs/02_rho2_cert.json`. Consequently

```
R(P13,P13) = rho2(P13^2)/rho2(P13)^2 >= alpha(P13^2) / (3.000053)^2
           = 13 / (3000053/1000000)^2 = 1.4443934087598571   [rigorous]
```

(numercially `rho2(P13)=3` gives `13/9=1.4444444`; a crude `rho2<=3.01` gives 1.43486).

## Files / reproduce

- `scripts/00_p13sq_witness.py` — exact MILP for a 13-set in P13² (81 s).
- `scripts/02_rho2_cert.py` — dual SDP + exact rational orbit correction + exact rational
  LDL PSD certificate; outputs `outputs/02_rho2_cert.json`.
- `scripts/03_theta_p13.py` — theta(P13) two-solver verification.
- `outputs/00_p13sq_witness.json`, `02_rho2_cert.json`, `03_theta_p13.json`.

```bash
cd runs/phase6/pod_s_spectral/w2_paley13_audit
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_rho2_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_theta_p13.py
# witness MILP (81 s):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/00_p13sq_witness.py
```

Calibration: C5 (`rho2=2`, alpha=2, R=5/4) and G27 (`rho2=6<=7`, alpha=6) are unchanged
from Phases 1-5; no finite-only Theta(C7) claim.
