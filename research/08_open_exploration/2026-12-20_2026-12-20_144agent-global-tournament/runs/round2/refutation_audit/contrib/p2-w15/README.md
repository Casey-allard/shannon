# p2-w15 — Round-2 refutation audit: exact/LP certificate for W04 on P6 and C7

Directory: `runs/round2/refutation_audit/contrib/p2-w15/`

## Claim

For the Round-1 object `P2-W04-CLOSEDWALK-FCC`,

```
N(G) = I + A_G
c_j(v,G) = ((I+A_G)^j)_{vv}
w_v(G) = c4(v,G)^3 * c5(v,G)^(-223/100)       (decimal exponent -2.23)
C(G) = D_{w(G)} QSTAB(G)^circ  intersect  STAB(G)^circ
phi(G) = 1 / max_{b in C(G)} min_v b_v
```

an independent exact/LP computation gives

```
phi(P6) = 3.37372086391099534458269063828...   (interval width <= 1e-45)
phi(C7) = 3.27860226210715831680691780587...
phi(Kbar_3) = 3
```

and therefore

```
phi(P6) - phi(C7)      = 0.0951186018038370277757728324... > 0
phi(P6) - phi(Kbar_3)  = 0.3737208639109953445826906382... > 0
```

The verified co-homomorphisms `P6 <= C7` and `P6 <= Kbar_3` require
`phi(P6) <= phi(C7)` and `phi(P6) <= 3`, respectively.  Both fail, with
large margins; W04 is refuted as a co-homomorphism-monotone / Vrana spectral
point (gate v7 failures `gate0.monotonicity.P6_le_C7` and
`gate0.monotonicity.P6_le_Kbar_3`).

Status: **computer-assisted (exact arithmetic)**.  The certificate uses exact
integer closed-walk counts, exact rational interval arithmetic for the
algebraic weights, and explicit primal/dual LP certificates; no other agent's
evaluator is imported.

## Exact input data

Closed-walk counts from exact integer powers of `N = I + A`:

| graph | `c4` | `c5` |
|---|---|---|
| P6 | `[9, 18, 19, 19, 18, 9]` | `[21, 46, 51, 51, 46, 21]` |
| C7 | `[19]*7` | `[51]*7` |

Write `invw_v = 1/w_v = c5(v)^(223/100)/c4(v)^3`, and on P6 let
`w0=w5`, `w1=w4`, `w2=w3`.

```
invw0 = 21^(223/100)/729   = 1.2184886802259036...
invw1 = 46^(223/100)/5832  = 0.8752506648660160...
invw2 = 51^(223/100)/6859  = 0.9367435034591881...
```

Exact closed forms:

```
phi(C7)    = 7 * 51^(223/100) / 13718
phi(P6)    = 2 * 21^(223/100) / 729 + 51^(223/100) / 6859
phi(P6)-phi(C7) = 2 * 21^(223/100) / 729 - 5 * 51^(223/100) / 13718
```

The script bounds `q^(223/100)` from below and above by exact rationals using
integer 100th roots (`iroot_floor`), with decimal precision 45.  It verifies
by interval arithmetic that `invw1 < invw0`, `invw2 >= 6/7`, `3 r* <= 1`,
and the two strict difference lower bounds above.

## LP certificate and optimality proof

The corner LP is

```
max r
s.t.  sum_C lambda_C <= 1,
      b_v <= sum_{C ni v} lambda_C      (unscaled b),
      r <= w_v b_v,
      sum_{v in I} w_v b_v <= 1         for every independent set I,
      lambda,b >= 0.
phi = 1/r.
```

### C7

All vertices have `c4=19, c5=51`, `w=w_C7=1/invw2`.

- Primal: `lambda_e = 1/7` for each of the seven cycle edges (sum = 1),
  `b_v = 2/7`, `r = 2*w/7`.  Each vertex is covered by its two incident
  edges with total `2/7 = b_v`; `r = w b_v`; every independent set has
  size `<= 3`, so its STAB constraint is `3*2w/7 = 6/(7*invw2) <= 1`
  (verified because `invw2 >= 6/7`).
- Optimality: for any feasible `b in QSTAB(G)^circ`,
  `b <= sum_C lambda_C 1_C` with `sum lambda_C <= 1`.  Every clique of C7
  has size at most 2, so `sum_v b_v <= 2 sum lambda_C <= 2`.  Hence
  `min_v b_v <= 2/7` and `r <= w min_v b_v <= 2w/7`.  Equality at the primal.

Thus `phi(C7) = 7/(2w) = 7*51^(223/100)/13718 = 3.278602262107158...`.

### P6

The weights are `w0=w5`, `w1=w4`, `w2=w3` as above.

- Primal, with `r* = 1/(2*invw0 + invw2)`:
  `lambda_(0,1)=lambda_(4,5)=r*/w0 = r* * invw0`,
  `lambda_(2,3)=r*/w2 = r* * invw2`, all other edge lambdas 0;
  `b_v = r*/w_v = r* * invw_v` for every vertex.
  Then `sum lambda = 1`.  Coverage equals `b_v` at vertices
  0,2,3,5; at 1,4 coverage is `r* * invw0 >= r* * invw1 = b_v`
  because `invw1 < invw0`.  `r <= w_v b_v` is equality everywhere.
  Every independent set of P6 has size `<= 3`, and the STAB constraint is
  `|I| r* <= 3 r* <= 1` (script verifies `r* <= 0.296409 < 1/3`).
- Optimality: from `r <= w_v b_v`,
  `b0+b5 >= 2r/w0` and `b2+b3 >= 2r/w2`.  Coverage gives
  `lambda_01 >= b0`, `lambda_45 >= b5`, hence
  `lambda_01+lambda_45 >= 2r/w0`; and
  `lambda_12+lambda_23 >= b2`, `lambda_23+lambda_34 >= b3`, hence
  `lambda_12+lambda_34+2 lambda_23 >= 2r/w2`.
  Put `M=lambda_12+lambda_34`, `N=lambda_23`.  From `M+2N >= 2r/w2`
  and `M>=0`, `M+N >= r/w2`.  Therefore
  `1 >= sum_e lambda_e >= 2r/w0 + r/w2`, so
  `r <= r* = 1/(2/w0+1/w2)`.  Equality at the primal.

Thus
`phi(P6) = 2/w0 + 1/w2 = 2*21^(223/100)/729 + 51^(223/100)/6859
= 3.373720863910995...`.

For `Kbar_3`: the empty graph has `N=I`, so `c4=c5=1`, `w=1`; its
`QSTAB(G)^circ = STAB(G)^circ = {b>=0: sum_v b_v <=1}`, whose maximal
uniform radius is `1/3`; hence `phi(Kbar_3)=3` exactly.

## Independent HiGHS LP cross-check

The script also builds the LP independently and solves it with
`scipy.optimize.linprog(method="highs")` at the exact closed-walk weights.
It reproduces:

```
phi(P6) = 3.3737208639109952
phi(C7) = 3.2786022621071584
```

with P6 active lambdas `[0.361170568, 0, 0.277658864, 0, 0.361170568]`
and `b = [0.361170568, 0.259431856, 0.277658864, 0.277658864,
0.259431856, 0.361170568]`; C7 active lambdas are seven copies of
`0.142857142857... = 1/7` and `b_v = 0.285714285714... = 2/7`.
The LP values agree with the exact closed forms to `< 1e-11`.

## Reproduction and reported-value check

```
cd runs/round2/refutation_audit/contrib/p2-w15
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

The Round-1 reported values (rounded to 10 decimals) are
`phi(P6)=3.3737208639`, `phi(C7)=3.2786022621`,
`phi(P6)-phi(C7)=0.0951186`, `phi(P6)-phi(Kbar3)=0.3737209`.
Our exact intervals agree; residual differences to the rounded reports are
only `1.1e-11` (P6), `7.2e-12` (C7), `1.8e-9` (difference P6-C7), and
`3.6e-8` (difference P6-Kbar3), entirely due to decimal rounding of the
reported values.  Exact interval margins are recorded in `output.json`.

## Files

- `script.py` — deterministic exact/LP certificate generator.
- `output.json` — exact captured output.
- `submission.json` — machine-readable submission record.
- `README.md` — this note.
