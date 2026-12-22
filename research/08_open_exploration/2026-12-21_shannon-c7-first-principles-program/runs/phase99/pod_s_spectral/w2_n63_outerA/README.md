# Phase 99 / Pod S / c7-s-w2 — n63 outer-A structured coset minima / effective-rate audit

**Write scope:** this directory only (`runs/99/pod_s_spectral/w2_n63_outerA/` — actual `runs/phase99/pod_s_spectral/w2_n63_outerA/`).
Exact nested F2 coset formulas; direct n21 coset rows; Decimal80 rate
arithmetic; no D-slicing. **Recurrence-only, no Θ overclaim.**

## Result: no effective rate below gamma at feasible p*; no record
gamma=.04507545880914533, p*=.5260475418008436 (current maximum feasible
coordinate pmax).
- Ranks: current nested K63 (A=n21 outer,B=n42 inner)=**21**; blockdiag
  Kbd=blockdiag(K42,K21)=**21**.
- Direct n21 coset rows: t=0 size7721 Rphi=.9468978101682337; ±t* size7517
  Rphi=.9463024739104684 (min).
- Structured R42 cosets at a42=0,b∈{0,±t21*}: R42_0=1.89349982543634,
  R42min=1.8929044891785722; conditional y34 distribution q=[.4772610957,
  .2613694521,0,0,0,0,.2613694521] → nonzero prob .5227389043 (<p*).

### (a) Blockdiag Kbd=K42new⊕K21 — exact coset min achievable
R0=2.8403976356045737; combined min Rmin=R42min+R21min=**2.8392069630890404**,
delta=.00119067251553.
- Effective at p*: **.04507573468658 > gamma** by **2.76e−7**.
- **Required p=.5406445685 > p***=.52604754 ⇒ no feasible coordinate raises
  enough; no record.
- Witness coset constructed: y42=(y1,y2) in low K42 coset (a42=0,b42=−t21*)
  and x21∈K21 coset +t*; Kbd·(y42,x21) syndrome verified low; rows saved.

### (b/c) Current nested K63 A=n21,B=n42 — structured minima
R0 formula=2.840086430180287 (matches current record2.8400864301790016 to
1.3e−12). Exact nested formula over all a∈F7^7 for b=0,±t42*:
- b=0: min 2.840086430180287 at a=0.
- **b=±t42*: min 2.8394910939225193 at a=0** (structured coset min).
- Effective at p*: `(R0−(R0−min)p*)/63 = .04507576595247 > gamma` by **3.07e−7**.
- **Required p=.5585502307 > p***; no record.
- Global theoretical lower bound R42min+R21min=2.839206963 is **not achieved**
  by nested cosets because conditional y34 nonzero probability only .5227389;
  actual structured min is higher .83949109.

### (d) n63=42+21 with A=n42/B=n21
Same structured family; no effective rate below gamma at feasible p*.

## Coverage / witnesses / caveats
- Searched exactly b∈{0,±t42*} all a∈F7^7 (823,543 each) plus b=0; other
  R42 syndrome components not exhaustively enumerated; global nested coset min
  not claimed. Blockdiag min exact/achievable; witness syndrome verified.
- K rows/rank witness in `01_n63_structured.json`; Decimal80 arithmetic for
  effective rates; coset formulas structurally exact, floats O1e−12.
- Required p .54064 (blockdiag) / .55855 (nested) both exceed current p* and
  max feasible pmax .52604754; no candidate record/propagation. Numeric double;
  no exact rational certificate; no global-min/all-n proof; no finite-only Θ.

## Files
- `scripts/01_n63_structured.py`
- `outputs/01_n63_structured.json`, `02_summary.json`, `run.log`
