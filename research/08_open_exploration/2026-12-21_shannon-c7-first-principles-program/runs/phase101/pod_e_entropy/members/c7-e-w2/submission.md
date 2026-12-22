# w2 submission (Phase101 Pod E)

**Status: final partial — no counterexample, full-domain proof open.**

- Best p_+ found: n21 `0.49685349459083358648…` (a=e10); n24new `0.49845663482408279050…` (a=e0+e13, p2=.0632865); n30new `0.51019044113344272118…` (coordinate a=e22, p2=p3=0). All < p*=0.52604754180084351532… (margins ≥0.01586).
- Gains: coordinate functionals maximize G_A (p2=p3=0). n21/n24 coordinate G21=0.000295794901189859265…, G12=0.001764771570084573585…; n30 coordinate e22: G21=0.000303734869063073627…, G12=0.001812143007231286519… . Dense p_+-maximizers have negative G (n24 G21=−0.00469987, n30 G21=−0.00668494).
- Rigorous restricted: exhaustive all-coefficient support≤4 ambient scan (independent, no FFT) max p_+ =0.4968534945908336 (n21), 0.4984566348240828 (n24new). n30 support≤4 not run. Full-domain BnB not closed (killed at 25 s on n21); no bound claimed.
- Evaluator independent: pair mass q=2u^wt/Z, Z=1+2Σ_pair u^wt; Decimal probabilities sum to 1 within 1e-90; zero row only via normalization. Consistent with w5 flag on w1 raw values; our exhaustive support≤4 does not reproduce w1's .5250 values.
- No candidate p_+>p*; recurrence candidate verification not triggered. Report n30 coordinate gains to outer-A owners for recurrence/fixed-point checking.
