# Submission — c7-pod-s/c7-s-w4, solve-phase101

**Scope:** `runs/phase101/pod_s_spectral/w4_ilp_bnb_gain/` only. Prior dirs read-only.

## Results

- Independent P1max search exact D/weights (correct Z n21 7.832192218161072,n24new10.509473441956603,n30new18.92239902041133; no wrong14M): n21 best P1=.4968534945908337 (coord seed,1753 evals); n24new best .49845663482408287 (SA non-coordinate,1753); n30new .5101904411334428 (coord,683). All<p*=.5260475418008436, margins .02919/.02759/.01586; no counterexample found. Search is lower-bound only, not upper proof.
- Full gain bound with bad cosets c=±2,±3 included via c=Rhigh-R0=.05588606702368182,delta=.000595336259905821: E>=R0-delta Q+c O; beat gamma needs O<Bmax=.004995645777792601 and Q>p*+(c/delta)O. Effective rates if P1 mapped to±t*: n21 .045076286441282,n24new .045076240993305,n30new .045075908347574 all>gamma by~4.5–8.3e-7; no improvement.
- Exact rational P1max<=p* proof not closed; no ILP/CP-SAT/complete BnB certificate; coverage honest. No explicit counterexample, no map effective p>p*, no new K/D/rate; recurrence-only; no Rphi<=0; no Theta overclaim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_p1max_search.py`; `outputs/01_p1max_search.json`.
