# Submission — c7-pod-s/c7-s-w4, solve-phase100

**Scope:** `runs/phase100/pod_s_spectral/w4_counterexample_search/` only. Prior dirs read-only.

## Results

- Independently audited Phase99 w1 hyperplane certificate gap at weight7 for B=n21 D7721: forced weights≤6 span rank11 of full13; dual quotient dim2→all8 projective functionals enumerated exactly. Every one has outside mass≥.09091898002647507 > Bmax .004995645777792601; 0/8 ≤Bmax; 0/8 vanish on all weight7 rows. Thus exact residual enumeration closes weight7 gap for n21: no nonzero linear functional on span(D21) has outside mass≤Bmax. Max hyperplane zero mass .9090810199735249 matches w1.
- Consequence: rank≥2 map over B=n21 containing±t* has a quotient hyperplane with bad mass>Bmax, cannot beat gamma under exact gain-budget theorem; rank≥3 reduces to rank2 quotient. No counterexample for B=n21.
- n30new exact certificate also independently CLOSED: forced weights≤5 robust, rank-drop branches146, projective funcs58057 (=348342 nonzero, matches w1), after weight7 budget 8 projective/48 nonzero candidates; min outside=.09091898002647508 >Bmax .00499564578 rigorous true. B=n24new exact by w1 (residual dim2,48 funcs,min outside.09091898); all three B exact. Rank≥2 over B∈{n21,n24new,n30new} cannot beat gamma; no counterexample. No explicit map/rate lower validated. n63 actual structured effective rates >gamma (Phase99 w2), only ideal sum-min below requiring p>p*.
- No Rphi≤0/counterexample; no rate below gamma found; recurrence-only finite analysis; no Θ overclaim; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_hyperplane_gap.py`; `outputs/01_hyperplane_gap.json`.
