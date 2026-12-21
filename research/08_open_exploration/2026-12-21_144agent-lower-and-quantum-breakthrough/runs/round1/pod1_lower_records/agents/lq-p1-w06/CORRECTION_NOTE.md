# Correction: stale r=1 M=1119 line

An earlier revision of `lns_phase1.py` returned seed-array indices (0..1117)
where flat Z_7^6 indices (0..117648) were required, so it compared unrelated
points and falsely reported `r=1 ... new size M=1119 (V_R size=2)`.
That line was removed from `output_lns_phase1.txt/json` after the fix.
`construct_witness_1119.py` independently failed with "no improving 1-for-2
move found", and the corrected scan over all single-coverer-hyperedge removals
r=1..4 gives best gain 0.  No M=1119 witness exists from this route.
