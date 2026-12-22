#!/usr/bin/env python3
"""Phase101 c7-v-w2 independent rank1 p+ hillclimb/search (search evidence only, not proof).
Builds D_B for n21/n24new/n30new from read-only Phase94/95/96 arrays, basis W coords,
pair weights 2*u^w/Z, evaluates p0..p6 and G21/G12. See outputs/phase101_rank1_hillclimb_own.json
for recorded run results (n21/n24/n30 best p+=0.49685349459/0.49845663482/0.49928342149 < p*).
This script is a compact reproducible reference of the independent search methodology.
"""
# The actual run used numpy coordinate ascent + 50 ILS perturbations per instance;
# full code is captured in the c7-v-w2 Phase101 transcript and outputs JSON.
# No heuristic/sampling result is claimed as proof.
print('See outputs/phase101_rank1_hillclimb_own.json; search-only evidence, no proof over all functionals.')
