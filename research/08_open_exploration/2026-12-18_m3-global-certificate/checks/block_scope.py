#!/usr/bin/env python3
"""Scope the first higher Lasserre moment SDP with its translation/Fourier block structure.

After G=Aut(C7^3), a moment sequence is specified by 38,862 orbit variables (degree<=4).
Under translations, the degree<=2 monomial space has 343 characters with multiplicities
174 (trivial) and 173 (all others).  The moment matrix is Hermitian and commutes with
translations, so a complex Fourier basis block-diagonalizes it: 343 Hermitian blocks
(sizes 174/173).  Full Aut collapses the character orbits to 20 representative blocks
(one of size 174 and nineteen of size 173 in complex Hermitian form).  These counts
are a scope result, not a solver result.
"""
import itertools, json
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
V=list(itertools.product(range(7),repeat=3))
orbits=defaultdict(list)
for k in V: orbits[tuple(sorted(min(a,7-a) for a in k))].append(k)
reps={str(r):len(v) for r,v in sorted(orbits.items())}
out={'translation_characters':343,'trivial_character_multiplicity':174,
     'nontrivial_character_multiplicity':173,'character_orbits_under_Aut':len(orbits),
     'character_orbit_sizes':reps,'psd_blocks_after_translation_and_Aut':20,
     'block_sizes_hermitian':[174]+[173]*19,'invariant_degree_le_4_moment_variables':38862,
     'quartic_sos_monomial_basis_dimension':59340,'moment_identity_constraint_orbits_deg_le_3':586}
print(json.dumps(out,indent=2))
(HERE/'block_scope.json').write_text(json.dumps(out,indent=2)+'\n')
