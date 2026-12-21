# Erratum
Initial lass2_core.py double-counted Hermitian-mirrored off-diagonal block entries
(pair/triple terms in B_{d,e}), giving a spurious d=1 value 1.0. Fixed by storing only
the upper triangle (r<=c) and filling lower triangles once in assemble_dense.
After the fix: d=1 symmetry-reduced value = 3.000000015637 (CLARABEL) / 3.000001690909
(SCS), matching independent direct dense Lasserre-2 = 3.000000001989 and α(C7)=3.
The earlier 1.0 is withdrawn.
