#!/usr/bin/env python3
"""Phase 60 (c7-e-w3): Gr(4,12)(F7) RREF geometry, GL4 invariance, hitting rare-event geometry, neighborhood/search guidance."""
import itertools,json,math
from pathlib import Path
from collections import Counter
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
pivsets=list(itertools.combinations(range(12),4)); dist=Counter(); sumcards=0; sumr=0
for piv in pivsets:
    r=sum(1 for i,p in enumerate(piv) for c in range(12) if c not in piv and c>p)
    dist[r]+=1; sumcards+=7**r; sumr+=r
# adjacency symmetric diff2
edges=sum(1 for a,b in itertools.combinations(pivsets,2) if len(set(a)^set(b))==2)
Gbin=sumcards
formula=((7**12-1)*(7**11-1)*(7**10-1)*(7**9-1))//((7**4-1)*(7**3-1)*(7**2-1)*(7-1))
badmean=2400*(5/7)**12
pal=math.exp(-badmean)
print("pivots",len(pivsets),"edges",edges,"degree",2*edges/len(pivsets),"Gbin",Gbin,"formula",formula)
print("r hist",dict(sorted(dist.items())),"rminmax",min(dist),max(dist),"avg",sumr/len(pivsets),"badmean",badmean,"naive P hit",pal)
out=dict(pivot_sets=len(pivsets),edges=edges,degree=2*edges/len(pivsets),gaussian_binomial=Gbin,formula=formula,r_hist=dict(sorted(dist.items())),r_min=min(dist),r_max=max(dist),avg_r=sumr/len(pivsets),
         hitting=dict(bad_universe_size=5**12,total_words=7**4-1,badmean=badmean,independence_allhit=pal,note="For a random rank4 K, each nonzero codeword avoids {3,4} in all12 coords with prob(5/7)^12 (uniform-coordinate heuristic; subspace words correlated); expected bad words among2400=2400*(5/7)^12≈42.33; independent-vector P(all hit)=exp(-42.33)~4.1e-19. Actual positive correlations/structured K can raise hitting rate (n9 random observed~2e-4 vs independent tiny), but hitting is a rare, nonconvex discrete constraint; random arbitrary edits typically break it."),
         moves=dict(single_entry=4*12*6,all_coord_swaps=12*11//2,all_permutations=479001600,pivot_edges=edges),
         theory=dict(invariance="GL4(F7) row operations on generator K leave row space K and Kperp unchanged => uniform crystal p, D=Kperp cap{0,+-1}^12, all trie/order metrics invariant; RREF canonicalizes each row space uniquely given pivot columns. Column permutations act on K and coordinate order: hitting invariant (box symmetric), D relabeled/Z/weight multiset/Ea/target/Cfull/Rfull/H-L invariant, but sequential R2/Rphi/RJ order-dependent and may change. RREF with pivot set P has r(P)=sum_i #{nonpivot c>p_i} free entries in F7; 495 charts, r range0..32, avg16; chart adjacency (swap pivot<->free) degree4*8=32, edges7920. Total subspaces [12 choose4]_7=sum_P7^r=r formula; search space huge. Row basis/GL4 should be canonicalized; column permutations are legitimate order search but must re-canonicalize RREF/key.",
                      hitting="Hitting equivalent K cap B12={0}, B={0,+-1,+-2}^12 size5^12=244140625; test all2400 nonzero codewords or box filter. Expected bad words random=2400*(5/7)^12≈33.4, independent P hit~e^-33.4~3e-15. Local rational moves can preserve/check hitting: column permutations always; triangular upper-block shears if diagonal blocks hitting; single-entry edits typically break hitting (n6/n9 local feasible fractions29/84-43/84 at optima, random global rarer); rank can also drop. Thus generic evolutionary/replace/crossover mutations mostly infeasible; need repair/penalty, structured blocks/shears, or hitting-preserving moves, and canonical RREF for duplicates/diversity.",
                      search_guidance="1) Canonical RREF key per row space; GL4 invariance means no need to sample row bases. 2) Coordinate permutations preserve D/Z/target/Rfull/H-L and hitting; optimize order separately per plane (66 swaps, hillclimb, SA; n12 D141 record is an optimized-order plane). 3) General RREF free-entry/pivot/generator mutations: check rank4 and bad0 over2400; most fail hitting; use bad-word count penalty/repair, population diversity by D/profile/subspace hash, crossover parents by row-space intersection/block structure then re-RREF. 4) D=Kperp cap box gives quick exact Rphi/R2 via D-trie; D size alone not monotonic (D119-169 etc), but D/profile helps archive. 5) Structured seeds (direct sums, D141/D149/D171, shears, blocks) + general random RREF search; no guarantee global min; stochastic cannot prove. 6) Rphi bounds only Rphi>=R2>=RJ, etc. No overclaim."))
with open(OUT/"01_search_theory.json","w") as f:json.dump(out,f,indent=1)
print("badmean",badmean,"pal",pal)
