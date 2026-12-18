
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
print('nr2',od['nr2'],'ntri',od['ntri'],'nvar',od['nvar'],'neq',len(od['eqs']))
# build symmetrized point from the cvxpy solution saved? not saved. Recompute via the earlier approach? 
# Simpler: solve the reduced SDP feasibility: set x with only rho1 and see...
# Let's instead test: is there a trivial feasible point? try x=0 -> equalities ok, M-block 0, L-block const bconst: L from 1 with rho1=0 => L00=1 etc. Should be PSD.
# Objective value small (1e-4) suggests feasible optimum tiny.
# Let's check whether our reduced SDP is feasible with reasonable objective by checking whether a known point is feasible after symmetrization.
# We'll construct sym point directly from a classical 10-code: enumerate? use the known structure from geometry_fourier witness file.
import json
# use the witness from external c7_proof_bundle certificates if exists
import glob
cands=glob.glob('/home/callard/shannon/research/**/witness_k2*.json', recursive=True)[:5]
print(cands)
