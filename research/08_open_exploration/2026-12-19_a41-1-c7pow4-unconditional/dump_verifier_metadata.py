#!/usr/bin/env python3
"""Dump structural orbit/FFT metadata (arrays only, no valuation code) for the standalone verifier."""
import sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts'))
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(4, ell_scale=112.0)
kb=eng.k_blocks
out={
 'N':np.array(eng.N,dtype=np.int64),'n_st':np.array(eng.n_st,dtype=np.int64),'n_vars':np.array(eng.n_vars,dtype=np.int64),
 'n_reps':np.array(eng.n_reps,dtype=np.int64),'VID_rep_pad':eng.VID_rep_pad.astype(np.int32),
 'triu_i':eng.triu_i.astype(np.int32),'triu_j':eng.triu_j.astype(np.int32),
 'triu_to_rep':eng.triu_to_rep.astype(np.int32),'triu_to_g':eng.triu_to_g.astype(np.int32),
 'geff_ginv_v':eng.geff_ginv_v.astype(np.int32),'st_orb':eng.st_orb.astype(np.int32),
 'scale_triu':eng.scale_triu.astype(np.float64),
 'k_tup':np.array([list(x['k']) for x in kb],dtype=np.int32),
 'k_idx':np.array([x['k_idx'] for x in kb],dtype=np.int32),
 'mult_k':np.array([x['mult_k'] for x in kb],dtype=np.int32),
 'sqrt_mk':np.array([x['sqrt_mk'] for x in kb],dtype=np.float64),
 'n_subblocks':np.array(eng.n_subblocks,dtype=np.int64),
 'apex_sb_id':np.array(eng.apex_sb_id,dtype=np.int64),
}
p=HERE/'verifier_metadata.npz'; np.savez_compressed(p,**out)
print('wrote',p,p.stat().st_size,'n_vars',eng.n_vars,flush=True)
