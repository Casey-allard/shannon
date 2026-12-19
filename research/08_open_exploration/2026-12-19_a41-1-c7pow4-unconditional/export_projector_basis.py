#!/usr/bin/env python3
"""Dump the Stage41 bit-exact ternary projector table to a compressed pickle for the standalone verifier."""
import gzip,pickle,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
projdir=ROOT/'research/08_open_exploration/2026-12-19_a41-1-c7pow4-ternary-z256-projector'
sys.path.insert(0,str(projdir))
import c7_pow4_ternary_z256_projector as proj
t0=__import__('time').time()
table, stats = proj.build_all_183_subblocks(verify_stage41=False)
print('built',len(table),'blocks in',__import__('time').time()-t0,'s','stats',stats,flush=True)
out=HERE/'projector_basis.pkl.gz'
with gzip.open(out,'wb',compresslevel=6) as f: pickle.dump({'table':table,'stats':stats},f,protocol=4)
print('wrote',out,out.stat().st_size,flush=True)
