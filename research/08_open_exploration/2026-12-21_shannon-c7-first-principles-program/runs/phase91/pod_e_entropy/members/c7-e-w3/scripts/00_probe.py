#!/usr/bin/env python3
"""Phase 91 c7-e-w3 quick timing/structure probe (no writes outside outputs)."""
import json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L, mitm_lib as M, baseline_data_91 as A

def t0(): return time.time()

# 1. factor D sets
K18 = np.array(A.K18, dtype=np.int64); K9 = np.array(A.K_ORDER, dtype=np.int64)
t=t0(); D9, wt9 = L.mitm_D(K9, split=(4,5), return_weights=True); print("MITM D9", D9.shape, round(t0()-t,2), flush=True)
t=t0(); D18, wt18 = L.mitm_D(K18, split=(9,9), return_weights=True); print("MITM D18", D18.shape, round(t0()-t,2), flush=True)
Dprod = M.cartesian_D(D18, D9)[0]
print("Cartesian D27", Dprod.shape, flush=True)

# 2. n18 trie node counts natural order
tf18 = L.trie_float(D18, want_levels=True)
print("n18 natural nodes", tf18["nodes"], "Rphi", tf18["R_phi"], flush=True)
print("n18 partition injective levels:", [i for i,x in enumerate(tf18['nodes']) if x==len(D18)][:3], flush=True)
# how fast is n18 trie
t=t0(); [L.trie_float(D18) for _ in range(5)]; print("n18 trie 5x", round(t0()-t,3), flush=True)
# n27 trie natural
t=t0(); tf27 = L.trie_float(Dprod, want_levels=True); print("n27 natural trie", round(t0()-t,2), "nodes", tf27["nodes"], "Rphi", tf27["R_phi"], flush=True)

# 3. MITM n27 direct timing/memory
t=t0(); D27m, wt27m = L.mitm_D(np.array(A.K27, dtype=np.int64), split=(13,14), return_weights=True)
print("MITM n27 direct", D27m.shape, round(t0()-t,2), flush=True)
print("set equal to Cartesian:", L.set_equal_rows(D27m, Dprod), flush=True)

# 4. Decimal trie timing on n9 and n18 (80 digits)
from decimal import getcontext
getcontext().prec = 80
t=t0(); td9 = L.trie_decimal(D9, prec=80); print("dec80 n9", round(t0()-t,2), td9["R_phi"], flush=True)
t=t0(); td18 = L.trie_decimal(D18, prec=80); print("dec80 n18", round(t0()-t,2), td18["R_phi"], flush=True)
