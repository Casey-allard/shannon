#!/usr/bin/env python3
"""Build the exact factor tables and f seed array; cache in _cache/."""
import time, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
CACHE = AG / "_cache"
CACHE.mkdir(exist_ok=True)
t0=time.time()
m = bm.BlockModel(with_f=True)
print("built f in", round(time.time()-t0,2), "s; max", int(m.f.max()), "min", int(m.f.min()), "f==0", int((m.f==0).sum()))
print("block sizes", m.sizes)
# verify seed equals union of blocks
seed = m.seed_keys()
allb = m.all_block_keys()
print("seed keys", len(seed), "union", len(allb), "sets equal", np.array_equal(np.sort(seed), np.sort(allb)))
np.save(CACHE/"f_base_int16.npy", m.f)
np.savez(CACHE/"factors.npz", *(m.g + m.h))
np.save(CACHE/"seed_keys.npy", seed)
print("saved cache")
