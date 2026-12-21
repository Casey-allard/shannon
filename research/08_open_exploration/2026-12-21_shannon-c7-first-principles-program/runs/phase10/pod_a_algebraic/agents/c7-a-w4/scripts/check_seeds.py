import sys, numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from fast_entropy import energy,U1
sys.path.insert(0,str(HERE))
import phase10_search as ps
bank=ps.load_seed_bank()
print("p1 sum",bank["p1"].sum(),"m at U1",energy(bank["p1"],U1,1),"p1",bank["p1"])
print("p2u1 m",energy(bank["p2u1"],U1,2))
for s in [U1,0.6]:
 print("uniform m",energy(np.ones(7)/7,s,1))
print("p1 energy s=.6",energy(bank["p1"],.6,1))
