import numpy as np, os
import w3_run_cell as rc
print(rc.RES)
print(os.path.exists(os.path.join(rc.RES,"w3_best_4_3.npy")))
print(rc.load_cell(4,3) is None)
print(rc.load_cell(2,0) is None)
print(rc.load_cell(1,0) is None)
print(rc.load_cell(5,3) is None)
