"""Koszul border lower bounds for two new Phase-4 hard candidates."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,math,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts'))
from lib_p2 import ranks3_exact, build_tensor
from koszul_candidates import koszul_lb
OUT=os.path.join(HERE,'..','outputs')
summ=json.load(open(os.path.join(OUT,'phase4_summary.json')))
O=[tuple(t) for t in summ['special_hard_candidate']['O']]
T=build_tensor({t:1 for t in O})
res={}
lb,data=koszul_lb(T,primes=(2,3,5))
res['coordblock_p3_special_ones']={"O":[list(t) for t in O],"ranks_Q":ranks3_exact(T),"koszul_border_lower_bound":lb,"koszul_by_p":data}
print('coordblock p3 special Koszul LB',lb)
with open(os.path.join(OUT,'koszul_phase4.json'),'w') as fh: json.dump(res,fh,indent=1)
