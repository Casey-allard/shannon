#!/usr/bin/env python3
"""Row-fibre state for independent sets in G boxtimes G (G=Q_H, 343 vertices)."""
import numpy as np
class State:
    def __init__(self,A,rows):
        self.A=A.astype(np.uint8); self.N=A.shape[0]; self.ALL=(1<<self.N)-1
        self.nclose=[set(np.flatnonzero(A[i]).tolist())|{i} for i in range(self.N)]
        self.nclose_mask=[sum(1<<j for j in self.nclose[i]) for i in range(self.N)]
        self.nclose_list=[sorted(s) for s in self.nclose]
        self.F=[0]*self.N; self.UN=[0]*self.N; self.blocked=[0]*self.N; self.allowed=[self.ALL]*self.N
        for x,mask in rows.items():
            if mask: self.add_mask(x,mask)
    def add_mask(self,x,mask):
        # assume mask feasible; add bits in mask at row x
        self.F[x]|=mask
        m=mask
        while m:
            lsb=m&-m; y=lsb.bit_length()-1; m^=lsb
            nc=self.nclose_mask[y]
            self.UN[x]|=nc
            for t in self.nclose_list[x]:
                self.blocked[t]|=nc
        for t in self.nclose_list[x]:
            self.allowed[t]=self.ALL & ~self.blocked[t]
    def recompute_row_effects(self,x):
        # recompute UN[x] and blocked/allowed for t in nclose[x]
        u=0; m=self.F[x]
        while m:
            lsb=m&-m; y=lsb.bit_length()-1; m^=lsb; u|=self.nclose_mask[y]
        self.UN[x]=u
        for t in self.nclose_list[x]:
            b=0
            for r in self.nclose_list[t]:
                b|=self.UN[r]
            self.blocked[t]=b; self.allowed[t]=self.ALL & ~b
    def remove(self,x,y):
        bit=1<<y
        assert self.F[x]&bit
        self.F[x]^=bit
        self.recompute_row_effects(x)
    def add(self,x,y):
        bit=1<<y
        assert self.allowed[x]&bit, (x,y)
        self.F[x]|=bit; nc=self.nclose_mask[y]; self.UN[x]|=nc
        for t in self.nclose_list[x]: self.blocked[t]|=nc
        for t in self.nclose_list[x]: self.allowed[t]=self.ALL & ~self.blocked[t]
    def size(self): return sum(m.bit_count() for m in self.F)
    def pairs(self):
        out=[]
        for x,m in enumerate(self.F):
            while m:
                lsb=m&-m; y=lsb.bit_length()-1; m^=lsb; out.append((x,y))
        return out
    def rows_dict(self): return {x:m for x,m in enumerate(self.F) if m}
