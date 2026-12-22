#!/usr/bin/env python3
"""Phase97 w1: exact structured evaluator of linear functionals on closure towers.

A closure record is an additive product of pure chains.  A pure chain is a
seed atom B0 followed by F2 steps with A in {n21,n12} and single-coordinate
target cosets; by hitting, each new block X_t is distributed as a weighted
coset of A_t, with syndrome determined by the value of the selected (best)
coordinate of the previous block.  For any linear functional l on the record
coordinate vector, the distribution of l.y is computed by a 3*7-state transfer
matrix over the blocks.  For two functionals a 3*49-state transfer matrix is
used.  Additive chains are combined by convolution over F7 (or F7^2).
All calculations are float64; spectrum tables are exact Phase95 spectra.
"""
from __future__ import annotations
import importlib.util, json, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib96 as L
OUT=HERE.parent/"outputs"

# ----------------------------- data caches
class Data:
    def __init__(self):
        self.atoms={}
        for n in (3,6,9,12,15,18,21):
            B=L.build_B("n%d"%n)
            D=np.asarray(B["D"],dtype=np.int8)
            wt=np.asarray(B["wt"],dtype=np.int32)
            w=L.U**wt.astype(np.float64); P=w/w.sum()
            bc,allc=L.max_coordinate_pnz(B)
            self.atoms[n]=dict(D=D,P=P,p=float(bc["pnz"]),
                               j=int(bc["j"]),pnz=np.array([float(r["pnz"]) for r in allc]))
            self.atoms[n]["D16"]=D.astype(np.int16)
        # spectra
        self.spec={}
        for n in (9,12,15,18,21):
            if n==18:
                R=np.load(L.P95_W1_OUT/"spectrum18_Rphi.npy").astype(np.float64)
            else:
                R=L.spectrum(n)["Rphi"].astype(np.float64)
            self.spec[n]=R
        self.tabs={A:np.array([float(self.spec[int(A[1:])][int(L.L.encode_mod7(((c*L.TSTAR[A])%7)[None,:])[0])]) for c in range(7)]) for A in ("n21","n12")}
        # cosets rows weights
        self.coset={}
        from importlib.util import spec_from_file_location,module_from_spec
        spec=spec_from_file_location("ex97",str(HERE/"03_exact_records.py"))
        EX=module_from_spec(spec); spec.loader.exec_module(EX)
        for A in ("n21","n12"):
            cd=EX.coset_data(A); self.coset[A]={}
            for c in (0,1,6):
                rows=np.asarray(cd[c][0],dtype=np.int8); wt=np.asarray(cd[c][1],dtype=np.int32)
                w=L.U**wt.astype(np.float64)
                self.coset[A][c]=dict(rows=rows,rows16=rows.astype(np.int16),w=w,Z=float(w.sum()))
        self.qf={A:[np.array([0.0]*len(self.coset[A][0]["rows"][0])) for _ in range(2)] for A in ("n21","n12")}
        for A in ("n21","n12"):
            qq=[]
            for c in (0,1):
                cd=self.coset[A][c]; rows=cd["rows"]; w=cd["w"]; Z=cd["Z"]
                qq.append(np.array([float(w[rows[:,k]!=0].sum()/Z) for k in range(rows.shape[1])]))
            self.qf[A]=qq

def expand_rle(rle):
    out=[]
    for A,k in rle: out += [A]*int(k)
    return out

def chain_blocks(data,seed,ops):
    """Return block metadata for a pure chain (single seed + F2 ops)."""
    blocks=[]
    p=data.atoms[seed]["p"]; best_block=0; best_local=data.atoms[seed]["j"]
    blocks.append(dict(kind="atom",n=seed,j_out=best_local,parent_block=None,parent_local=None))
    for t,A in enumerate(ops,start=1):
        q0,q1=data.qf[A]
        v=(1.0-p)*q0+p*q1
        k=int(v.argmax()); vmax=float(v[k])
        blocks.append(dict(kind=A,n=len(q0),parent_block=best_block,parent_local=best_local,out_local=k))
        if vmax > p - 1e-9:
            # exact p_k < p* always, so the new block's argmax coordinate is the
            # best coordinate even if float p has saturated at p*.
            p=max(p,vmax); best_block=t; best_local=k
        else:
            raise RuntimeError("non-increasing pmax step; general multi-block coupling unsupported")
    return blocks

def tower_blocks(data,recipe):
    """recipe: list [seed,rle]; returns list of chains (list of blocks) and lengths."""
    chains=[]; lens=[]
    for seed,rle in recipe:
        ops=expand_rle(rle)
        ch=chain_blocks(data,seed,ops)
        chains.append(ch)
        lens.append(seed+sum(21 if A=="n21" else 12 for A in ops))
    return chains,lens

# ----------------------------- block tables (scalar)
def block_table1(data,blocks,t,ell):
    """Table T[v_idx,w_idx,ds] for block t of a chain; v,w in {-1,0,1}."""
    b=blocks[t]; T=np.zeros((3,3,7))
    if b["kind"]=="atom":
        at=data.atoms[b["n"]]; val=(at["D16"].astype(np.int64)@ell.astype(np.int64))%7
        out=at["D"][:,b["j_out"]].astype(np.int64)
        for wi,wv in enumerate((-1,0,1)):
            m=out==wv
            if m.any():
                T[:,wi,:] += 0  # unused v index; fill all? only v index irrelevant
                T[1,wi,:]=np.bincount(val[m],weights=at["P"][m],minlength=7)
        # atom table has no input v; represent as T[1,wi,:]
        return T,True
    A=b["kind"]; kout=b["out_local"]
    for vi,vv in enumerate((-1,0,1)):
        cidx={-1:6,0:0,1:1}[vv]
        cd=data.coset[A][cidx]; rows16=cd["rows16"]; w=cd["w"]; Z=cd["Z"]
        val=(rows16.astype(np.int64)@ell.astype(np.int64))%7
        out=cd["rows"][:,kout].astype(np.int64)
        for wi,wv in enumerate((-1,0,1)):
            m=out==wv
            if m.any():
                T[vi,wi,:]=np.bincount(val[m],weights=w[m],minlength=7)/Z
    return T,False

def apply_chain1(data,blocks,ell):
    """Scalar functional distribution (7-vector) along one chain."""
    T,isatom=block_table1(data,blocks,0,ell[:blocks[0]["n"]])
    if not isatom: raise RuntimeError
    # initial P[w,s]
    P=T[1].copy()  # (3,7)
    off=blocks[0]["n"]
    for t in range(1,len(blocks)):
        b=blocks[t]; n=b["n"]
        ell_t=ell[off:off+n]; off+=n
        T,_=block_table1(data,blocks,t,ell_t)
        # M[(v,s),(w,ss)] = T[v,w,(ss-s)%7]
        Pn=np.zeros((3,7))
        for v in range(3):
            for s in range(7):
                pv=P[v,s]
                if pv==0.0: continue
                for w in range(3):
                    Tv=T[v,w]
                    if Tv.any():
                        idx=(np.arange(7)+s)%7
                        Pn[w,idx]+=pv*Tv
        P=Pn
    return P.sum(axis=0)

def apply_chain1_fast(data,blocks,ell,Mmats=None):
    """Same as apply_chain1 but uses dense 21x21 matrices (optional cache)."""
    # build matrices for each block
    P=None
    off=0
    Ms=[]
    for t,b in enumerate(blocks):
        n=b["n"]; ell_t=ell[off:off+n]; off+=n
        if t==0:
            T,isat=block_table1(data,blocks,0,ell_t)
            P=T[1].copy()
            continue
        T,_=block_table1(data,blocks,t,ell_t)
        M=np.zeros((21,21))
        for v in range(3):
            for s in range(7):
                row=v*7+s
                for w in range(3):
                    for d in range(7):
                        M[row,w*7+(s+d)%7]=T[v,w,d]
        Ms.append(M)
        P=(P.reshape(-1)@M).reshape(3,7)
    return P.sum(axis=0)

# ----------------------------- two-functional tables
def block_table2(data,blocks,t,ell1,ell2):
    b=blocks[t]; T=np.zeros((3,3,7,7))
    if b["kind"]=="atom":
        at=data.atoms[b["n"]]
        v1=(at["D16"].astype(np.int64)@ell1.astype(np.int64))%7
        v2=(at["D16"].astype(np.int64)@ell2.astype(np.int64))%7
        out=at["D"][:,b["j_out"]].astype(np.int64)
        for wi,wv in enumerate((-1,0,1)):
            m=out==wv
            if m.any():
                H=np.bincount(v1[m]*7+v2[m],weights=at["P"][m],minlength=49).reshape(7,7)
                T[1,wi]=H
        return T,True
    A=b["kind"]; kout=b["out_local"]
    for vi,vv in enumerate((-1,0,1)):
        cidx={-1:6,0:0,1:1}[vv]
        cd=data.coset[A][cidx]; r16=cd["rows16"].astype(np.int64); w=cd["w"]; Z=cd["Z"]
        v1=(r16@ell1.astype(np.int64))%7
        v2=(r16@ell2.astype(np.int64))%7
        out=cd["rows"][:,kout].astype(np.int64)
        for wi,wv in enumerate((-1,0,1)):
            m=out==wv
            if m.any():
                H=np.bincount(v1[m]*7+v2[m],weights=w[m],minlength=49).reshape(7,7)
                T[vi,wi]=H/Z
    return T,False

def apply_chain2(data,blocks,ell1,ell2):
    T,isatom=block_table2(data,blocks,0,ell1[:blocks[0]["n"]],ell2[:blocks[0]["n"]])
    P=T[1].copy()  # (3,7,7)
    off=blocks[0]["n"]
    for t in range(1,len(blocks)):
        b=blocks[t]; n=b["n"]
        e1=ell1[off:off+n]; e2=ell2[off:off+n]; off+=n
        T,_=block_table2(data,blocks,t,e1,e2)
        M=np.zeros((147,147))
        for v in range(3):
            for s1 in range(7):
                for s2 in range(7):
                    row=v*49+s1*7+s2
                    for w in range(3):
                        for d1 in range(7):
                            for d2 in range(7):
                                tv=T[v,w,d1,d2]
                                if tv!=0.0:
                                    col=w*49+((s1+d1)%7)*7+((s2+d2)%7)
                                    M[row,col]=tv
        P=(P.reshape(-1)@M).reshape(3,7,7)
    return P.sum(axis=0).reshape(-1)

# ----------------------------- additive chains
def conv7(dist_list):
    out=np.zeros(7); out[0]=1.0
    for p in dist_list:
        nxt=np.zeros(7)
        for s in range(7):
            if out[s]:
                nxt[(np.arange(7)+s)%7]+=out[s]*p
        out=nxt
    return out

def conv49(dist_list):
    out=np.zeros(49); out[0]=1.0
    for p in dist_list:
        nxt=np.zeros(49)
        for s in range(49):
            if out[s]:
                a,b=divmod(s,7)
                for t in range(49):
                    if p[t]:
                        c,d=divmod(t,7)
                        nxt[((a+c)%7)*7+(b+d)%7]+=out[s]*p[t]
        out=nxt
    return out

def dist_rank1(data,chains,ell):
    """Marginal distribution of ell.y for additive product of chains."""
    dists=[]; off=0
    for blocks in chains:
        n=sum(b["n"] for b in blocks)
        dists.append(apply_chain1(data,blocks,ell[off:off+n])); off+=n
    return conv7(dists)

def dist_rank2(data,chains,ell1,ell2):
    dists=[]; off=0
    for blocks in chains:
        n=sum(b["n"] for b in blocks)
        d=apply_chain2(data,blocks,ell1[off:off+n],ell2[off:off+n])
        dists.append(d); off+=n
    return conv49(dists)

def total_len(chains):
    return sum(sum(b["n"] for b in blocks) for blocks in chains)


# ----------------------------- cached chain evaluators
class ChainCache1:
    def __init__(self,data,blocks):
        self.data=data; self.blocks=blocks
        self.init_cache={}; self.M_cache={}
    def _init(self,ell0):
        key=ell0.tobytes()
        if key not in self.init_cache:
            T,_=block_table1(self.data,self.blocks,0,ell0)
            self.init_cache[key]=T[1].reshape(-1).copy()
        return self.init_cache[key]
    def _M(self,t,ell_t):
        key=ell_t.tobytes()
        d=self.M_cache.setdefault(t,{})
        if key not in d:
            T,_=block_table1(self.data,self.blocks,t,ell_t)
            M=np.zeros((21,21))
            for v in range(3):
                for s in range(7):
                    row=v*7+s
                    for w in range(3):
                        for dd in range(7):
                            M[row,w*7+(s+dd)%7]=T[v,w,dd]
            d[key]=M
        return d[key]
    def eval(self,ell):
        P=self._init(ell[:self.blocks[0]["n"]])
        off=self.blocks[0]["n"]
        for t in range(1,len(self.blocks)):
            n=self.blocks[t]["n"]
            M=self._M(t,ell[off:off+n]); off+=n
            P=P@M
        return P.reshape(3,7).sum(axis=0)

class ChainCache2:
    def __init__(self,data,blocks):
        self.data=data; self.blocks=blocks
        self.init_cache={}; self.M_cache={}
    def _init(self,e10,e20):
        key=(e10.tobytes(),e20.tobytes())
        if key not in self.init_cache:
            T,_=block_table2(self.data,self.blocks,0,e10,e20)
            self.init_cache[key]=T[1].reshape(-1).copy()
        return self.init_cache[key]
    def _M(self,t,e1,e2):
        key=(e1.tobytes(),e2.tobytes())
        d=self.M_cache.setdefault(t,{})
        if key not in d:
            T,_=block_table2(self.data,self.blocks,t,e1,e2)
            # M[(v,s1,s2),(w,ss1,ss2)] = T[v,w,(ss1-s1)%7,(ss2-s2)%7]
            M=np.zeros((147,147))
            vs=np.arange(3)[:,None,None]
            s1=np.arange(7)[None,:,None]; s2=np.arange(7)[None,None,:]
            row=(vs*49+s1*7+s2)  # (3,7,7)
            for w in range(3):
                for d1 in range(7):
                    for d2 in range(7):
                        tv=T[:,w,d1,d2]
                        if not tv.any(): continue
                        col=w*49+((s1+d1)%7)*7+((s2+d2)%7)+vs*0
                        vals=np.broadcast_to(tv[:,None,None],(3,7,7))
                        M[row.ravel(),col.ravel()]+=vals.ravel()
            d[key]=M
        return d[key]
    def eval(self,ell1,ell2):
        n0=self.blocks[0]["n"]
        P=self._init(ell1[:n0],ell2[:n0])
        off=n0
        for t in range(1,len(self.blocks)):
            n=self.blocks[t]["n"]
            M=self._M(t,ell1[off:off+n],ell2[off:off+n]); off+=n
            P=P@M
        return P.reshape(3,7,7).sum(axis=0).reshape(-1)

def dist_rank1_cached(data,chains,ell):
    dists=[]; off=0
    for blocks in chains:
        n=sum(b["n"] for b in blocks)
        cc=ChainCache1(data,blocks)
        dists.append(cc.eval(ell[off:off+n])); off+=n
    return conv7(dists)
