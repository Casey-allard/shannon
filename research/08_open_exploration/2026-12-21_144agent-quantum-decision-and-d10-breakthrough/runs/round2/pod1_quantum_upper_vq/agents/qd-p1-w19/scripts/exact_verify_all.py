#!/usr/bin/env python3
"""Exact integer/rational verification of the sharp construction family.

Base blocks (integer vectors):
  d=1 sum 3, d=2 sum 7, d=3 sum 10, d=4 sum 14.
Then orthogonal direct sums give f(d) >= floor(7d/2) for all d>=1.
All arithmetic is exact over Q (integers); no floating point is used.
"""
from fractions import Fraction
import json

# Each base block: list of (message, column, tuple_coords)
def base_d1():
    return [(0,0,(1,)), (1,2,(1,)), (2,4,(1,))]

def base_d2():
    return [
      (0,0,(1,1)), (0,1,(1,0)),
      (2,2,(0,1)), (2,3,(2,1)),
      (3,4,(-1,2)),
      (1,5,(2,1)), (1,6,(1,-1)),
    ]

def base_d3():
    return [
      (0,5,(1,0,-1)),
      (1,2,(0,1,0)), (1,3,(0,0,1)), (1,1,(1,0,0)),
      (2,5,(1,-2,1)), (2,4,(0,1,0)),
      (3,3,(1,0,0)), (3,6,(1,1,1)), (3,0,(0,1,0)),
      (4,1,(0,0,1)),
    ]

def base_d4():
    return [
      (0,3,(1,0,0,0)), (0,5,(2,0,0,1)),
      (1,0,(0,2,0,1)), (1,4,(0,1,0,0)),
      (2,6,(0,0,1,0)), (2,2,(0,1,1,0)),
      (3,1,(1,1,-1,-2)), (3,4,(0,0,1,0)),
      (4,5,(1,0,0,-2)), (4,6,(1,1,0,-2)),
      (5,0,(-5,1,0,-2)), (5,1,(-6,1,-1,-2)),
      (6,3,(0,0,0,1)), (6,2,(0,1,-1,1)),
    ]

BASE={1:base_d1,2:base_d2,3:base_d3,4:base_d4}

def direct_sum(blocks):
    """blocks: list of (d, list[(msg,col,vec)]).  Returns d, slots with
    messages renamed disjointly and vectors padded block-diagonally."""
    total_d=sum(d for d,_ in blocks)
    out=[]; offset=0; msg_offset=0; dimension_shift=0
    for d,slots in blocks:
        for msg,col,vec in slots:
            padded=tuple([0]*dimension_shift)+tuple(vec)+tuple([0]*(total_d-dimension_shift-d))
            out.append((msg+msg_offset,col,padded))
        msg_offset += max(m for m,c,v in slots)+1
        dimension_shift += d
    return total_d,out

def decompose(d):
    if d in BASE:
        return [(d, BASE[d]())]
    if d==0:
        return []
    # use 4-blocks plus remainder
    blocks=[]
    while d>=4:
        blocks.append((4,BASE[4]())); d-=4
    if d>0:
        blocks.append((d,BASE[d]()))
    return blocks

def rank_Q(rows):
    A=[[Fraction(x) for x in row] for row in rows]
    if not A: return 0
    nc=len(A[0]); r=0
    for c in range(nc):
        piv=None
        for i in range(r,len(A)):
            if A[i][c]!=0: piv=i; break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][c]!=0:
                f=A[i][c]; A[i]=[a-f*b for a,b in zip(A[i],A[r])]
        r+=1
        if r==len(A): break
    return r

def verify(d):
    dim,slots=direct_sum(decompose(d))
    assert dim==d
    n=len(slots)
    forbidden=[]
    for a in range(n):
        i,b,va=slots[a]
        for c in range(a+1,n):
            j,bp,vb=slots[c]
            if i==j: continue
            if min((b-bp)%7,(bp-b)%7)<=1:
                forbidden.append((a,c))
    bad=[]
    for a,c in forbidden:
        va=slots[a][2]; vc=slots[c][2]
        if sum(x*y for x,y in zip(va,vc))!=0: bad.append((a,c))
    msgs=sorted(set(i for i,b,v in slots))
    dims={}
    for i in msgs:
        rows=[v for (jj,b,v) in slots if jj==i]
        dims[i]=rank_Q(rows)
    total=sum(dims.values())
    return {
      "d":d,"n_slots":n,"n_messages":len(msgs),
      "n_forbidden_pairs":len(forbidden),
      "nonzero_forbidden_inner_products":bad,
      "all_forbidden_orthogonal_exactly":len(bad)==0,
      "sum_dim_V_i":total,
      "floor_7d_over_2":(7*d)//2,
      "attains_upper_bound":total==(7*d)//2,
      "dim_V_i":dims,
    }

if __name__=='__main__':
    results={}
    allok=True
    for d in range(1,13):
        r=verify(d); results[str(d)]=r
        ok=r['all_forbidden_orthogonal_exactly'] and r['attains_upper_bound']
        allok=allok and ok
        print('d=%2d slots=%2d messages=%2d sum=%3d floor(7d/2)=%3d exact_orth=%s'%(
            d,r['n_slots'],r['n_messages'],r['sum_dim_V_i'],r['floor_7d_over_2'],r['all_forbidden_orthogonal_exactly']))
    out={"all_exact_and_attain":"see per_d", "all_ok":allok,
         "per_d":{k:{"d":v["d"],"n_slots":v["n_slots"],"n_messages":v["n_messages"],
                      "n_forbidden_pairs":v["n_forbidden_pairs"],
                      "all_forbidden_orthogonal_exactly":v["all_forbidden_orthogonal_exactly"],
                      "sum_dim_V_i":v["sum_dim_V_i"],
                      "floor_7d_over_2":v["floor_7d_over_2"],
                      "attains_upper_bound":v["attains_upper_bound"]}
                 for k,v in results.items()},
         "base_blocks":{
            "d1":[{"message":m,"column":b,"vector":list(v)} for m,b,v in BASE[1]()],
            "d2":[{"message":m,"column":b,"vector":list(v)} for m,b,v in BASE[2]()],
            "d3":[{"message":m,"column":b,"vector":list(v)} for m,b,v in BASE[3]()],
            "d4":[{"message":m,"column":b,"vector":list(v)} for m,b,v in BASE[4]()],
         }}
    with open('outputs/exact_verify_all.json','w') as f: json.dump(out,f,indent=1)
    print('ALL_OK',allok)
