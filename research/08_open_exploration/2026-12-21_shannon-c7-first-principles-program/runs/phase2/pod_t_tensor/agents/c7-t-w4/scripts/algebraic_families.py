"""Phase-2 w4: algebraic sparse families (circulant/symmetry, incidence, determinants)
with exact rank invariants and coordinate/block D4 certificate tests."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,math,time
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *

OUT=os.path.join(HERE,'..','outputs')
PRIMES=(2,3,5,7,11,101)
P3OFF,P3HE,P3SUP=load_hyperedges('p3')
F77OFF,HE77,SUP77=load_hyperedges('77')

def ranks_mods(T, primes=PRIMES):
    A=np.zeros((P,P,P),dtype=object)
    for t,v in T.items(): A[t]=v
    out={}
    for m in range(3):
        M=flatten_matrix(A,3,(m,))
        rr={str(p):int(rank_mod(M,p)) for p in primes}
        out[str((m,))]=rr
    return out

def q_rank_if_needed(T, mods):
    # if any mod rank is 7 then Q=7 is pinned for that mode; otherwise compute exact Q per mode
    A=np.zeros((P,P,P),dtype=object)
    for t,v in T.items(): A[t]=v
    res={}
    for m in range(3):
        rr=mods[str((m,))]
        if max(rr.values())==7:
            res[str((m,))]=7
        else:
            M=flatten_matrix(A,3,(m,))
            res[str((m,))]=int(rank_int_bareiss(M))
    return res

def tensor_fitting(T):
    sup=set(t for t,v in T.items() if v!=0)
    diag=all(T.get((v,v,v),0)!=0 for v in range(P))
    return diag

def escape_flags(O):
    Os=set(O)
    ep3=not any(set(e)<=Os for e in P3HE)
    e77=not any(set(e)<=Os for e in HE77)
    return ep3,e77

def analyze(name,T,support_kind=None,do_block=False):
    T={t:(v if isinstance(v,F) else F(int(v))) for t,v in T.items()}
    mods=ranks_mods(T)
    q=q_rank_if_needed(T,mods)
    coord=coordinate_cert(T)
    rec={"name":name,"nnz":sum(1 for v in T.values() if v!=0),
         "diag_nonzero":all(T.get((v,v,v),0)!=0 for v in range(P)),
         "mod_ranks":mods,"Q_ranks":q,"coord_cert":coord}
    O=[t for t,v in T.items() if v!=0 and not(t[0]==t[1]==t[2])]
    if support_kind=='p3': rec['escape_p3']=escape_flags(O)[0]
    if support_kind=='77': rec['escape_77']=escape_flags(O)[1]
    if support_kind=='both': rec['escape_p3'],rec['escape_77']=escape_flags(O)
    if do_block and not coord:
        bc=block_cert_mod(T,p=101)
        if bc:
            xq=verify_block_cert_Q(T,bc['blocks'])
            rec['block_cert_blocks']=bc['blocks']; rec['block_cert_Q_ok']=xq is not None
    return rec

# ---------------- circulant/symmetry supports ----------------
def circulant_escape(which):
    if which=='p3':
        off,he,supp=load_hyperedges('p3')
        # translation-invariant patterns (db,dc) in {-1,0,1}^2 offdiag
        pats=[(db,dc) for db in (-1,0,1) for dc in (-1,0,1) if (db,dc)!=(0,0)]
        def orb(p): return [((a)%P,(a+p[0])%P,(a+p[1])%P) for a in range(P)]
    else:
        off,he,supp=load_hyperedges('77')
        # all translation-invariant patterns allowed in F357
        allowed=set(support77('F357'))
        pats=[]
        for db in range(-2,3):
            for dc in range(-2,3):
                if db==0 and dc==0: continue
                t=(0,db%P,dc%P)
                if t in allowed:
                    # all translates allowed?
                    if all(((a)%P,(a+db)%P,(a+dc)%P) in allowed for a in range(P)):
                        pats.append((db,dc))
        pats=sorted(set(pats))
        def orb(p): return [((a)%P,(a+p[0])%P,(a+p[1])%P) for a in range(P)]
    esc=[]
    n=len(pats)
    for mask in range(1<<n):
        O=set()
        for i,p in enumerate(pats):
            if mask>>i & 1: O|=set(orb(p))
        if escape_free(O,he):
            esc.append((mask,sorted(O)))
    return pats,esc

def main():
    t0=time.time()
    out={'circulant':{},'algebraic':[],'cert_tests':[]}
    for which in ('p3','77'):
        pats,esc=circulant_escape(which)
        print(which,'translation patterns',len(pats),pats,'escape supports',len(esc),flush=True)
        sizes={}
        rows=[]
        for mask,O in esc:
            sizes[len(O)]=sizes.get(len(O),0)+1
            T=build_tensor({t:1 for t in O})
            r=ranks3_exact(T)
            qs=[r[k]['Q'] for k in ('(0,)','(1,)','(2,)')]
            rows.append({"patterns":[list(pats[i]) for i in range(len(pats)) if mask>>i&1],
                         "size":len(O),"O":[list(t) for t in O],"ranks_allones":r,"ranks_tuple":qs,
                         "coord_cert":coordinate_cert(T)})
            if any(x<7 for x in qs):
                print(' circ rankdrop',which,len(O),qs,flush=True)
        out['circulant'][which]={"patterns":pats,"num_escape":len(esc),"size_hist":sizes,"rows":rows}
        print(which,'escape size hist',sizes,flush=True)

    # ---------------- algebraic coefficient families on given supports ----------------
    # supports
    lead=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-pod-t','outputs','minimal_hitting.json')))
    O20=[tuple(t) for t in lead['O']]
    h77=json.load(open(os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','hitting77.json')))
    O34=[tuple(t) for t in h77['O_max_degeneration_free']]
    q4json=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json')))
    Q4=[tuple(t) for t,v in q4json['nonzero_entries'] if not(t[0]==t[1]==t[2])]
    supports={
        'O20_lead': (O20,'p3'),
        'O34_77': (O34,'77'),
        'O7_Q4': (Q4,'both'),
    }
    # Fano lines D={0,1,3} translates; collinear predicate
    lines=[frozenset(((a)%7,(a+1)%7,(a+3)%7)) for a in range(7)]
    def collinear(i,j,k):
        s={i,j,k}
        if len(s)<=2: return True
        return any(s<=L for L in lines)
    alpha_mat=np.zeros((P,P),dtype=int)
    for i in range(P):
        alpha_mat[i,i]=1
        alpha_mat[i,(i+1)%P]=1; alpha_mat[i,(i-1)%P]=1
    def coeff_functions(kind,t):
        i,j,k=t
        if kind=='ones': return 1
        if kind=='prod_linear': return (i+1)*(j+1)*(k+1)
        if kind=='poly_ijk': return 1+i*j*k
        if kind=='poly_binom': return math.comb(6,i)*math.comb(6,j)*math.comb(6,k)+ (1 if i==j==k else 0)
        if kind=='det_moment': return (j-i)*(k-i)*(k-j) + (1 if i==j==k else 0)
        if kind=='fano_collinear': return (1 if collinear(i,j,k) else 0) if i!=j or j!=k or i!=k else 1
        if kind=='adj_product':
            v=alpha_mat[i,j]*alpha_mat[j,k]*alpha_mat[k,i]
            return v if (i!=j or j!=k or i!=k) else 1
        if kind=='paley_char':
            qr={1,2,4}
            chi=lambda x: 0 if x%7==0 else (1 if x%7 in qr else -1)
            v=chi(j-i)*chi(k-i)
            return v if not(i==j==k) else 1
        if kind=='legendre_sum':
            qr={1,2,4}
            chi=lambda x: 0 if x%7==0 else (1 if x%7 in qr else -1)
            return chi(i+j+k)+(i==j==k)
        return 1
    kinds=['ones','prod_linear','poly_ijk','poly_binom','det_moment','fano_collinear','adj_product','paley_char','legendre_sum']
    for sname,(O,kindflag) in supports.items():
        for kind in kinds:
            entries={}
            for t in O:
                entries[t]=coeff_functions(kind,t)
            T=build_tensor(entries)
            # diagonal entries might be overwritten by build_tensor diag=1; preserve diagonal=1
            rec=analyze(f'{sname}__{kind}',T,support_kind=('p3' if kindflag=='p3' else ('77' if kindflag=='77' else 'both')),do_block=True)
            out['algebraic'].append(rec)
            if any(v<7 for v in rec['Q_ranks'].values()) or rec.get('coord_cert') or rec.get('block_cert_Q_ok'):
                print('ALG',rec['name'],'Q',rec['Q_ranks'],'mods',rec['mod_ranks'],'coord',rec['coord_cert'][:2],'block',rec.get('block_cert_Q_ok'),'esc',rec.get('escape_p3'),rec.get('escape_77'),flush=True)
    # roots of unity coefficients over F_29 and F_43 (primitive 7th root)
    def prim_root(p):
        for g in range(2,p):
            w=pow(g,(p-1)//7,p)
            if w!=1 and pow(w,7,p)==1:
                # ensure order 7
                if all(pow(w,d,p)!=1 for d in (1,2,3,4,5,6)): return w
        return None
    for p in (29,43):
        w=prim_root(p)
        for sname,(O,kindflag) in supports.items():
            for m in (1,2,3):
                entries={t:pow(w,(m*(t[0]+t[1]+t[2]))%7,p) for t in O}
                T=build_tensor(entries)
                T2={t:(v%p if isinstance(v,int) else v) for t,v in T.items()}
                mods=ranks_mods(T2,primes=(p,2,3))
                out['algebraic'].append({"name":f'{sname}__root_p{p}_m{m}',"nnz":sum(1 for v in T2.values() if v%p!=0),
                    "diag_nonzero":all(T2.get((v,v,v),0)%p!=0 for v in range(P)),
                    "mod_ranks":mods,"Q_ranks":{"note":"finite field only"}})
    # representative Q4 + O34 + rank6 check cert tests
    for sname,(O,kindflag) in supports.items():
        T=build_tensor({t:1 for t in O})
        rec={"name":sname+"_allones_certtest","coord_cert":coordinate_cert(T)}
        if not rec['coord_cert']:
            bc=block_cert_mod(T,p=101)
            if bc:
                xq=verify_block_cert_Q(T,bc['blocks'])
                rec['block_cert_blocks']=bc['blocks']; rec['block_cert_Q_ok']=xq is not None
        out['cert_tests'].append(rec)
        print('CERTTEST',rec['name'],'coord',rec['coord_cert'],'block',rec.get('block_cert_Q_ok'),rec.get('block_cert_blocks'),flush=True)
    with open(os.path.join(OUT,'algebraic_families.json'),'w') as fh:
        json.dump(out,fh,indent=1)
    print('done time',round(time.time()-t0,1),flush=True)
if __name__=='__main__': main()
