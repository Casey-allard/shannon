import sys,json,math,numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent)); import lib94_copy as L
R=np.load('../../../../phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
U=1/(2*math.cos(math.pi/7)); tstar=np.array([0,0,3,0,0,6,0],dtype=int)
def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
Rline=[float(R[code((c*tstar)%7)]) for c in range(7)]
eng=L.N21CosetEngine()
cache={}
def coset(tv):
    key=tuple(int(x) for x in tv)
    if key not in cache:
        rows,wt=eng.coset(np.array(tv,dtype=int)); w=U**wt.astype(float); cache[key]=(rows,wt,w,w.sum(),w/w.sum())
    return cache[key]
def q_nonzero(tv):
    rows,wt,w,z,p=coset(tv); return np.array([float(p[rows[:,j]!=0].sum()) for j in range(21)])
def joint13(tv):
    rows,wt,w,z,p=coset(tv)
    J={}
    for j in range(21):
        for a in (-1,0,1):
            for b in (-1,0,1):
                m=(rows[:,j]==a)&(rows[:,13]==b)
                J[(j,a,b)]=float(p[m].sum())
    return J
# compare q21 rows w1
w1=json.load(open('../c7-e-w1/outputs/03_q_and_rate.json'))
q21_w1=np.array(w1['q21'])
for c in range(7):
    q=q_nonzero((c*tstar)%7)
    print('q21 c',c,'maxdiff vs w1 row',c,np.max(np.abs(q-q21_w1[c])))
# compute q63
def q63(t_target, verbose=False):
    # T=(tA=0,s=0,t=t_target)
    rows_t,wt_t,w_t,z_t,p_t=coset(t_target)
    f={w:U**(-Rline[w%7]) for w in (-1,0,1)}
    P13={c:{} for c in range(7)}
    for c in range(7):
        rc,_,_,_,pc=coset((c*tstar)%7)
        for v in (-1,0,1): P13[c][v]=float(pc[rc[:,13]==v].sum())
    g={w0:sum(P13[w0%7][v]*f[v] for v in (-1,0,1)) for w0 in (-1,0,1)}
    y10=rows_t[:,10]
    wg=np.array([g[int(v)] for v in y10])
    den=float((p_t*wg).sum())
    qout=np.zeros(63)
    # y0 coords 0..20
    for j in range(21):
        m=rows_t[:,j]!=0
        qout[j]=float((p_t[m]*wg[m]).sum()/den)
    # conditional H_j(c)=E_c[1_{x_j!=0} f(x13)]
    H=np.zeros((7,21))
    for c in range(7):
        J=joint13((c*tstar)%7)
        for j in range(21):
            s=0.0
            for a in (-1,0,1):
                for b in (-1,0,1):
                    if a!=0: s+=J[(j,a,b)]*f[b]
            H[c,j]=s
    # P_t(y10=w0)
    py10={w0:float(p_t[rows_t[:,10]==w0].sum()) for w0 in (-1,0,1)}
    # x0 coords 21..41
    for j in range(21):
        qout[21+j]=sum(py10[w0]*H[w0%7,j] for w0 in (-1,0,1))/den
    # x block 42..62 given x0_13=v
    Pv={v:sum(py10[w0]*P13[w0%7][v]*f[v] for w0 in (-1,0,1))/den for v in (-1,0,1)}
    Q={c:q_nonzero((c*tstar)%7) for c in range(7)}
    for m in range(21):
        qout[42+m]=sum(Pv[v]*Q[v%7][m] for v in (-1,0,1))
    if verbose: print('Pv',Pv,'den',den,'g',g,'py10',py10)
    return qout,Pv
qz,Pvz=q63(np.zeros(7,int),True)
ql,Pvl=q63(tstar,True)
w1qz=np.array(w1['q63_zero']); w1ql=np.array(w1['q63_low'])
print('q63_zero maxdiff',np.max(np.abs(qz-w1qz)),'argmaxdiff',np.argmax(np.abs(qz-w1qz)))
print('q63_low maxdiff',np.max(np.abs(ql-w1ql)))
print('q63_zero lowdiff per block',np.max(np.abs(qz[:21]-w1qz[:21])),np.max(np.abs(qz[21:42]-w1qz[21:42])),np.max(np.abs(qz[42:]-w1qz[42:])))
print('q63_low diff per block',np.max(np.abs(ql[:21]-w1ql[:21])),np.max(np.abs(ql[21:42]-w1ql[21:42])),np.max(np.abs(ql[42:]-w1ql[42:])))
# zero target q vectors exact check q63_zero first 21 should q21[0]; x0 block etc
print('Pvz',Pvz,'Pvl',Pvl)
# compute H63 fixed point from qz,ql
p=0.526047541800843515323827385989659804
for it in range(30):
    F=(1-p)*qz+p*ql
    k=int(np.argmax(F)); pn=max(p,float(F[k]))
    if abs(pn-p)<1e-16: break
    p=pn
print('pstar63 from our q',repr(p),'k',k,'F[p*]-p*',float(F.max()-p))
# gamma
R0=float(R[0]); Rmin=Rline[1]
# delta=R0-Rline[1]
delta=Rline[0]-Rline[1]
R63_0=qz.shape and 2.8400864301790016
gamma=(R63_0-delta*p)/63
print('gamma63',repr(gamma),'gamma21',(R0-delta*0.5260475418008435153)/21)
print('DETAIL zero: idx ours w1 diff')
for i in range(63):
    d=qz[i]-w1qz[i]
    if abs(d)>1e-10: print(i,round(qz[i],10),round(w1qz[i],10),round(d,10))
print('q63_zero[21:42]',np.round(qz[21:42],6))
print('w1            ',np.round(w1qz[21:42],6))
print('all zero diffs')
for i in range(63): print(i, f'{qz[i]-w1qz[i]:+.3e}', f'{ql[i]-w1ql[i]:+.3e}')
