#!/usr/bin/env python3
"""Root identity and root-geometry diagnostics for the blackboard pools (n=3).

Reconstructs p from each recorded support by solving W_SS p = m*1, then builds
  G(t)=sum_k q(a=k) t^k,  roots t_j,  u_j=1/(1-t_j).
The exact identity D_o = -sum_j u_j^2 is checked; root-pair angles are recorded.
This script is float64 only; the algebraic identity itself is proved in README.md.
"""
import gzip, json, math
from pathlib import Path
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'lakefile.toml').exists())
P = ROOT / 'research/08_open_exploration/2026-12-18_spc-proof-blackboard/checks/marginals'

def build_W(s):
    A = np.zeros((7,7))
    for i in range(7):
        A[i,(i+1)%7] = A[i,(i-1)%7] = 1.0
    W1 = np.eye(7) + s*A
    O = np.ones((7,7))
    A3 = sum(np.kron(np.kron(A if k == 0 else O, A if k == 1 else O),
                     A if k == 2 else O) for k in range(3))
    return np.kron(np.kron(W1,W1),W1), A3

def point_stats(W, A, S, m_ref=None, C1_ref=None):
    """Solve a support and return q, roots, angle/radius of a complex pair, Do."""
    S = np.asarray(sorted(S), dtype=int)
    Ws = W[np.ix_(S,S)]
    z = np.linalg.solve(Ws, np.ones(len(S))); ps = z/z.sum(); m = 1.0/z.sum()
    if m_ref is not None and abs(m-m_ref) > 1e-12*max(1,abs(m)):
        raise AssertionError(('m mismatch',m,m_ref))
    Q = np.outer(ps,ps)*Ws/m; As = A[np.ix_(S,S)]
    q = np.bincount(As.ravel().astype(int), weights=Q.ravel(), minlength=4).astype(float)
    if abs(q.sum()-1) > 1e-12: raise AssertionError(('q sum',q.sum()))
    roots = np.roots(q[::-1]); u = 1.0/(1.0-roots)
    E = float(sum(k*q[k] for k in range(4)))
    Do = float(sum(k*k*q[k] for k in range(4)) - E*E - E)
    Droot = float(-(u*u).sum().real)
    if abs(Droot-Do) > 1e-10: raise AssertionError(('root identity',Do,Droot))
    im = np.abs(roots.imag)
    if im.max() > 1e-10*max(1.0,np.abs(roots).max()):
        jc = int(np.argmax(im)); uc = u[jc]
        phi = float(np.degrees(abs(np.angle(uc)))); rho = float(abs(uc))
        pair = float(-2.0*(uc*uc).real); tmod = float(abs(roots[jc]))
        roots_out = [float(x.real) if abs(x.imag)<1e-10 else [float(x.real),float(x.imag)] for x in roots]
    else:
        phi=0.0; rho=0.0; pair=0.0; tmod=0.0
        roots_out = [float(x.real) for x in roots]
    return dict(m=m, q=[float(x) for x in q], roots=roots_out, phi=phi, rho=rho,
                pair=pair, tmod=tmod, Do=Do, Droot=Droot, m_ref=m_ref, C1_ref=C1_ref)

def analyse(path):
    D=json.load(gzip.open(path,'rt')); s=D['s']; W,A=build_W(s)
    rows=[]
    for i,pt in enumerate(D['points']):
        st=point_stats(W,A,pt['support'],pt['m'],pt['C1'])
        st.update(i=i, C1=float(pt['C1']), below=bool(pt['m']<D['T']), q3=st['q'][3])
        rows.append(st)
    return D, rows

def main():
    out={}
    for fn in ['pool_s0600.json.gz','pool_s0615.json.gz']:
        D,rows=analyse(P/fn)
        neg=[r for r in rows if r['C1']<=0]; pos=[r for r in rows if r['C1']>0]
        inw=[r for r in rows if 45.0<r['phi']<135.0]
        out[fn]=dict(N=len(rows), n_below_T=int(D['n_below_T']), n_C1_nonpositive=len(neg),
                     max_identity_residual=float(max(abs(r['Droot']-r['Do']) for r in rows)),
                     in_wedge=len(inw), in_wedge_neg=sum(45.0<r['phi']<135.0 for r in neg),
                     phi_neg=[float(min(r['phi'] for r in neg)),float(max(r['phi'] for r in neg))] if neg else None,
                     phi_pos_max=float(max(r['phi'] for r in pos)),
                     neg=[{k:r[k] for k in ['i','m','C1','phi','rho','pair','q3','below']} for r in neg],
                     examples_max_phi=[{k:r[k] for k in ['i','m','C1','phi','rho','pair','q3','below']} for r in sorted(rows,key=lambda r:-r['phi'])[:5]])
        print('\n===',fn,'N=',len(rows),'C1<=0:',len(neg),'belowT:',D['n_below_T'])
        print('max |Droot-Do| =',out[fn]['max_identity_residual'],'; in wedge',len(inw),'/',len(rows))
        print('neg:',neg)
        print('top phi:',sorted(rows,key=lambda r:-r['phi'])[:5])
        for f in ['phi','rho','pair','q3','tmod','Do']:
            nr=[r[f] for r in neg]; pr=[r[f] for r in pos]
            print('range',f,'neg',min(nr),max(nr),'pos',min(pr),max(pr),'disjoint',max(nr)<min(pr) or max(pr)<min(nr))
    (Path(__file__).parent/'pool_root_summary.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__ == '__main__':
    main()