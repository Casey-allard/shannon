import numpy as np, math, json, time, os

BASE = os.path.dirname(os.path.abspath(__file__))
GRID = os.path.join(BASE, '../../phase1/itgap-proof/minimizers_grid.npz')

u1 = 1/(2*math.cos(math.pi/7))
th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
S_LIST = [u1, 0.56, 0.58, 0.60]

A = np.zeros((7,7))
for i in range(7):
    A[i,(i+1)%7] = 1; A[i,(i-1)%7] = 1

def Wmat(s): return np.eye(7) + s*A

def tapply(vec, W, n):
    q = vec.reshape((7,)*n)
    for ax in range(n):
        q = np.tensordot(W, q, axes=([1],[ax]))
        q = np.moveaxis(q, 0, ax)
    return q.ravel()

def entropy(p):
    q = p[p>0]
    return float(-(q*np.log(q)).sum())

def kkt(p, s, n, tol=1e-13):
    W = Wmat(s); Wp = tapply(p, W, n); m = float(p@Wp)
    S = p > tol; Z = ~S
    on = np.abs(Wp[S]-m).max() if S.any() else 0.0
    slack = (Wp[Z]-m).min() if Z.any() else float('inf')
    return dict(m=m, on=float(on), slack=float(slack), supp=int(S.sum()),
                rayleigh=float(p@Wp))

def main():
    z = np.load(GRID)
    out = {'u1':u1, 'theta':th, 'rows':[]}
    for s in S_LIST:
        key = '%.6f'%s
        p1 = z['p1_'+key].astype(float); p2 = z['p2_'+key].astype(float)
        p5 = np.kron(np.kron(p1, p2), p2)
        H5 = entropy(p5); H1 = entropy(p1); H2 = entropy(p2)
        k5 = kkt(p5, s, 5)
        k1 = kkt(p1, s, 1); k2 = kkt(p2, s, 2)
        D5 = (H5 + math.log(k5['m']))/5
        D1 = (H1 + math.log(k1['m']))
        D2 = (H2 + math.log(k2['m']))/2
        D5p = (D1 + 4*D2)/5
        # also verify p4 == p2 kron p2 and p3 == p1 kron p2
        p4 = z['p4_'+key].astype(float); p3 = z['p3_'+key].astype(float)
        d4 = float(np.abs(p4 - np.kron(p2,p2)).max())
        d3 = float(np.abs(p3 - np.kron(p1,p2)).max())
        # m1*m2^2 vs m5
        row = dict(s=float(s), key=key, m5=k5['m'], m1=k1['m'], m2=k2['m'],
                   m1m2sq=k1['m']*k2['m']**2,
                   D5=D5, D5_formula=D5p, D1=D1, D2=D2,
                   H5=H5, H1=H1, H2=H2,
                   kkt_on=k5['on'], kkt_slack=k5['slack'], supp5=k5['supp'],
                   supp1=k1['supp'], supp2=k2['supp'],
                   dist_p4=d4, dist_p3=d3,
                   k1_on=k1['on'], k2_on=k2['on'], k1_slack=k1['slack'], k2_slack=k2['slack'])
        out['rows'].append(row)
        print(json.dumps(row))
    with open(os.path.join(BASE,'sp5_table.json'),'w') as f:
        json.dump(out, f, indent=1)
    print('theta', th, 'u1', u1)

if __name__ == '__main__':
    main()