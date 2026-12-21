import numpy as np, os, time
D=os.path.dirname(os.path.abspath(__file__))
paths={"d4_108":"inputs/seed_d4_108.txt","d5_367":"inputs/seed_d5_367.txt","d6_1109":"inputs/seed_d6_1109.txt","d7_3686":"inputs/seed_d7_3686.txt","d7_3670":"inputs/d7_WIT_STRIKE3_3670_coords.txt","d8_12143":"inputs/d8_stage21_12143.txt"}
Eknown={"d4_108":249980,"d5_367":6674267,"d6_1109":55111833,"d7_3686":1871432138,"d7_3670":3338803234,"d8_12143":38051304563}
dims={"d4_108":4,"d5_367":5,"d6_1109":6,"d7_3686":7,"d7_3670":7,"d8_12143":8}
def load(p):
    with open(p) as f:
        return np.array([[int(x) for x in l.split()] for l in f if l.strip() and not l.startswith('#')],dtype=np.int64)
for name in paths:
    P=load(os.path.join(D,paths[name])); d=dims[name]; N=7**d; M=len(P)
    x=np.zeros((7,)*d,dtype=np.float64)
    for row in P: x[tuple(row)]=1.0
    t=time.time(); F=np.fft.fftn(x); ft=time.time()-t
    S2=float(np.sum(np.abs(F)**2)); S4=float(np.sum(np.abs(F)**4)); S8=float(np.sum(np.abs(F)**8))
    E=Eknown[name]
    print(name,'M',M,'N',N,'rho',M/N)
    print('  S2/(NM)-1',S2/(N*M)-1,' S4/(N E)-1',S4/(N*E)-1,' S4',S4,' N*E',N*E)
    print('  S8',S8,' L8hat_norm=',(S8/N**8)**(1/8),' S8/N^? ', ' fft_time',round(ft,2))
    # normalized Fourier moments
    print('  sum|hat_norm|^8=',S8/N**8,' (sum|hat_norm|^8)^(1/8)=',(S8/N**8)**(1/8))
