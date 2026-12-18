import numpy as np
V=np.array([list(map(int,l.split())) for l in open('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt') if l.strip()])
arr=np.zeros((7,)*5)
for v in V: arr[tuple(v)]+=1
S=np.fft.fftn(arr).ravel(); mag=np.abs(S)
def digits(i):
    d=[]
    for _ in range(5): d.append(i%7); i//=7
    return tuple(d[::-1])
ind=np.argsort(mag)[::-1][:25]
for i in ind:
    f=digits(int(i)); print(f, '|S|/k=%.3f'%(mag[i]/len(V)), 'wt', sum(1 for x in f if x!=0), 'sum%7', sum(f)%7)
print('wt histogram of mass:')
wts=np.array([sum(1 for x in digits(i) if x!=0) for i in range(7**5)])
for w in range(0,6):
    m=(wts==w); print(w, 'count',int(m.sum()), 'mass', float((mag[m]**2).sum()/(mag**2).sum()))
