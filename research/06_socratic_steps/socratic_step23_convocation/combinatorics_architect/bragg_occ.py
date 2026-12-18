import numpy as np
V=np.array([list(map(int,l.split())) for l in open('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt') if l.strip()])
u=np.array([1,3,6,6,0]); vals=(V@u)%7
print('occupancy along top Bragg freq (1,3,6,6,0):', np.bincount(vals,minlength=7))
v=np.array([0,1,3,6,1]); vals=(V@v)%7
print('occupancy along (0,1,3,6,1):', np.bincount(vals,minlength=7))
# also for 108: find top Fourier freq
V4=np.array([list(map(int,l.split())) for l in open('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt') if l.strip()])
arr=np.zeros((7,)*4)
for x in V4: arr[tuple(x)]+=1
S4=np.fft.fftn(arr).ravel(); mag=np.abs(S4)
ind=np.argsort(mag)[::-1][:12]
def dig(i,d):
    r=[]
    for _ in range(d): r.append(i%7); i//=7
    return tuple(r[::-1])
for i in ind:
    f=dig(int(i),4); print(f, 'ratio %.3f'%(mag[i]/len(V4)), 'wt',sum(1 for z in f if z!=0), 'occ', np.bincount((V4@np.array(f))%7,minlength=7))
