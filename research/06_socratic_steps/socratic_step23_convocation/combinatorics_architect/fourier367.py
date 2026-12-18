import numpy as np, itertools
V=np.array([list(map(int,l.split())) for l in open('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt') if l.strip()])
d=5; N=7**d
# Fourier: build one-hot array and FFT over Z7^5 (numpy doesn't have general FFT; use direct matrix product via kron DFT)
F=np.exp(2j*np.pi/7)
# do sequential DFT using 7x7 matrix
arr=np.zeros((7,)*5)
for v in V: arr[tuple(v)]+=1
def dft(arr,axis):
    return np.tensordot(F**np.arange(7), arr, axes=([0],[axis])).swapaxes(0,axis)
# simpler: use np.fft.fftn
sh=np.fft.fftn(arr)
S=sh.ravel()
mag=np.abs(S)
ae=mag.argmax()
print('max |Shat|',mag.max(),'/',len(V),'=',mag.max()/len(V))
idx=np.unravel_index(ae, mag.shape); print('at freq',idx,'weight',sum(1 for x in idx if x!=0))
ind=np.argsort(mag)[::-1][:20]
for i in ind[:20]:
    f=np.unravel_index(i,mag.shape); print(f, round(float(mag[i]),1), round(float(mag[i])/len(V),3), 'wt', sum(1 for x in f if x!=0), 'sum', int(sum(f)%7))
print('sum |S|^2', (mag**2).sum(), 'N*k', N*len(V))
print('top1 share of (nonzero) mass', float(mag.max()**2/((mag**2).sum()-len(V)**2)))
