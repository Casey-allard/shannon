import numpy as np, math, json
R=json.load(open('probe1_results.json'))
for n in ['1','2']:
  for row in R[n]:
    print('n=%s s=%.4f bias=%.4f argmax=%d ptop=%.4f'%(n,row['s'],row['bias'],row['bias_argmax'],row['pmax_over_m']))
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
for s in ['0.554958','0.600000']:
    p=z['p2_'+s]; F=np.fft.fftn(p.reshape(7,7)).ravel(); ab=np.abs(F); ab[0]=0
    idx=np.argsort(ab)[-8:][::-1]
    print('s',s,'top fourier modes (a,b)=idx//7,idx%7:',[(int(i//7),int(i%7),round(float(ab[i]),4), round(float(np.angle(F[i])),3)) for i in idx])

