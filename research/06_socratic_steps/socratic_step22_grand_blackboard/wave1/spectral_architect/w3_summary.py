import numpy as np, json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
RES='results'
for fn in sorted(os.listdir(RES)):
    if fn.startswith('w3_best_') and fn.endswith('.json'):
        j=json.load(open(os.path.join(RES,fn))); d=j['d']; k=j['k']
        psi=j['psi']; chord=(TH**(d-k))*(TL**k)
        print('d=%d k=%d theta=%.3f psi=%.6f root=%.6f chordroot=%.6f ratio=%.5f support=%s'%(
            d,k,k/d,psi,psi**(1/d),chord**(1/d),psi/chord, j.get('source','')[:20]))
