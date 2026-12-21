import json, numpy as np
from pathlib import Path
CAM=None; HERE=Path(__file__).resolve().parent
for q in HERE.parents:
    if (q/'runs/phase9').is_dir(): CAM=q; break
D=json.load(open(CAM/'runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'))
def W(s):
    M=np.eye(7)
    for i in range(7): M[i,(i+1)%7]=s; M[i,(i-1)%7]=s
    return np.kron(M,M)
for o in D:
    if abs(o['s']-.56)<1e-9 or abs(o['s']-.58)<1e-9 or abs(o['s']-.6)<1e-9:
        p=np.array(o['p']); p/=p.sum(); M=W(o['s']); m=p@M@p
        par=np.zeros(49); pavg=np.zeros(49); pavg2=np.zeros(49)
        # translation average over Z7^2
        for a in range(7):
            for b in range(7):
                idx=[7*((i+a)%7)+((j+b)%7) for i in range(7) for j in range(7)]
                q=np.zeros(49); q[idx]=p
                pavg+=q/49
        # swap average
        psw=np.zeros(49)
        for i in range(7):
            for j in range(7):
                psw[7*j+i]+=p[7*i+j]
        # dihedral average of translations and swap
        full=np.zeros(49)
        perms=[]
        for swap in (0,1):
            for s0 in (1,-1):
                for s1 in (1,-1):
                    for t0 in range(7):
                        for t1 in range(7):
                            perm=[]
                            for i in range(7):
                                for j in range(7):
                                    x=(i,j)
                                    if swap: x=(x[1],x[0])
                                    y0=(s0*x[0]+t0)%7; y1=(s1*x[1]+t1)%7
                                    perm.append(7*y0+y1)
                            perms.append(tuple(perm))
        for perm in set(perms):
            q=np.zeros(49); q[list(perm)]=p; full+=q/len(set(perms))
        print('s',o['s'],'m',m,'transavg m',pavg@M@pavg,'diff',pavg@M@pavg-m,'sumavg',pavg.sum())
        print('   swapavg m',psw@M@psw-m,'fullavg m',full@M@full-m)
        print('   pavg minmax',pavg.min(),pavg.max(),'support count>1e-9',int((pavg>1e-9).sum()))
