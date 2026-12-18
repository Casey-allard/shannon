#!/usr/bin/env python3
"""Fourier / OA-strength profile of the exact small-n optimal codes (10, 33, 108, 367)."""
import json, math, itertools, sys, time
import numpy as np

Q=7; THETA=3.3176672073940954
BASE='/home/callard/shannon/external/c7_proof_bundle/certificates/'

def types(d):
    out=[]
    for a in range(d+1):
        for b in range(d-a+1):
            for c in range(d-a-b+1):
                out.append((a,b,c,d-a-b-c))
    return out

def cls(v): return min(v%7, (-v)%7)

def type_of_diff(x,y,d):
    t=[0,0,0,0]
    for i in range(d): t[cls(y[i]-x[i])] += 1
    return tuple(t)

def type_law(words,d):
    ty=types(d); ti={t:i for i,t in enumerate(ty)}
    cnt=np.zeros(len(ty))
    for x in words:
        for y in words:
            cnt[ti[type_of_diff(x,y,d)]] += 1
    return ty, cnt/len(words)

def fourier_type_mass(words,d):
    # brute force over all frequencies via FFT-like (7^d up to 16807 for d=5; fine)
    n=7**d
    # map each word to int index (little endian)
    f=np.zeros(n, dtype=complex)
    for w in words:
        idx=0; m=1
        for x in w: idx += int(x)*m; m*=7
        f[idx]=1.0
    F=np.fft.fftn(f.reshape([7]*d))
    P=(np.abs(F)**2)
    # aggregate by type
    ty=types(d); ti={t:i for i,t in enumerate(ty)}
    agg=np.zeros(len(ty))
    # iterate over integer frequency indices decode digits
    flat=P.ravel()
    for idx in range(n):
        z=idx; t=[0,0,0,0]
        for _ in range(d):
            v=z%7; z//=7; t[cls(v)] += 1
        agg[ti[tuple(t)]] += flat[idx]
    return ty, agg

def main():
    files={'d2':BASE+'witness_k2_10.json','d3':BASE+'witness_k3_33.json','d4':BASE+'witness_k4_108.json','d5':BASE+'witness_k5_367.json'}
    out={}
    for key,fn in files.items():
        d=int(key[1:])
        J=json.load(open(fn)); words=[tuple(w) for w in J['words']]; n=len(words)
        # independence check
        bad=0
        for i in range(n):
            for j in range(i+1,n):
                if all(cls(words[i][k]-words[j][k]) <= 1 for k in range(d)): bad+=1
        ty, a = type_law(words,d)
        ty2, Qm = fourier_type_mass(words,d)
        # consistency K transform check (skip; direct is authoritative)
        # weight of a frequency type = n1+n2+n3
        wt = np.array([t[1]+t[2]+t[3] for t in ty])
        total=Qm.sum()
        rho = n/THETA**d
        # zero / near-zero types by weight
        scale = n*n  # Q_0 = |S|^2
        rec={'d':d,'n':n,'rho':rho,'bad_pairs':bad, 'total_parseval':float(total), 'expected_7d_n':7**d*n}
        for wv in range(0, d+1):
            sel = wt==wv
            rec['w%d'%wv] = {'ntypes': int(sel.sum()), 'mass': float(Qm[sel].sum()/total),
                             'max_over_Q0': float(Qm[sel].max()/scale) if sel.any() else None}
        # strength: largest t all Q_m zero (within 1e-12 relative)
        strength=0
        for wv in range(1,d+1):
            sel=wt==wv
            if sel.any() and np.abs(Qm[sel]).max() <= 1e-9*np.abs(Qm).max(): strength=wv
            else: break
        rec['strength']=strength
        # zero count by weight
        rec['zero_types'] = {str(wv): int(((wt==wv)&(np.abs(Qm)<=1e-9*np.abs(Qm).max())).sum()) for wv in range(0,d+1)}
        # type law entropy + support
        an=a/a.sum()
        rec['type_law_entropy']=float(-(an[an>0]*np.log(an[an>0])).sum())/d
        rec['type_law_support']=int((a>0).sum())
        rec['type_law_top']=sorted([(float(a[i]),ty[i]) for i in range(len(ty)) if a[i]>0], reverse=True)[:6]
        # conservation: sum_m w(m) Q_m / (theta^d |S|) with w = prod mu(coord)
        # Lovasz weights: mu(0)=1, mu(+-1)=u1, mu(+-2)=u2, mu(+-3)=0
        u1=0.8019377358; u2=0.3568958679
        w=np.array([ (1.0**t[0])*(u1**t[1])*(u2**t[2])*(0.0**t[3]) for t in ty])
        rec['conservation_LHS_over_thetadS']=float((w*Qm).sum()/(THETA**d*n))
        rec['Lovasz_1_minus_rho']=float(1-rho)
        out[key]=rec
        print(key, json.dumps(rec, default=str)[:1500], flush=True)
    json.dump(out, open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/construct_synth/probe_optima_out.json','w'), indent=1)
    print('saved')

if __name__=='__main__': main()