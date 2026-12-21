import math
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THB=7/TH
alphaC5={0:1,1:2,2:5,3:10,4:25,5:50,6:125,7:250}
alphaC7_lb={0:1,1:3,2:10,3:33,4:108,5:367,6:1109,7:3686}

def graph_data(a,b,c):
    n=5**a*7**b*7**c
    om=2**a*2**b*3**c
    has5=(a>=1) or (b>=3)   # C5 factor has C5 holes; C7^3 contains induced C5 (verified); lower powers no
    has7=(a>=2) or (b>=1)   # C5^2 contains induced C7; C7 has C7
    al=alphaC5[a]*alphaC7_lb[b]*(2**c)
    return n,om,has5,has7,al

def make4(p=1.1,nu5=1.3,nu7=1.09):
    c0=(3/7)*nu7
    def ev(a,b,c):
        n,om,has5,has7,al=graph_data(a,b,c)
        q=max((2.0/om)**p, (al/n)/c0)
        r=1.0/om
        if has5: r=min(r, ((5-1)/2)*nu5*q/5)
        if has7: r=min(r, ((7-1)/2)*nu7*q/7)
        return n*r
    return ev

SQ5=math.sqrt(5)
for p in [1.09,1.095,1.10,1.105,1.11,1.12,1.15,1.2]:
    ev=make4(p=p)
    singles={k:ev(*e) for k,e in [('C5',(1,0,0)),('C7',(0,1,0)),('Cbar7',(0,0,1)),('C5sq',(2,0,0)),('C7sq',(0,2,0)),('cross',(1,1,0))]}
    gate_ok=(singles['C5']>=SQ5 and singles['C7']<TH and singles['Cbar7']>THB and singles['C5sq']<=singles['C5']**2+1e-12
        and singles['C7sq']<=singles['C7']**2+1e-12 and singles['cross']<=singles['C7']*singles['Cbar7']+1e-12
        and singles['C7']*singles['Cbar7']>=7-1e-9)
    valid9=all(ev(a,b,c)>=al-1e-9 for (a,b,c),(n,om,h5,h7,al) in [((a,b,c),graph_data(a,b,c)) for a in range(3) for b in range(3) for c in range(2) if a+b+c==1 or (a,b,c) in [(2,0,0),(0,2,0),(1,1,0),(0,0,2),(1,0,1),(0,1,1)]])
    items=[(a,b,c) for a in range(0,4) for b in range(0,4) for c in range(0,3) if (a,b,c)!=(0,0,0)]
    fails=[]
    for g1 in items:
        for g2 in items:
            g3=tuple(g1[i]+g2[i] for i in range(3))
            deg=g3[0]+g3[1]+g3[2]
            if deg>6: continue
            v1,v2,v3=ev(*g1),ev(*g2),ev(*g3)
            ex=v3-v1*v2
            if ex>1e-9:
                fails.append((deg,ex,g3,g1,g2,v3,v1*v2))
    fails.sort()
    # also validity failures on products: v3 < alpha_lb? only indicates if v3 below a known lower bound
    valf=[]
    for g in items:
        if sum(g)<=4:
            v=ev(*g); n,om,h5,h7,al=graph_data(*g)
            if v < al-1e-9: valf.append((sum(g),g,v,al))
    valf.sort()
    print(f"p={p}: gate={gate_ok} C5={singles['C5']:.4f} C5sq={singles['C5sq']:.4f} C7sq={singles['C7sq']:.4f} cross={singles['cross']:.4f} valid_singles={valid9} submult_fails={len(fails)} valfails={len(valf)}")
    if fails[:3]: print("   smallest submult fails:",fails[:3])
    if valf[:3]: print("   smallest validity fails:",valf[:3])
