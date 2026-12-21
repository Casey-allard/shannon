import math, itertools
SQ5=math.sqrt(5.0)
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
THB=7/TH
print("TH",repr(TH),"THB",repr(THB))

# graph data: (name,n,omega,hole lengths)
GD=[("Kbar_2",2,1,()),("Kbar_3",3,1,()),("Kbar_4",4,1,()),
    ("C5",5,2,(5,)),("C7",7,2,(7,)),("Cbar7",7,3,()),
    ("C5_sq",25,4,(5,7)),("C7_sq",49,4,(7,)),("C7_x_Cbar7",49,6,(5,7))]
alpha={'Kbar_2':2,'Kbar_3':3,'Kbar_4':4,'C5':2,'C7':3,'Cbar7':2,'C5_sq':5,'C7_sq':10,'C7_x_Cbar7':7}

def values(c,d):
    """c: dict clique size->weight, d: dict hole length->weight"""
    out={}
    for name,n,om,hl in GD:
        r=min(c[om]/om, *([d[L]/L for L in hl] if hl else [float('inf')]))
        out[name]=n*r
    return out

def report(label,c,d):
    v=values(c,d)
    checks={
      'Kbar2':v['Kbar_2']>=2-1e-12,'Kbar3':v['Kbar_3']>=3-1e-12,'Kbar4':v['Kbar_4']>=4-1e-12,
      'C5>=sqrt5':v['C5']>=SQ5-1e-12,
      'C7<theta':v['C7']<TH,
      'Cbar7>thb':v['Cbar7']>THB,
      'C5sq<=C5^2':v['C5_sq']<=v['C5']**2+1e-12,
      'C7sq<=C7^2':v['C7_sq']<=v['C7']**2+1e-12,
      'cross<=prod':v['C7_x_Cbar7']<=v['C7']*v['Cbar7']+1e-12,
      'dual>=7':v['C7']*v['Cbar7']>=7-1e-9,
      'valid':all(v[k]>=alpha[k]-1e-12 for k in alpha),
    }
    print(f"--- {label}: PASS={all(checks[k] for k in checks if k!='valid')} valid={checks['valid']}")
    for k in ['C5','C7','Cbar7','C5_sq','C7_sq','C7_x_Cbar7']:
        print(f"   {k:12s} {v[k]:.12f}")
    failed=[k for k,x in checks.items() if not x]
    if failed: print("   FAILED:",failed)
    return v,checks

# Scan 1: power clique weights c_k=k^s, holes omitted (infinite)
print("\n=== power family c_k=k^s, holes nonbinding ===")
lo=1+math.log2(TH/7); hi=1-math.log(7)/math.log(6)
print("s interval for C7 target & duality:",lo,hi)
for s in [lo+0.001, -0.08, (lo+hi)/2, hi-0.0001]:
    c={k:k**s for k in [1,2,3,4,6]}
    d={5:1e9,7:1e9}
    report(f"s={s:.6f}",c,d)

# Scan 2: graph-dependent hole scaling unit cliques
print("\n=== graph-dependent q(omega)=(2/omega)^p, nu5=1.3 nu7=1.09, c=1 ===")
for p in [0.8,0.9,1.0,1.05,1.1,1.12,1.15,1.2]:
    c={k:1.0 for k in [1,2,3,4,6]}
    # d depends on graph! handle separately
    vals={}
    for name,n,om,hl in GD:
        q=(2.0/om)**p
        r=1.0/om
        if 5 in hl: r=min(r,0.4*1.3*q)
        if 7 in hl: r=min(r,(3/7)*1.09*q)
        vals[name]=n*r
    ok=(vals['C5']>=SQ5 and vals['C7']<TH and vals['Cbar7']>THB and vals['C5_sq']<=vals['C5']**2+1e-12
        and vals['C7_sq']<=vals['C7']**2+1e-12 and vals['C7_x_Cbar7']<=vals['C7']*vals['Cbar7']+1e-12
        and vals['C7']*vals['Cbar7']>=7-1e-9)
    valid=all(vals[k]>=alpha[k]-1e-12 for k in alpha)
    print(f"p={p}: gate={ok} valid={valid} C5={vals['C5']:.4f} C7={vals['C7']:.4f} Cbar7={vals['Cbar7']:.4f} C5sq={vals['C5_sq']:.4f} C7sq={vals['C7_sq']:.4f} cross={vals['C7_x_Cbar7']:.4f}")

print("\n=== graph-dependent q=(n/7)^(-p) ===")
for p in [0.3,0.35,0.4,0.42,0.45,0.5]:
    vals={}
    for name,n,om,hl in GD:
        q=(n/7.0)**(-p)
        r=1.0/om
        if 5 in hl: r=min(r,0.4*1.3*q)
        if 7 in hl: r=min(r,(3/7)*1.09*q)
        vals[name]=n*r
    ok=(vals['C5']>=SQ5 and vals['C7']<TH and vals['Cbar7']>THB and vals['C5_sq']<=vals['C5']**2+1e-12
        and vals['C7_sq']<=vals['C7']**2+1e-12 and vals['C7_x_Cbar7']<=vals['C7']*vals['Cbar7']+1e-12
        and vals['C7']*vals['Cbar7']>=7-1e-9)
    valid=all(vals[k]>=alpha[k]-1e-12 for k in alpha)
    print(f"p={p}: gate={ok} valid={valid} C5={vals['C5']:.4f} C7={vals['C7']:.4f} Cbar7={vals['Cbar7']:.4f} C5sq={vals['C5_sq']:.4f} C7sq={vals['C7_sq']:.4f} cross={vals['C7_x_Cbar7']:.4f}")

print("\n=== graph-dependent q=(alpha/n)/(3/7), nu5,nu7 scan ===")
for nu5 in [1.25,1.3,1.35,1.4]:
  for nu7 in [1.08,1.085,1.09]:
    vals={}
    for name,n,om,hl in GD:
        q=(alpha[name]/n)/(3/7.0)
        r=1.0/om
        if 5 in hl: r=min(r,0.4*nu5*q)
        if 7 in hl: r=min(r,(3/7)*nu7*q)
        vals[name]=n*r
    ok=(vals['C5']>=SQ5 and vals['C7']<TH and vals['Cbar7']>THB and vals['C5_sq']<=vals['C5']**2+1e-12
        and vals['C7_sq']<=vals['C7']**2+1e-12 and vals['C7_x_Cbar7']<=vals['C7']*vals['Cbar7']+1e-12
        and vals['C7']*vals['Cbar7']>=7-1e-9)
    valid=all(vals[k]>=alpha[k]-1e-12 for k in alpha)
    print(f"nu5={nu5} nu7={nu7}: gate={ok} valid={valid} C5={vals['C5']:.4f} C7={vals['C7']:.4f} Cbar7={vals['Cbar7']:.4f} C5sq={vals['C5_sq']:.4f} C7sq={vals['C7_sq']:.4f} cross={vals['C7_x_Cbar7']:.4f}")
