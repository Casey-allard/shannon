import json, numpy as np, math
num=json.load(open('itgap_numbers_numeric.json'))
for n in ['2','3','4']:
    rows=num[n]; ss=np.array([r['s'] for r in rows]); mm=np.array([r['m'] for r in rows])
    h=np.log(mm); sl=np.diff(h)/np.diff(ss); dd=np.diff(sl)
    print('n=%s log-concavity: max slope increase %.3e (logm second diff)'%(n,dd.max()), 'logconcave?',dd.max()<=1e-12)
# n=1 exact on fine grid via phase formulas
u1=1/(2*math.cos(math.pi/7)); s1=(math.sqrt(5)-1)/2
def m1(s):
    return (1+s-s*s)/(5-s-s*s) if s<=s1 else (1+s)/(4+2*s)
ss=np.linspace(u1,1,2001); h=np.log(np.array([m1(s) for s in ss])); sl=np.diff(h)/np.diff(ss); print('n=1 max log slope increase %.3e'%np.diff(sl).max())