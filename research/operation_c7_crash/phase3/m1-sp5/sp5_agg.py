import json
d=json.load(open('sp5_multistart.json'))
for k,val in d.items():
    rows=val['rows']; m5=val['m5']
    groups={}
    for r in rows:
        nm=r['name'];
        if nm.startswith('dir') or nm.startswith('sparse'): g='random'
        elif nm=='uniform': g='uniform'
        else: g='prod'
        groups.setdefault(g,[]).append(r)
    print(k,'m5 %.10f'%m5)
    for g,rs in groups.items():
        diffs=[r['diff'] for r in rs];
        print('   %-8s n=%d  diff min %.3e max %.3e  supp %d..%d'%(g,len(rs),min(diffs),max(diffs),min(r['supp'] for r in rs),max(r['supp'] for r in rs)))
    best=min(rows,key=lambda r:r['diff']); print('   overall best (excl product-family) diff %.3e %s'%(min(r['diff'] for r in rows if not (r['name']=='product' or r['name'].startswith('pert'))),'ok'))
print('all diffs >= -1e-15:', all(r['diff']>-1e-14 for v in d.values() for r in v['rows']))