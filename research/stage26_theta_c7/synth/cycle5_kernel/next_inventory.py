"""Compute how the cycle-4 edits can reuse the frozen 92-label realization."""
import argparse
import hashlib
import importlib.util
import math
import re
import json
from pathlib import Path
import sys


HERE=Path(__file__).resolve().parent
STAGE=HERE.parents[1]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('frozen','ahmed','sparks','out'):
        parser.add_argument(n,type=Path)
    parser.add_argument('--deltas',type=Path,
                        help='write every final book as exact physical row edits of the frozen 88-label code')
    a=parser.parse_args()
    sys.path.insert(0,str(STAGE/'primal/cycle4_physical'))
    from search_replacement import Baseline
    changes=STAGE/'primal/cycle4_physical/physical_changes.json'
    additions=STAGE/'synth/cycle4_review/physical_rows.json'
    record=json.loads(changes.read_text())
    assert sha(changes)=='e73e1a0fdb0d4ee55ad867ff57a231a27458c5b85ec51550dc85583671d9c361'
    assert sha(additions)==record['appendSHA256']
    append=json.loads(additions.read_text())
    old=json.loads((a.frozen.parent/'updates/stage26-mixed/certificate.json').read_text())
    fp=STAGE/'synth/cycle4_kernel/side_books_report.json'
    ext=json.loads(fp.read_text())['finite_data']['extraFactorPoints']
    seed=json.loads((a.ahmed/'data/improved-books.json').read_text())
    bank=list(map(frozenset,seed['factors'][:8]+old['factors']+ext))
    assert len(set(bank))==len(bank)==92
    index={f:i for i,f in enumerate(bank)}
    def token(f):
        f=frozenset(f)
        if f not in index:
            index[f]=len(bank)
            bank.append(f)
        return index[f]
    final_path=STAGE/'primal/cycle5_physical/joint_physical.json'
    final_packet=json.loads(final_path.read_text())
    assert sha(final_path)=='435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92'
    assert final_packet['cycle4ChangesSHA256']==sha(changes)
    previous=Baseline(a.ahmed.resolve(),a.sparks.resolve())
    books={}
    latest={}
    labels_by_book={}
    for name,entry in record['books'].items():
        keys,words=previous.rows(name)
        before=[tuple(token(previous.phys[j]) for j in w) for w in words]
        assert all(t<92 for w in before for t in w)
        after=list(before)
        added=[]
        changed={}
        for src,addr,col,d,r in entry['originalRowEdits']:
            key=(src,addr)
            if key not in changed: changed[key]=keys.index(key)
            i=changed[key]
            row=list(after[i]);oldf=bank[row[col]]
            assert d in oldf and r not in oldf
            row[col]=token((oldf-{d})|{r});after[i]=tuple(row)
        for row in append['rows'].get(name,[]):
            added.append(tuple(token(append['factors'][j]) for j in row))
        assert len(set(before))==len(before)
        final=set(after+added)
        assert len(final)==len(after)+len(added)
        original=set(before)
        books[name]={'oldRows':len(before),'removed':len(original-final),'added':len(final-original),
                     'changedFactorsInFinal':sorted({j for w in final for j in w if j>=92})}
        full_keys=list(keys)
        if len(before)>len(keys):
            assert len(before)==len(keys)+1
            full_keys.append((2,0))
        full_keys.extend((3,i) for i in range(len(added)))
        inventory=dict(zip(full_keys,after+added,strict=True))
        if name in final_packet['books']:
            patch=final_packet['books'][name]
            for retired in patch['retired']: del inventory[tuple(retired)]
            for i,row in enumerate(patch['newRows']):
                inventory[4,i]=tuple(token(final_packet['factors'][j]) for j in row)
        active=set(inventory.values())
        assert len(active)==len(inventory)
        labels_by_book[name]=active
        latest[name]={'oldRows':len(before), 'removed':len(original-active),'added':len(active-original),
                     'changedFactorsInFinal':sorted({j for w in active for j in w if j>=92})}
    latest_labels=sorted({j for b in latest.values() for j in b['changedFactorsInFinal']})
    live=sorted({j for b in books.values() for j in b['changedFactorsInFinal']})
    if a.deltas:
        sp=importlib.util.spec_from_file_location('factor_geometry',HERE.parent/'cycle4_kernel/prepare_factors.py')
        geometry=importlib.util.module_from_spec(sp);sp.loader.exec_module(geometry)
        remap={v:i for i,v in enumerate(list(range(92))+latest_labels)}
        compact=[None]*len(remap)
        for old_id,i in remap.items():compact[i]=bank[old_id]
        even,odd=geometry.neighborhood(compact[1]),geometry.neighborhood(compact[2]|compact[3])
        hist=[]
        for points in compact:
            counts=[0]*4
            for z in points:
                u=geometry.transform(z)
                counts[int(u in even)+2*int(u in odd)]+=1
            hist.append(counts)
        def profile(rows):
            J=Q=0
            for row in rows:
                factors=[hist[i] for i in row]
                j=math.prod(sum(h) for h in factors)
                u=math.prod(sum(h[1:]) for h in factors)
                t=math.prod(h[1]+h[2] for h in factors)
                signed=math.prod(h[1]-h[2] for h in factors)
                J+=j; Q+=j-u+(t-signed)//2
            return [str(J),str(Q)]
        deltas={}
        for name,active in labels_by_book.items():
            width=len(next(iter(active)))
            full={tuple(remap[i] for i in w) for w in active}
            src=a.frozen/f'FalsifaiC7/Mixed700/Side{width}CodeData.lean'
            enc=json.loads(re.search(r'def raw : Array Nat := #(\[[0-9, ]+\])',src.read_text()).group(1))
            orig=[tuple(z//88**i%88 for i in range(width)) for z in enc]
            assert len(set(orig))==len(orig) and set(orig)==set(map(tuple,old['rows'][str(width)]))
            ids=[i for i,w in enumerate(orig) if w not in full]
            removed=[orig[i] for i in ids]
            add=sorted(full-set(orig))
            base_jq=list(map(str,old['sideCounts'][str(width)]))
            djq,ajq=profile(removed),profile(add)
            actual=[str(int(o)+int(j)-int(d)) for o,j,d in zip(base_jq,ajq,djq)]
            target=list(map(str,final_packet['books'].get(name,record['books'][name])['side']))
            assert actual==target==profile(full)
            enc110=lambda w:sum(x*110**i for i,x in enumerate(w))
            deltas[name]={'width':width,'oldRows':len(orig),'rawLeanSourceSHA256':sha(src),
                          'removedIndices':ids,'removedRows':list(map(enc110,removed)),'addedRows':list(map(enc110,add)),
                          'incumbentJQ':base_jq,'removedJQ':djq,'addedJQ':ajq,'finalJQ':target}
        a.deltas.write_text(json.dumps({'root':final_packet['root'],'jointPhysicalSHA256':sha(final_path),
            'radix':110,'newFactorPoints':[sorted(bank[i]) for i in latest_labels],'edits':deltas},indent=2)+'\n')
    a.out.write_text(json.dumps({'cycle4Root':record['root'],'cycle5Root':final_packet['root'],
        'cycle5DistinctNewFinalFactors':len(latest_labels),
        'cycle5NewFactorPoints':[sorted(bank[i]) for i in latest_labels],
        'cycle5Books':latest,
        'oldAlphabet':92,'distinctNewFinalFactors':len(live),'cycle4NewFactorPoints':[sorted(bank[i]) for i in live],
        'newFinalSizes':{str(j):len(bank[j]) for j in live}, 'books':books,
        'inputs':{p.name:sha(p) for p in [changes,additions,fp,final_path]}},indent=2)+'\n')


if __name__=='__main__':
    main()
