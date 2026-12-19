#!/usr/bin/env python3
"""Export the current C23 packet (C7^700 rank) to Cycle23 C++ engine state format."""
import json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[4]
C5=ROOT/'research/05_exact_theta_stages/stage26_theta_c7/primal/cycle5_physical'
sys.path.insert(0,str(C5))
from start import Start,Terminal
BOOK_ORDER=['shared3','shared4','shared5','shared6','shared7','shared8','H[7, 33, 0, 0]','H[7, 33, 15, 0]','shared9','H[9, 155, 15, 0]']
def main():
    packet=json.loads((ROOT/'research/05_exact_theta_stages/stage26_theta_c7/primal/cycle23_recovery/joint_physical_c23.json').read_text())
    base=Start(ROOT/'scratch/c24a_replay/ahmed',ROOT/'scratch/c24a_replay/sparks')
    bank=[base.factor(pts) for pts in packet['factors']]
    def final_words(name):
        keys,words=base.rows(name)
        if name in packet['books']:
            item=packet['books'][name]; gone={tuple(k) for k in item['retired']}; assert gone<=set(keys)
            words=[w for k,w in zip(keys,words) if k not in gone]
            for raw in item['newRows']: words.append(tuple(bank[i] for i in raw))
        return [tuple(w) for w in words]
    books={name:final_words(name) for name in BOOK_ORDER}
    side=base.side.copy()
    for name,item in packet['books'].items(): side[name]=tuple(item['side'])
    term=Terminal(base); M=term.mass(side); assert M==int(packet['M'])
    pt_hist=base.api.F.mask_histograms({x:(x,) for x in range(16807)},base.balls['N'],base.balls['A']|base.balls['D'])
    pt_type=[pt_hist[x].index(1) for x in range(16807)]
    used=sorted({f for w in books.values() for fac in w for f in fac}); remap={f:i for i,f in enumerate(used)}
    lines=[' '.join(str(t) for t in pt_type),str(len(used))]
    for f in used: lines.append(str(len(base.phys[f]))+' '+' '.join(map(str,base.phys[f])))
    lines.append(str(len(BOOK_ORDER)))
    for name in BOOK_ORDER:
        words=books[name]; W=len(words[0]); j0,q0=side[name]
        sJ=side.copy(); sJ[name]=(j0+1,q0); sQ=side.copy(); sQ[name]=(j0,q0+1)
        ratio=(term.mass(sQ)-M)/(term.mass(sJ)-M)
        lines.append(f"{name.replace(' ','')} {W} {len(words)} {ratio:.15e}")
        for w in words: lines.append(' '.join(str(remap[f]) for f in w))
    out=ROOT/'scratch/c24a_replay/state_c23.txt'; out.write_text('\n'.join(lines)+'\n')
    print('wrote',out,'factors',len(used),'rows',{k:len(v) for k,v in books.items()},'M match',M==int(packet['M']))
if __name__=='__main__': main()
