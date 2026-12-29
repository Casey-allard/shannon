import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import vm from 'node:vm';
const html=readFileSync(new URL('flock.html',import.meta.url),'utf8');
const elements=Object.fromEntries([...html.matchAll(/id="(\w+)"/g)].map(m=>[m[1],{}]));
elements.grid.replaceChildren=(...cells)=>{elements.grid.cells=cells};
const document={getElementById:id=>elements[id],createElement:()=>({setAttribute(){}})};
const run=code=>vm.runInNewContext(code,context);
const context=vm.createContext({document});
for(const script of html.matchAll(/<script>([\s\S]*?)<\/script>/g))run(script[1]);
const pairs=run('pairs');
for(const x of pairs)for(const y of pairs)if(x!==y)
  assert(x.some((v,i)=>[2,3,4,5].includes((7+v-y[i])%7)));
let counts=[1n,0n,0n,0n,0n,0n,0n];
for(let i=0;i<32;i++)counts=counts.map((_,k)=>pairs.reduce((s,[x,y])=>s+counts[(14+k-x-y)%7],0n));
assert.equal(counts[0],14285714285714285714285714259798n);
const exchange=run('exchange');
for(let trial=0;trial<2;trial++){
  const a=run('a');
  assert(exchange(a,-1).accepted);
  for(let i=0;i<64;i++){
    const hidden=[...a];hidden[i]=NaN;
    assert.equal(exchange(hidden,i).recovered,a[i]);
    elements.grid.cells[i].onclick();
    for(let j=0;j<2;j++){
      assert.equal(elements.grid.cells.filter(b=>b.className==='peer').length,7);
      elements.next.onclick();
    }
    assert.equal(elements.grid.cells[i].textContent,a[i]);
  }
  elements.new.onclick();
}
console.log('Ten pairs, checksum count, row and column controls and all erasures verified.');
