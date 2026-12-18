exec(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/ten_square_quotient_explore.py').read())
print('\n=== quotient matrices on the ten blocks (holes unassigned) ===')
B=10
W=np.zeros((B,B),int)
for i in range(49):
  if blockidx[i]<0: continue
  for j in range(49):
    if blockidx[j]>=0 and Adj[i,j]: W[blockidx[i],blockidx[j]]+=1
np.set_printoptions(linewidth=200)
print('W block edge counts:'); print(W)
print('W row sums',W.sum(1).tolist(),'within diag',np.diag(W).tolist())
print('sym',np.array_equal(W,W.T))
# binary adjacency quotient: blocks adjacent if any edge between
Ab=(W>0).astype(int); np.fill_diagonal(Ab,0)
print('deg block adjacency',Ab.sum(1).tolist())
print('eigs binary:',np.round(np.linalg.eigvalsh(Ab),6).tolist())
# weighted quotient norm spectrum
ev=np.linalg.eigvalsh(W.astype(float)); print('eigs W:',np.round(ev,6).tolist())
# adjacency positive all? print block neighbor sets excluding self
for a in range(10): print(labels[a], [labels[b] for b in range(10) if Ab[a,b]])
# induced subgraph on 40 covered cells spectrum
sub=np.flatnonzero(blockidx>=0); ev40=np.linalg.eigvalsh(Adj[np.ix_(sub,sub)]); print('eigs 40-subgraph top',np.round(ev40[-12:],4).tolist(), 'min',round(ev40[0],4))
# compare C7^2 spectrum
ev49=np.linalg.eigvalsh(Adj); print('C7^2 top eig',np.round(ev49[-15:],4).tolist())
for a in range(10):
  rows={tuple(int(v) for v in cnt[r]) for r in range(40) if blockidx[blockidx>=0][r]==a}
  print('distinct block-cell count vectors', labels[a], len(rows), 'of 4')
