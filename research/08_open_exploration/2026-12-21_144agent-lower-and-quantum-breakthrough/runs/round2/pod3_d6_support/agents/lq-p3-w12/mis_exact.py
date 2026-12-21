"""Exact maximum independent set on a small explicit graph using bitset
branch-and-bound with greedy sequential-coloring upper bounds (Tomita style).
"""
def max_independent_set(pts, dist_ok):
    n=len(pts)
    if n==0: return 0,[]
    if n==1: return 1,[0]
    # non-conflict (complement) adjacency masks for max clique
    adj=[0]*n
    for i in range(n):
        pi=pts[i]; m=0
        for j in range(n):
            if i!=j and dist_ok(pi,pts[j]):
                m|=1<<j
        adj[i]=m
    # greedy clique lower bound
    best=0; best_mask=0
    for s in range(n):
        mask=1<<s; size=1; avail=adj[s]
        while avail:
            b=avail&-avail; v=b.bit_length()-1
            mask|=b; size+=1
            avail=(avail&adj[v])&~mask
        if size>best: best=size; best_mask=mask
    nodes=0
    def color_sort(P):
        order=[]; bounds=[]; color=0; uncolored=P
        while uncolored:
            color+=1; avail=uncolored
            while avail:
                vb=avail&-avail; v=vb.bit_length()-1
                order.append(v); bounds.append(color)
                uncolored^=vb; avail&=~(vb|adj[v])
        return order,bounds
    def expand(P,size,chosen):
        nonlocal best,best_mask,nodes
        nodes+=1
        order,bounds=color_sort(P)
        for i in range(len(order)-1,-1,-1):
            if size+bounds[i]<=best: return
            v=order[i]; vb=1<<v
            if not (P&vb): continue
            newP=P&adj[v]
            if newP:
                expand(newP,size+1,chosen|vb)
            elif size+1>best:
                best=size+1; best_mask=chosen|vb
            P^=vb
    expand((1<<n)-1,0,0)
    chosen=[i for i in range(n) if (best_mask>>i)&1]
    return best,chosen
