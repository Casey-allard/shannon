import itertools, json, sys
from collections import Counter

def graph(n):
    V = [(a,b) for a in range(n) for b in range(n)]
    idx = {v:i for i,v in enumerate(V)}
    adj = [0]*len(V)
    for i,(a,b) in enumerate(V):
        m=0
        for j,(c,d) in enumerate(V):
            if i==j: continue
            da=(c-a)%n; db=(d-b)%n
            if da in (0,1,n-1) and db in (0,1,n-1): m |= 1<<j
        adj[i]=m
    return V, adj

def enum_indep(n):
    V, adj = graph(n)
    N=len(V)
    sets=[]
    def rec(allowed, cur):
        if allowed==0:
            sets.append(cur); return
        lsb = allowed & -allowed
        v = lsb.bit_length()-1
        rec(allowed ^ lsb, cur)
        rec(allowed & ~lsb & ~adj[v], cur | lsb)
    rec((1<<N)-1, 0)
    return V, adj, sets

for n in (5,7):
    V, adj, S = enum_indep(n)
    c = Counter(bin(s).count('1') for s in S)
    print('n=',n,'#ind sets',len(S),'poly', [c[k] for k in range(max(c)+1)])
    print('euler sum (-1)^|S| =', sum(((-1)**(bin(s).count('1'))) for s in S))
    print('chi = ', sum(((-1)**(bin(s).count('1')-1)) for s in S if s))
