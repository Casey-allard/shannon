import numpy as np, itertools, time
exec(open('explore2.py').read().split("if __name__=='__main__':")[0])

graphs=[]
for n in range(1,6):
    for A in all_graphs(n):
        if is_connected(A):
            q,S=q_support(A)
            graphs.append((n,A,q,S))
print('total connected graphs n<=5:',len(graphs),flush=True)
viol=[]
t0=time.time()
count=0
for i in range(len(graphs)):
    for j in range(i,len(graphs)):
        n1,A,q1,S1=graphs[i]; n2,B,q2,S2=graphs[j]
        if n1*n2>25: continue
        P=strong_product(A,B)
        # add product-oracle starts: approximate minimizer of each factor via fw
        qP,xP=q_fw(P,nstarts=10,seed=i*1000+j,maxiter=250)
        count+=1
        if qP < q1*q2 - 1e-9:
            viol.append((n1,int(A.sum()//2),n2,int(B.sum()//2),qP,q1*q2,qP/(q1*q2)))
            print('VIOLATION?',viol[-1],flush=True)
print('checked',count,'violations',len(viol),'time',time.time()-t0,flush=True)
