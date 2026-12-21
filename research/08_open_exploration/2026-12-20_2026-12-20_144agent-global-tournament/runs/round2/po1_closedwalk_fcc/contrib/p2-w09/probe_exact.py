import numpy as np, math
from probe_corner import cycle,path,complement,disjoint_union,petersen,wvec,corner_data,max_b_coord,F_value
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def exact_c(A):
    n=A.shape[0]; N=A.astype(object)+np.eye(n,dtype=object)
    def matpow(M,k):
        R=np.eye(n,dtype=object)
        for _ in range(k): R=R@M
        return R
    c4=[int(matpow(N,4)[i,i]) for i in range(n)]
    c5=[int(matpow(N,5)[i,i]) for i in range(n)]
    return c4,c5
G={'C5':cycle(5),'C7':cycle(7),'Cbar7':complement(cycle(7)),'C4':cycle(4),'P6':path(6),'Pet':petersen(),'K2':np.array([[False,True],[True,False]])}
for k,A in G.items():
    c4,c5=exact_c(A)
    print(k,'c4[0]=',c4[0],'c5[0]=',c5[0],'w=',(c4[0]**3)*(c5[0]**(-2.23)), 'c4^300<c5^223?', c4[0]**300 < c5[0]**223, 'exp', c4[0]**300 > c5[0]**223)
# product C5 x K2
C5=G['C5']; K2=G['K2']; P=strong(C5,K2)
w,c4,c5=wvec(P)
print('C5xK2 n',P.shape[0],'w first',w[0],'unique w?',np.allclose(w,w[0]))
c4e,c5e=exact_c(P)
print('product exact c4',c4e[0],'c5',c5e[0],'w',(c4e[0]**3)*(c5e[0]**(-2.23)),'w>1?',c4e[0]**300>c5e[0]**223)

# max b for C5xK2 vertex0 and other products
for name,A in [('C5xK2',P)]:
    mb,_=max_b_coord(A,0); print(name,'maxb[0]=',mb,'F_delta=',-math.log2(mb))

# F values needed
C7=G['C7']; Cb7=G['Cbar7']
for name,A in [('C5',G['C5']),('C7',C7),('Cbar7',Cb7),('K2',K2),('C5xK2',P)]:
    mb,_=max_b_coord(A,0); print('maxb',name,mb,'Fdelta',-math.log2(mb))

# P2 test F(product,delta_(0,0)) vs sum
Pdist=np.zeros(P.shape[0]); Pdist[0]=1.0
fv,st=F_value(P,Pdist); print('F(C5xK2,delta00)=',fv,st,'sum Fd(C5)+Fd(K2)=',-math.log2(max_b_coord(C5,0)[0])-math.log2(max_b_coord(K2,0)[0]))
# P3 values
U=disjoint_union(C7,Cb7); Pm=np.zeros(U.shape[0]); Pm[0]=0.5; Pm[7]=0.5
fvm,st=F_value(U,Pm); print('F(C7+Cbar7,mix)=',fvm,st,'rhs=',1+0.5*(-math.log2(max_b_coord(Cb7,0)[0]))+0.5*(-math.log2(max_b_coord(C7,0)[0])))
U2=disjoint_union(G['C5'],C7); Pm2=np.zeros(U2.shape[0]); Pm2[0]=0.5; Pm2[5]=0.5
fvm2,st2=F_value(U2,Pm2); print('F(C5+C7,mix)=',fvm2,st2,'rhs=',1+0.5*(-math.log2(max_b_coord(G['C5'],0)[0]))+0.5*(-math.log2(max_b_coord(C7,0)[0])))
