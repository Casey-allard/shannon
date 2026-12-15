/* Filter: read fixed family A (nA skeletons) then candidate list C (nC). Output indices of candidates that are
   self-consistent and conflict-free with every member of A.  Same format/semantics as skconf.c. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXT 14
static int conf(int a,int b){ if(a==b) return 1; if(a==5||b==5) return (a==0||b==0); int d=(a-b+5)%5; return d==1||d==4; }
typedef struct { int t; unsigned char L[MAXT]; unsigned char G[MAXT+1]; } Sk;
static unsigned char seen[MAXT+1][MAXT+1][2];
static int qi[4*(MAXT+1)*(MAXT+1)], qj[4*(MAXT+1)*(MAXT+1)], qd[4*(MAXT+1)*(MAXT+1)];
int check(Sk*P, Sk*Q, int same){
  int t=P->t, u=Q->t; memset(seen,0,sizeof(seen));
  int h=0,e=0; qi[e]=0;qj[e]=0;qd[e]=0;e++; seen[0][0][0]=1;
  while(h<e){ int i=qi[h], j=qj[h], d=qd[h]; h++;
    if(i==t && j==u && (!same || d)) return 1;
    for(int a=0;a<2;a++){ if(a==0 && i>=t) continue;
      int la = a==0 ? P->L[i] : P->G[i]; int ni = a==0 ? i+1 : i;
      for(int b=0;b<2;b++){ if(b==0 && j>=u) continue;
        int lb = b==0 ? Q->L[j] : Q->G[j]; int nj = b==0 ? j+1 : j;
        if(!conf(la,lb)) continue;
        if(ni==i && nj==j) continue;
        int nd = d || (same && ni!=nj);
        if(!seen[ni][nj][nd]){ seen[ni][nj][nd]=1; qi[e]=ni;qj[e]=nj;qd[e]=nd;e++; } } } }
  return 0; }
void rd(Sk*s){ if(scanf("%d",&s->t)!=1) exit(1); for(int i=0;i<s->t;i++){int x; if(scanf("%d",&x)!=1) exit(1); s->L[i]=x;} for(int i=0;i<=s->t;i++){int x; if(scanf("%d",&x)!=1) exit(1); s->G[i]=x;} }
int main(int argc,char**argv){
  int mode = argc>1 ? atoi(argv[1]) : 0;  /* 0: filter vs A ; 1: pairwise conflicts within list */
  if(mode==0){ int nA,nC; if(scanf("%d",&nA)!=1) return 1; Sk*A=malloc(sizeof(Sk)*(nA+1)); for(int k=0;k<nA;k++) rd(&A[k]);
    if(scanf("%d",&nC)!=1) return 1; Sk c;
    for(int k=0;k<nC;k++){ rd(&c); if(check(&c,&c,1)) continue; int ok=1; for(int a=0;a<nA && ok;a++) if(check(&c,&A[a],0)) ok=0; if(ok) printf("%d\n",k); }
  } else { int n; if(scanf("%d",&n)!=1) return 1; Sk*S=malloc(sizeof(Sk)*n); for(int k=0;k<n;k++) rd(&S[k]);
    for(int p=0;p<n;p++) for(int q=p+1;q<n;q++) if(check(&S[p],&S[q],0)) printf("%d %d\n",p,q); }
  return 0; }
