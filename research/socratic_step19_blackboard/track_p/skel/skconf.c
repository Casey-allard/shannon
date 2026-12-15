/* Conflict checker for marked skeletons (order-isomorphic gap-filler families on H_6).
   Input (stdin): n, then per skeleton: t, letters l[0..t-1] (1..4), markers g[0..t] (0=B,5=N).
   Output (stdout): pairs "i j" (i<=j) that conflict (i==j: self-conflict).
   Letters: B=0 A=1 V=2 H=3 D=4 N=5. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXT 12
static int conf(int a,int b){ if(a==b) return 1; if(a==5||b==5) return (a==0||b==0); int d=(a-b+5)%5; return d==1||d==4; }
int n; int T[2000000]; unsigned char L[2000000][MAXT]; unsigned char G[2000000][MAXT+1];
static unsigned char seen[MAXT+1][MAXT+1][2];
static int qi[4*(MAXT+1)*(MAXT+1)], qj[4*(MAXT+1)*(MAXT+1)], qd[4*(MAXT+1)*(MAXT+1)];
int check(int p,int q){
  int t=T[p], u=T[q], same=(p==q);
  memset(seen,0,sizeof(seen));
  int h=0,e=0; qi[e]=0;qj[e]=0;qd[e]=0;e++; seen[0][0][0]=1;
  while(h<e){ int i=qi[h], j=qj[h], d=qd[h]; h++;
    if(i==t && j==u && (!same || d)) return 1;
    for(int a=0;a<2;a++){ if(a==0 && i>=t) continue;
      int la = a==0 ? L[p][i] : G[p][i]; int ni = a==0 ? i+1 : i;
      for(int b=0;b<2;b++){ if(b==0 && j>=u) continue;
        int lb = b==0 ? L[q][j] : G[q][j]; int nj = b==0 ? j+1 : j;
        if(!conf(la,lb)) continue;
        if(ni==i && nj==j) continue;
        int nd = d || (same && ni!=nj);
        if(!seen[ni][nj][nd]){ seen[ni][nj][nd]=1; qi[e]=ni;qj[e]=nj;qd[e]=nd;e++; }
      }
    }
  }
  return 0;
}
int main(){ if(scanf("%d",&n)!=1) return 1;
  for(int k=0;k<n;k++){ scanf("%d",&T[k]); for(int i=0;i<T[k];i++){int x;scanf("%d",&x);L[k][i]=x;} for(int i=0;i<=T[k];i++){int x;scanf("%d",&x);G[k][i]=x;} }
  for(int p=0;p<n;p++) for(int q=p;q<n;q++) if(check(p,q)) printf("%d %d\n",p,q);
  return 0; }
