/* Seat C builder helper (round 5).  Minimum conflict length between marked skeletons on H6.
   Letters: B=0 A=1 V=2 H=3 D=4 N=5.  Pentagon B-A-V-H-D-B, pendant N-B.
   Input file: n, then per skeleton: t, letters[t], markers[t+1].
   Output file: n*n bytes, M[p*n+q] = minimal length of a confusable pair of DISTINCT words
   (one realisation of p, one of q), 255 if none.  Filler/filler steps are omitted (always confusable;
   they only pad), so a conflict at length l exists at every length >= l.
   Compiled to TMPDIR at run time and deleted after use. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXT 10
static int conf(int a,int b){ if(a==b) return 1; if(a==5||b==5) return (a==0||b==0); int d=(a-b+5)%5; return d==1||d==4; }
static int n; static int *T; static unsigned char (*L)[MAXT]; static unsigned char (*G)[MAXT+1];
static int minlen(int p,int q){
  int t=T[p], u=T[q], same=(p==q);
  unsigned char seen[MAXT+1][MAXT+1][2]; memset(seen,0,sizeof(seen));
  int qi[2*(MAXT+1)*(MAXT+1)], qj[2*(MAXT+1)*(MAXT+1)], qd[2*(MAXT+1)*(MAXT+1)], ql[2*(MAXT+1)*(MAXT+1)];
  int h=0,e=0; qi[0]=0;qj[0]=0;qd[0]=0;ql[0]=0;e=1; seen[0][0][0]=1;
  while(h<e){ int i=qi[h], j=qj[h], d=qd[h], l=ql[h]; h++;
    if(i==t && j==u && (!same || d)) return l;
    for(int a=0;a<2;a++){ if(a==0 && i>=t) continue;
      int la = a==0 ? L[p][i] : G[p][i]; int ni = a==0 ? i+1 : i;
      for(int b=0;b<2;b++){ if(b==0 && j>=u) continue;
        if(a==1 && b==1) continue;
        int lb = b==0 ? L[q][j] : G[q][j]; int nj = b==0 ? j+1 : j;
        if(!conf(la,lb)) continue;
        int nd = d || (same && ni!=nj);
        if(!seen[ni][nj][nd]){ seen[ni][nj][nd]=1; qi[e]=ni;qj[e]=nj;qd[e]=nd;ql[e]=l+1;e++; }
      }
    }
  }
  return 255;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(!f) return 1; if(fscanf(f,"%d",&n)!=1) return 1;
  T=malloc(sizeof(int)*n); L=malloc(sizeof(*L)*n); G=malloc(sizeof(*G)*n);
  for(int k=0;k<n;k++){ if(fscanf(f,"%d",&T[k])!=1) return 1; for(int i=0;i<T[k];i++){int x; if(fscanf(f,"%d",&x)!=1) return 1; L[k][i]=x;} for(int i=0;i<=T[k];i++){int x; if(fscanf(f,"%d",&x)!=1) return 1; G[k][i]=x;} }
  fclose(f);
  unsigned char *M=malloc((size_t)n*n);
  #pragma omp parallel for schedule(dynamic,16)
  for(int p=0;p<n;p++) for(int q=p;q<n;q++){ int v=minlen(p,q); M[(size_t)p*n+q]=v; M[(size_t)q*n+p]=v; }
  FILE*o=fopen(argv[2],"wb"); fwrite(M,1,(size_t)n*n,o); fclose(o); return 0; }
