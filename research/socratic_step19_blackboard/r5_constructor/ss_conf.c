/* Seat C builder helper (round 5): minimum conflict length between SUPER-skeletons over a general alphabet.
   Input file: A (alphabet size), then A*A closed-adjacency 0/1 matrix (row major), then n candidates:
   t, letters[t], markers[t+1].  All marker letters must be mutually adjacent-or-equal (checked by caller),
   so marker/marker steps are omitted (padding).  Output: n*n bytes, minimal length of a confusable pair of
   distinct super-words (255 = none).  Compiled to TMPDIR at run time and deleted after use. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXT 8
static int A; static unsigned char *C;
static int n; static int *T; static short (*L)[MAXT]; static short (*G)[MAXT+1];
static int minlen(int p,int q){
  int t=T[p], u=T[q], same=(p==q);
  unsigned char seen[MAXT+1][MAXT+1][2]; memset(seen,0,sizeof(seen));
  int qi[2*(MAXT+1)*(MAXT+1)], qj[2*(MAXT+1)*(MAXT+1)], qd[2*(MAXT+1)*(MAXT+1)], ql[2*(MAXT+1)*(MAXT+1)];
  int h=0,e=1; qi[0]=0;qj[0]=0;qd[0]=0;ql[0]=0; seen[0][0][0]=1;
  while(h<e){ int i=qi[h], j=qj[h], d=qd[h], l=ql[h]; h++;
    if(i==t && j==u && (!same || d)) return l;
    for(int a=0;a<2;a++){ if(a==0 && i>=t) continue;
      int la = a==0 ? L[p][i] : G[p][i]; int ni = a==0 ? i+1 : i;
      for(int b=0;b<2;b++){ if(b==0 && j>=u) continue;
        if(a==1 && b==1) continue;
        int lb = b==0 ? L[q][j] : G[q][j]; int nj = b==0 ? j+1 : j;
        if(!C[la*A+lb]) continue;
        int nd = d || (same && ni!=nj);
        if(!seen[ni][nj][nd]){ seen[ni][nj][nd]=1; qi[e]=ni;qj[e]=nj;qd[e]=nd;ql[e]=l+1;e++; }
      }
    }
  }
  return 255;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(!f) return 1; if(fscanf(f,"%d",&A)!=1) return 1;
  C=malloc(A*A); for(int k=0;k<A*A;k++){int x; if(fscanf(f,"%d",&x)!=1) return 1; C[k]=x;}
  if(fscanf(f,"%d",&n)!=1) return 1;
  T=malloc(sizeof(int)*n); L=malloc(sizeof(*L)*n); G=malloc(sizeof(*G)*n);
  for(int k=0;k<n;k++){ if(fscanf(f,"%d",&T[k])!=1) return 1; for(int i=0;i<T[k];i++){int x; if(fscanf(f,"%d",&x)!=1) return 1; L[k][i]=x;} for(int i=0;i<=T[k];i++){int x; if(fscanf(f,"%d",&x)!=1) return 1; G[k][i]=x;} }
  fclose(f);
  unsigned char *M=malloc((size_t)n*n);
  #pragma omp parallel for schedule(dynamic,16)
  for(int p=0;p<n;p++) for(int q=p;q<n;q++){ int v=minlen(p,q); M[(size_t)p*n+q]=v; M[(size_t)q*n+p]=v; }
  FILE*o=fopen(argv[2],"wb"); fwrite(M,1,(size_t)n*n,o); fclose(o); return 0; }
