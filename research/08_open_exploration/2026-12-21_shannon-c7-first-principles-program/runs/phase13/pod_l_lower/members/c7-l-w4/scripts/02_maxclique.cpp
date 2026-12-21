// Maximum clique on complement of Q_H via bitset coloring B&B (Tomita-style).
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
static const int NMAX=343; static const int W=6;
int n,deg; uint64_t cadj[NMAX][W]; // adjacency in complement
int best=0; long long nodes=0; double t0,tlim; bool timeout=false;
int bestset[400], curset[400], bestn=0;
inline bool getbit(uint64_t *a,int i){return (a[i>>6]>>(i&63))&1ULL;}
inline void setbit(uint64_t *a,int i){a[i>>6]|=1ULL<<(i&63);}
inline void clearbit(uint64_t *a,int i){a[i>>6]&=~(1ULL<<(i&63));}
inline bool empty(uint64_t *a){for(int i=0;i<W;i++) if(a[i]) return false; return true;}
inline int popcount(uint64_t *a){int s=0;for(int i=0;i<W;i++) s+=__builtin_popcountll(a[i]);return s;}
inline int firstbit(uint64_t *a){for(int i=0;i<W;i++) if(a[i]) return i*64+__builtin_ctzll(a[i]); return -1;}
int order[400], colors[400];
int color_sort(uint64_t *P){
 uint64_t U[W]; memcpy(U,P,sizeof(U)); int m=0,color=0;
 while(!empty(U)){
  color++;
  uint64_t avail[W]; memcpy(avail,U,sizeof(avail));
  while(!empty(avail)){
   int v=firstbit(avail);
   order[m]=v; colors[m]=color; m++;
   clearbit(U,v); clearbit(avail,v);
   for(int w=0;w<W;w++) avail[w] &= ~cadj[v][w];
  }
 }
 return m;
}
void expand(int r, uint64_t *P){
 nodes++;
 if((nodes&0xFFFFF)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim){timeout=true;return;} }
 int m=color_sort(P);
 for(int i=m-1;i>=0;i--){
  if(r+colors[i]<=best) return;
  int v=order[i];
  uint64_t newP[W];
  for(int w=0;w<W;w++) newP[w]=P[w]&cadj[v][w];
  curset[r]=v;
  if(empty(newP)){
   if(r+1>best){best=r+1; bestn=best; for(int k=0;k<best;k++) bestset[k]=curset[k]; fprintf(stderr,"best %d node %lld time %.2f\n",best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stderr);}
  } else {
   expand(r+1,newP);
   if(timeout) return;
  }
  clearbit(P,v);
  if(timeout) return;
 }
}
int main(int argc,char**argv){
 if(argc<4){fprintf(stderr,"usage: %s graph.txt time bestlower\n",argv[0]);return 1;}
 tlim=atof(argv[2]); best=atoi(argv[3]); FILE*f=fopen(argv[1],"r"); if(!f){perror("g");return 1;}
 fscanf(f,"%d %d",&n,&deg);
 vector<vector<char>> adj(n,vector<char>(n,0));
 for(int i=0;i<n;i++){for(int j=0;j<deg;j++){int v;if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"readfail i=%d j=%d\n",i,j);return 1;}adj[i][v]=1;}}
 fclose(f);
 for(int i=0;i<n;i++){
  for(int j=0;j<n;j++) if(i!=j && !adj[i][j]) setbit(cadj[i],j); else clearbit(cadj[i],j);
 }
 t0=clock(); uint64_t P[W]; for(int w=0;w<W;w++) P[w]=0; for(int i=0;i<n;i++) setbit(P,i);
 fprintf(stderr,"start n %d bestlower %d\n",n,best);
 expand(0,P);
 printf("best %d nodes %lld time %.2f timeout %d\n",best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC,(int)timeout);
 if(!timeout){printf("witness");for(int i=0;i<bestn;i++)printf(" %d",bestset[i]);printf("\n");}
 return 0;
}
