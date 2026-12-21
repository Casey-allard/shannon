#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <ctime>
#include <cstdlib>
using namespace std;
static const int N=343, W=6;
static uint64_t closed_[N][W], conf[N][W], ALL[W];
static uint64_t rngstate=123456789ULL;
static inline uint64_t xs(){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rnd(int n){return (int)(xs()%(uint64_t)n);}
static inline int popc(const uint64_t*a){int s=0;for(int w=0;w<W;w++)s+=__builtin_popcountll(a[w]);return s;}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: %s edges.txt seed.txt seconds [out]\n",argv[0]);return 1;}
  double TL=atof(argv[3]); if(getenv("ILS_SEED")) rngstate=strtoull(getenv("ILS_SEED"),nullptr,10);
  FILE* f=fopen(argv[1],"r"); int a,b;
  for(int i=0;i<N;i++) for(int w=0;w<W;w++) conf[i][w]=0;
  while(fscanf(f,"%d %d",&a,&b)==2){conf[a][b>>6]|=1ULL<<(b&63);conf[b][a>>6]|=1ULL<<(a&63);}
  fclose(f);
  for(int i=0;i<N;i++){for(int w=0;w<W;w++) closed_[i][w]=conf[i][w]; closed_[i][i>>6]|=1ULL<<(i&63);}
  for(int w=0;w<W;w++) ALL[w]=~0ULL; if(N%64) ALL[W-1]&=(1ULL<<(N%64))-1;
  vector<int> seed; FILE* g=fopen(argv[2],"r"); int k; if(g&&fscanf(g,"%d",&k)==1){for(int i=0;i<k;i++){int x;if(fscanf(g,"%d",&x)==1)seed.push_back(x);} fclose(g);} 
  vector<int> S=seed,best=seed;
  auto allowed_of=[&](const vector<int>&T,uint64_t*al){for(int w=0;w<W;w++)al[w]=ALL[w];for(int v:T)for(int w=0;w<W;w++)al[w]&=~closed_[v][w];};
  auto indep=[&](const vector<int>&T){for(size_t i=0;i<T.size();i++)for(size_t j=i+1;j<T.size();j++){int u=T[i],v=T[j];if((conf[u][v>>6]>>(v&63))&1ULL)return false;}return true;};
  clock_t t0=clock(); long long it=0; uint64_t al[W]; int cand[128];
  while(true){double dt=(double)(clock()-t0)/CLOCKS_PER_SEC; if((it&1023)==0&&dt>TL)break; it++;
    int kk=1+(int)(xs()%6); if((int)S.size()<=kk)continue;
    vector<int>T=S; for(int r=0;r<kk;r++){int idx=rnd((int)T.size());T[idx]=T.back();T.pop_back();}
    allowed_of(T,al);
    while(true){int cnt=popc(al); if(!cnt)break; int nc=0;
      if(cnt<=64){for(int w=0;w<W&&nc<80;w++){uint64_t x=al[w];while(x&&nc<80){int b=__builtin_ctzll(x);cand[nc++]=w*64+b;x&=x-1;}}}
      else {for(int t=0;t<40;t++){for(int tr=0;tr<100;tr++){int w=(int)(xs()%W);uint64_t x=al[w];if(!x)continue;int pc=__builtin_popcountll(x);int rr=(int)(xs()%(uint64_t)pc);for(int q=0;q<rr;q++)x&=x-1;cand[nc++]=w*64+__builtin_ctzll(x);break;}}}
      if(!nc)break; int v;
      if((xs()%7)==0)v=cand[rnd(nc)]; else {int bv=cand[0],bs=1000000;for(int z=0;z<nc;z++){int xx=cand[z],sc=0;for(int w=0;w<W;w++)sc+=__builtin_popcountll(al[w]&conf[xx][w]);sc=sc*16+(int)(xs()&15);if(sc<bs){bs=sc;bv=xx;}}v=bv;}
      T.push_back(v);for(int w=0;w<W;w++)al[w]&=~closed_[v][w];
    }
    int delta=(int)T.size()-(int)S.size();
    if(delta>=0||((xs()%100)<(delta==-1?18:4)))S.swap(T);
    if((int)S.size()>(int)best.size()&&indep(S)){best=S;fprintf(stderr,"best %d it %lld t %.2f\n",(int)best.size(),it,(double)(clock()-t0)/CLOCKS_PER_SEC);}
  }
  printf("BEST %d iters %lld time %.2f verified %d set",(int)best.size(),it,(double)(clock()-t0)/CLOCKS_PER_SEC,(int)indep(best));
  for(int v:best)printf(" %d",v);printf("\n");
  if(argc>=5){FILE*o=fopen(argv[4],"w");if(o){fprintf(o,"%d\n",(int)best.size());for(int v:best)fprintf(o,"%d\n",v);fclose(o);}}
  return 0;
}
