/* Seat C builder (round 5 continuation): iterated local search for the maximum-weight independent set
   of a strong product G1 x G2 (2-zone codes).  Vertices (a,b), id = a*n2+b, weight w1[a]*w2[b] (doubles,
   relative; exact weights are recomputed in Python).  (a,b) ~ (c,d) iff F1[a][c] && F2[b][d] (closed).
   Moves: omega-swap (insert v, drop its solution neighbours, if improving), (1,*)-swap (drop u, insert a
   greedy independent set of its 1-tight neighbours, if improving); ILS perturbation = forced insertions,
   with undo-log reversion when the new local optimum is worse.
   usage: mwis_prod in.bin out.txt seconds seed   (in.bin: n1 n2 (int32), F1, F2 (uint8), w1, w2 (float64),
   n0 (int32), n0 pairs (int32 a,b)).  Compiled to TMPDIR at run time, deleted after use. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
static int n1, n2, N; static unsigned char *F1, *F2; static double *w1, *w2, *w;
static int **adj1, *deg1, **adj2, *deg2;
static char *inS; static int *cnt; static double *wc; static long long *sid;
static int *sol, *pos, ns; static double W;
static int *ulog, uln, ulcap; static int logging = 0;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand(void){ return (rnd() >> 11) * (1.0/9007199254740992.0); }
static void pushlog(int code){ if(!logging) return; if(uln==ulcap){ ulcap*=2; ulog=realloc(ulog,sizeof(int)*ulcap);} ulog[uln++]=code; }
static void add(int v){ int a=v/n2, b=v%n2; inS[v]=1; pos[v]=ns; sol[ns++]=v; W+=w[v];
  for(int i=0;i<deg1[a];i++){ int c=adj1[a][i]; int base=c*n2; for(int j=0;j<deg2[b];j++){ int u=base+adj2[b][j]; if(u==v) continue; cnt[u]++; wc[u]+=w[v]; sid[u]+=v; } }
  pushlog(v+1); }
static void rem(int v){ int a=v/n2, b=v%n2; inS[v]=0; int p=pos[v]; sol[p]=sol[--ns]; pos[sol[p]]=p; W-=w[v];
  for(int i=0;i<deg1[a];i++){ int c=adj1[a][i]; int base=c*n2; for(int j=0;j<deg2[b];j++){ int u=base+adj2[b][j]; if(u==v) continue; cnt[u]--; wc[u]-=w[v]; sid[u]-=v; } }
  pushlog(-(v+1)); }
static inline int adjp(int x,int y){ return F1[(x/n2)*n1+(y/n2)] && F2[(x%n2)*n2+(y%n2)]; }
static void force_in(int v){ int a=v/n2, b=v%n2; static int *tmp=NULL; static int tcap=0; int k=0;
  if(!tmp){ tcap=1<<16; tmp=malloc(sizeof(int)*tcap);}
  for(int i=0;i<deg1[a];i++){ int base=adj1[a][i]*n2; for(int j=0;j<deg2[b];j++){ int u=base+adj2[b][j]; if(u!=v && inS[u]){ if(k==tcap){tcap*=2; tmp=realloc(tmp,sizeof(int)*tcap);} tmp[k++]=u; } } }
  for(int i=0;i<k;i++) rem(tmp[i]); add(v); }
static int *cand, *acc; static int ccap;
static int cmpw(const void*x,const void*y){ double a=w[*(const int*)x], b=w[*(const int*)y]; return a<b?1:(a>b?-1:0); }
static int one_star(int u){ /* try to replace u by a greedy IS of its 1-tight non-solution neighbours */
  int a=u/n2, b=u%n2, k=0;
  for(int i=0;i<deg1[a];i++){ int base=adj1[a][i]*n2; for(int j=0;j<deg2[b];j++){ int x=base+adj2[b][j]; if(x!=u && !inS[x] && cnt[x]==1){ if(k==ccap){ccap*=2; cand=realloc(cand,sizeof(int)*ccap); acc=realloc(acc,sizeof(int)*ccap);} cand[k++]=x; } } }
  if(k==0) return 0;
  qsort(cand,k,sizeof(int),cmpw);
  int na=0; double s=0; if(w[cand[0]]*1.0 + 1e-300 < 0) return 0;
  for(int i=0;i<k;i++){ int x=cand[i]; int ok=1; for(int t=0;t<na;t++) if(adjp(x,acc[t])){ok=0;break;} if(ok){ acc[na++]=x; s+=w[x]; } }
  if(s > w[u]*(1+1e-11)){ rem(u); for(int t=0;t<na;t++) if(cnt[acc[t]]==0) add(acc[t]); return 1; }
  return 0; }
static int *perm;
static void local_search(void){
  int improved=1;
  while(improved){ improved=0;
    int off = rnd()%N;
    for(int t=0;t<N;t++){ int v=(t+off)%N; if(inS[v]) continue;
      if(cnt[v]==0){ add(v); improved=1; continue; }
      if(w[v] > wc[v]*(1+1e-11)){ force_in(v); improved=1; } }
    int m=ns; int *cp=malloc(sizeof(int)*m); memcpy(cp,sol,sizeof(int)*m);
    for(int i=0;i<m;i++){ int u=cp[i]; if(inS[u] && one_star(u)) improved=1; }
    free(cp);
  } }
static void rebuild_wc(void){ /* remove float drift */ int m=ns; int *cp=malloc(sizeof(int)*m); memcpy(cp,sol,sizeof(int)*m);
  int lg=logging; logging=0; for(int i=0;i<m;i++) rem(cp[i]); memset(wc,0,sizeof(double)*N); W=0; for(int i=0;i<m;i++) add(cp[i]); logging=lg; free(cp); }
static void dump(const char*fn){ FILE*o=fopen(fn,"w"); for(int i=0;i<ns;i++) fprintf(o,"%d %d\n",sol[i]/n2,sol[i]%n2); fclose(o); }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"rb"); double secs=atof(argv[3]); rs=0x9E3779B97F4A7C15ULL ^ (unsigned long long)atoll(argv[4])*2654435761ULL; for(int i=0;i<10;i++) rnd();
  if(fread(&n1,4,1,f)!=1||fread(&n2,4,1,f)!=1) return 1; N=n1*n2;
  F1=malloc(n1*n1); F2=malloc(n2*n2); w1=malloc(8*n1); w2=malloc(8*n2);
  if(fread(F1,1,n1*n1,f)!=(size_t)n1*n1||fread(F2,1,n2*n2,f)!=(size_t)n2*n2||fread(w1,8,n1,f)!=(size_t)n1||fread(w2,8,n2,f)!=(size_t)n2) return 1;
  int n0; if(fread(&n0,4,1,f)!=1) return 1; int *p0=malloc(8*(n0+1)); if(n0 && fread(p0,4,2*n0,f)!=(size_t)2*n0) return 1; fclose(f);
  adj1=malloc(sizeof(int*)*n1); deg1=calloc(n1,4); for(int a=0;a<n1;a++){ adj1[a]=malloc(4*n1); for(int c=0;c<n1;c++) if(F1[a*n1+c]) adj1[a][deg1[a]++]=c; }
  adj2=malloc(sizeof(int*)*n2); deg2=calloc(n2,4); for(int b=0;b<n2;b++){ adj2[b]=malloc(4*n2); for(int d=0;d<n2;d++) if(F2[b*n2+d]) adj2[b][deg2[b]++]=d; }
  w=malloc(8*N); for(int a=0;a<n1;a++) for(int b=0;b<n2;b++) w[a*n2+b]=w1[a]*w2[b];
  inS=calloc(N,1); cnt=calloc(N,4); wc=calloc(N,8); sid=calloc(N,8); sol=malloc(4*N); pos=malloc(4*N); ns=0; W=0;
  ccap=1<<14; cand=malloc(4*ccap); acc=malloc(4*ccap); ulcap=1<<16; ulog=malloc(4*ulcap);
  int *byw=malloc(4*N); for(int i=0;i<N;i++) byw[i]=i; qsort(byw,N,sizeof(int),cmpw);
  for(int i=0;i<n0;i++){ int v=p0[2*i]*n2+p0[2*i+1]; if(!inS[v] && cnt[v]==0) add(v); }
  double W0=W; local_search(); double best=W; dump(argv[2]);
  fprintf(stderr,"start W=%.12g  after LS W=%.12g  |S|=%d  N=%d\n",W0,W,ns,N);
  clock_t t0=clock(); long it=0, acc_n=0; double lastp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){ it++;
    double Wprev=W; uln=0; logging=1;
    int k = 1 + (int)(-log(1-urand())*1.5);
    for(int r=0;r<k;r++){ int v;
      if(urand()<0.5){ int idx=(int)(-log(1-urand())*0.02*N); if(idx>=N) idx=N-1; v=byw[idx]; }
      else { int u=sol[rnd()%ns]; int a=u/n2,b=u%n2; v=adj1[a][rnd()%deg1[a]]*n2+adj2[b][rnd()%deg2[b]]; }
      if(!inS[v]) force_in(v); }
    local_search(); logging=0;
    if(W > Wprev*(1+1e-13)){ acc_n++; if(W > best*(1+1e-13)){ best=W; dump(argv[2]); } }
    else if(W < Wprev*(1-1e-13) || urand()<0.5){ /* revert */ for(int i=uln-1;i>=0;i--){ int c=ulog[i]; if(c>0) rem(c-1); else add(-c-1); } }
    if(it%2000==0) rebuild_wc();
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el-lastp>30){ lastp=el; fprintf(stderr,"t=%.0f it=%ld cur=%.12g best=%.12g |S|=%d\n",el,it,W,best,ns); }
  }
  fprintf(stderr,"done it=%ld best=%.12g\n",it,best);
  return 0; }
