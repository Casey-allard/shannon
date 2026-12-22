// p102-w1: parallel BnB over projective t in F7^13 for fixed b (b=0 has -t symmetry, b=1..3 cover all 7).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <chrono>
#include <vector>
#include <array>
#include <algorithm>
#include <thread>
#include <atomic>
using namespace std;
static const int MAXD=16;
struct Row{ array<unsigned char,MAXD> lam; long double q; int off; };
int d; long long Ntot;
vector<vector<Row>> rowsAt;
long double theta;
static const int ord[7]={0,1,6,2,5,3,4};
struct Stat{ long long nodes=0,pruned=0,leaves=0,badleaf=0; long double minAcc=1e30L; };
struct Shared{ atomic<long long> next; atomic<bool> stop; int b; double tlim; chrono::steady_clock::time_point tstart; };
vector<array<int,2>> tasks;
void dfs(int k,long double acc,array<int,MAXD>&t,Stat&st,Shared&sh){
  if(sh.stop.load(memory_order_relaxed)) return;
  st.nodes++;
  if((st.nodes&((1<<20)-1))==0 && sh.tlim<1e17){
    double el=chrono::duration<double>(chrono::steady_clock::now()-sh.tstart).count();
    if(el>sh.tlim){sh.stop.store(true);return;}
  }
  long double add=0;
  for(const Row&r:rowsAt[k]){
    int v=r.off? (sh.b%7):0;
    for(int j=0;j<k;j++) v+=(int)r.lam[j]*t[j];
    v=((v%7)+7)%7;
    if(v!=1 && v!=6) add+=r.q;
  }
  long double acc2=acc+add;
  if(acc2>=theta){ st.pruned++; if(acc2<st.minAcc) st.minAcc=acc2; return; }
  if(k==d){
    st.leaves++;
    if(acc2<theta){
      st.badleaf++;
      if(st.badleaf<=5){
        printf("COUNTEREXAMPLE b=%d bad=%.15Lg t=",sh.b,t);
        for(int j=0;j<d;j++) printf("%d,",t[j]); printf("\n"); fflush(stdout);
      }
    }
    return;
  }
  if(sh.b==0){
    bool nonzero=false; for(int j=0;j<k;j++) if(t[j]){nonzero=true;break;}
    if(nonzero){ for(int ii=0;ii<7;ii++){t[k]=ord[ii]; dfs(k+1,acc2,t,st,sh); if(sh.stop.load(memory_order_relaxed)) return;} }
    else { t[k]=0; dfs(k+1,acc2,t,st,sh); if(sh.stop.load(memory_order_relaxed)) return;
      for(int v=1;v<=3;v++){t[k]=v; dfs(k+1,acc2,t,st,sh); if(sh.stop.load(memory_order_relaxed)) return;} }
  } else {
    for(int ii=0;ii<7;ii++){t[k]=ord[ii]; dfs(k+1,acc2,t,st,sh); if(sh.stop.load(memory_order_relaxed)) return;}
  }
}
long double evalRows(int k,const array<int,MAXD>&t,int b){
  long double add=0;
  for(const Row&r:rowsAt[k]){
    int v=r.off?(b%7):0;
    for(int j=0;j<k;j++) v+=(int)r.lam[j]*t[j];
    v=((v%7)+7)%7;
    if(v!=1 && v!=6) add+=r.q;
  }
  return add;
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: bnb3 input b theta [timecap] [threads]\n");return 1;}
  int b=atoi(argv[2]); theta=strtold(argv[3],nullptr);
  double tlim=(argc>4)? atof(argv[4]):1e18;
  int nthreads=(argc>5)? atoi(argv[5]):8;
  FILE*f=fopen(argv[1],"r"); if(!f){perror("input");return 1;}
  char name[256]; if(fscanf(f,"%255s %d %lld",name,&d,&Ntot)!=3) return 2;
  rowsAt.assign(d+1,{});
  for(long long i=0;i<Ntot;i++){
    int depth; if(fscanf(f,"%d",&depth)!=1) break;
    Row r; r.lam.fill(0);
    for(int j=0;j<depth;j++){int x; fscanf(f,"%d",&x); r.lam[j]=(unsigned char)(((x%7)+7)%7);}
    double q; int isc; fscanf(f,"%lf %d",&q,&isc); r.q=q; r.off=isc;
    rowsAt[depth].push_back(r);
  }
  fclose(f);
  // tasks: prefixes (t0,t1)
  for(int a=0;a<7;a++) for(int c=0;c<7;c++){
    if(b==0){
      if(a==0){ if(!(c==0||c==1||c==2||c==3)) continue; }
      else if(!(a>=1&&a<=3)) continue;
    }
    tasks.push_back({a,c});
  }
  Shared sh; sh.next.store(0); sh.stop.store(false); sh.b=b; sh.tlim=tlim; sh.tstart=chrono::steady_clock::now();
  vector<Stat> stats(nthreads);
  int nt=min((int)tasks.size(),nthreads);
  vector<thread> ths;
  for(int ti=0;ti<nt;ti++){
    ths.emplace_back([&,ti](){
      Stat&st=stats[ti];
      while(true){
        if(sh.stop.load(memory_order_relaxed)) break;
        long long i=sh.next.fetch_add(1);
        if(i>=(long long)tasks.size()) break;
        array<int,MAXD> t; t.fill(0);
        t[0]=tasks[i][0]; t[1]=tasks[i][1];
        long double acc=evalRows(0,t,b)+evalRows(1,t,b);
        if(acc>=theta){ st.pruned++; if(acc<st.minAcc) st.minAcc=acc; continue; }
        if(d<=2){ st.leaves++; continue; }
        dfs(2,acc,t,st,sh);
      }
    });
  }
  for(auto&th:ths) th.join();
  double el=chrono::duration<double>(chrono::steady_clock::now()-sh.tstart).count();
  Stat tot;
  for(auto&s:stats){ tot.nodes+=s.nodes; tot.pruned+=s.pruned; tot.leaves+=s.leaves; tot.badleaf+=s.badleaf; tot.minAcc=min(tot.minAcc,s.minAcc);}
  bool stopped=sh.stop.load();
  printf("{\"name\":\"%s\",\"b\":%d,\"d\":%d,\"theta\":%.17Lg,\"nodes\":%lld,\"pruned\":%lld,\"leaves\":%lld,\"badleaf\":%lld,\"found\":%s,\"stopped\":%s,\"complete\":%s,\"elapsed\":%.3f,\"minPrunedAcc\":%.17Lg,\"minSlack\":%.6Le,\"threads\":%d,\"tasks\":%d}\n",name,b,d,theta,tot.nodes,tot.pruned,tot.leaves,tot.badleaf,tot.badleaf?"true":"false",stopped?"true":"false",stopped?"false":"true",el,tot.minAcc,tot.minAcc-theta,nt,(int)tasks.size());
  return 0;
}
