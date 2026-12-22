// p102-w3 corrected branch-and-bound: enumerates full t in F7^D up to t->-t.
// dfs(k) has assigned t[0..k-1]; evaluates rows whose last nonzero coord is k-1.
// (w1 Phase101 bnb_bad.cpp called dfs(1) which fixed t[0]=0, omitting 6/7 of t-space.)
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
using namespace std;
static const int MAXD=24, MAXW=128;
int D,N;
struct Row { unsigned char lam[MAXD]; long double q; };
vector<vector<Row>> rowsAt;
long double theta, qw[MAXW], minAcc=1e18L;
long long nodes=0, pruned=0, leaves=0, badleaf=0, nodecap=0;
bool stopflag=false;
double tlim=1e18;
chrono::steady_clock::time_point tstart;
int t[MAXD];
void dfs(int k, long double acc){
  if(stopflag) return;
  nodes++;
  if(nodecap && nodes>nodecap){ stopflag=true; return; }
  if((nodes&((1<<20)-1))==0){
    double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
    if(el>tlim){ stopflag=true; return; }
  }
  long double add=0;
  const vector<Row> &rv=rowsAt[k];
  for(size_t i=0;i<rv.size();i++){
    const Row &r=rv[i];
    int v=0; for(int j=0;j<k;j++) v += (int)r.lam[j]*t[j];
    v%=7;
    if(v!=1 && v!=6) add+=r.q;
  }
  long double acc2=acc+add;
  if(acc2>=theta){ pruned++; if(acc2<minAcc) minAcc=acc2; return; }
  if(k==D){ leaves++; if(acc2<theta){ badleaf++; if(badleaf<=5){ printf("COUNTEREXAMPLE bad=%.12Lf t=",acc2); for(int j=0;j<D;j++) printf("%d,",t[j]); printf("\n"); fflush(stdout);} } return; }
  bool nz=false; for(int j=0;j<k;j++) if(t[j]){nz=true;break;}
  static const int ord[7]={0,1,6,2,5,3,4};
  if(nz){ for(int ii=0;ii<7;ii++){ t[k]=ord[ii]; dfs(k+1,acc2); if(stopflag) return; } }
  else { t[k]=0; dfs(k+1,acc2); if(stopflag) return; for(int v=1;v<=3;v++){ t[k]=v; dfs(k+1,acc2); if(stopflag) return; } }
}
int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: bnb_w3 input u Z theta [nodecap timecap]\n"); return 1; }
  long double u=strtold(argv[2],nullptr), Z=strtold(argv[3],nullptr);
  theta=strtold(argv[4],nullptr);
  long double pw[MAXW]; pw[0]=1; for(int w=1;w<MAXW;w++) pw[w]=pw[w-1]*u;
  for(int w=0;w<MAXW;w++) qw[w]=2.0L*pw[w]/Z;
  ifstream fi(argv[1]); string name; int Np, nb;
  if(!(fi>>name>>D>>N>>nb)){ fprintf(stderr,"bad input\n"); return 2; }
  vector<int> bidx(nb); for(int &x:bidx) fi>>x;
  vector<int> cnt(D+1); for(int k=1;k<=D;k++) fi>>cnt[k];
  rowsAt.assign(D+1,{});
  for(int k=1;k<=D;k++){
    rowsAt[k].resize(cnt[k]);
    for(int i=0;i<cnt[k];i++){
      Row r; memset(r.lam,0,MAXD);
      for(int j=0;j<k;j++){ int x; fi>>x; r.lam[j]=(unsigned char)(x%7); }
      int w; fi>>w; r.q=qw[w];
      rowsAt[k][i]=r;
    }
  }
  nodecap=(argc>5)? atoll(argv[5]) : 0;
  tlim=(argc>6)? atof(argv[6]) : 1e18;
  tstart=chrono::steady_clock::now();
  memset(t,0,sizeof(t));
  dfs(0,0.0L);
  double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
  printf("{\"name\":\"%s\",\"d\":%d,\"N\":%d,\"theta\":%.20Lg,\"nodes\":%lld,\"pruned\":%lld,\"leaves\":%lld,\"badleaf\":%lld,\"stopped\":%s,\"complete\":%s,\"elapsed\":%.3f,\"minPrunedAcc\":%.20Lg,\"minSlack\":%.6Le}\n",
    name.c_str(),D,N,theta,nodes,pruned,leaves,badleaf,stopflag?"true":"false",(stopflag?"false":"true"),el,minAcc,minAcc-theta);
  return 0;
}
