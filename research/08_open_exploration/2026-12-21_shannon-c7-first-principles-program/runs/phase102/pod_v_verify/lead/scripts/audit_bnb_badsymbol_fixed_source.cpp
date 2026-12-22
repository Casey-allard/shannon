// p101-w1: branch-and-bound for max p_+ over W* (D_B pair weights q=2u^w/Z).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <iterator>
using namespace std;
static const int MAXD=32, MAXW=64;
int d,N;
struct Row { array<unsigned char,MAXD> lam; long double q; };
vector<vector<Row>> rowsAt;
long double theta, qw[MAXW], minAcc=1e9L;
long long nodes=0, pruned=0, leaves=0, badleaf=0, nodecap;
bool found=false, stopflag=false;
double tlim=1e18;
chrono::steady_clock::time_point tstart;
long double best_bad=-1; int best_bal=0; array<int,MAXD> best_t;
void dfs(int k, long double acc, array<int,MAXD> &t){
  if(stopflag) return;
  nodes++;
  if(nodes>nodecap){ stopflag=true; return; }
  if((nodes&((1<<20)-1))==0){
    double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
    if(el>tlim){ stopflag=true; return; }
  }
  long double add=0;
  for(const Row &r: rowsAt[k]){
    int v=0; for(int j=0;j<k;j++) v += (int)r.lam[j]*t[j];
    v%=7;
    if(v>=2 && v<=5) add+=r.q;
  }
  long double acc2=acc+add;
  if(acc2>=theta){ pruned++; if(acc2<minAcc) minAcc=acc2; return; }
  if(k==d){
    leaves++;
    if(acc2<theta){
      badleaf++; found=true;
      long double qres[7]={0,0,0,0,0,0,0};
      for(int kk=1;kk<=d;kk++) for(const Row &r: rowsAt[kk]) { int v=0; for(int j=0;j<kk;j++) v+=(int)r.lam[j]*t[j]; v%=7; qres[v]+=r.q; }
      printf("LEAF bad=%.15Lf P1=%.15Lf P2=%.15Lf P3=%.15Lf t=",acc2,qres[1]+qres[6],qres[2]+qres[5],qres[3]+qres[4]);
      for(int j=0;j<d;j++) printf("%d%s",t[j],j+1==d?"\n":",");
      fflush(stdout);
    }
    return;
  }
  bool nonzero=false; for(int j=0;j<k;j++) if(t[j]) {nonzero=true;break;}
  static const int ord[7]={0,1,6,2,5,3,4};
  if(nonzero){
    for(int ii=0;ii<7;ii++){ t[k]=ord[ii]; dfs(k+1,acc2,t); if(stopflag) return; }
  } else {
    t[k]=0; dfs(k+1,acc2,t); if(stopflag) return;
    for(int v=1;v<=3;v++){ t[k]=v; dfs(k+1,acc2,t); if(stopflag) return; }
  }
}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: bnb input x u Z theta [nodecap timecap]\n");return 1;}
  long double u=strtold(argv[3],nullptr), Z=strtold(argv[4],nullptr);
  theta=strtold(argv[5],nullptr);
  long double pw[MAXW]; pw[0]=1; for(int w=1;w<MAXW;w++) pw[w]=pw[w-1]*u;
  for(int w=0;w<MAXW;w++) qw[w]=2.0L*pw[w]/Z;
  ifstream fi(argv[1]); string name; int Np, nb;
  fi>>name>>d>>N>>nb;
  vector<int> bidx(nb); for(int &x:bidx) fi>>x;
  vector<int> cnt(d+1); for(int k=1;k<=d;k++) fi>>cnt[k];
  rowsAt.assign(d+1,{});
  for(int k=1;k<=d;k++){
    rowsAt[k].resize(cnt[k]);
    for(int i=0;i<cnt[k];i++){
      Row r; r.lam.fill(0);
      for(int j=0;j<k;j++){ int x; fi>>x; r.lam[j]=(unsigned char)(x%7); }
      int w; fi>>w; r.q=qw[w];
      rowsAt[k][i]=r;
    }
  }
  nodecap=(argc>6)? atoll(argv[6]) : (1LL<<62);
  tlim=(argc>7)? atof(argv[7]) : 1e18;
  tstart=chrono::steady_clock::now();
  array<int,MAXD> t; t.fill(0);
  dfs(0,0.0L,t);
  double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
  printf("{\"name\":\"%s\",\"d\":%d,\"theta\":%.17Lg,\"nodes\":%lld,\"pruned\":%lld,\"leaves\":%lld,\"badleaf\":%lld,\"found\":%s,\"stopped\":%s,\"complete\":%s,\"elapsed\":%.3f,\"minPrunedAcc\":%.17Lg,\"minSlack\":%.6Le}\n",
    name.c_str(),d,theta,nodes,pruned,leaves,badleaf,found?"true":"false",stopflag?"true":"false",(stopflag?"false":"true"),el,minAcc,minAcc-theta);
  return 0;
}
