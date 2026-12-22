// p102-w1: BnB over t in F7^13 for fixed b; rows: depth lam weight iscoset; residue=lam*t + b*isc.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <chrono>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
static const int MAXD=16, MAXW=64;
struct Row{ array<unsigned char,MAXD> lam; long double q; int off; };
int d; long long Ntot;
vector<vector<Row>> rowsAt;
long double theta,minAcc=1e9L;
long long nodes=0,pruned=0,leaves=0,badleaf=0,nodecap; bool stopflag=false,found=false;
double tlim=1e18; chrono::steady_clock::time_point tstart;
int bglob;
void dfs(int k,long double acc,array<int,MAXD>&t){
  if(stopflag) return;
  nodes++;
  if(nodes>nodecap){stopflag=true;return;}
  if((nodes&((1<<22)-1))==0){
    double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
    if(el>tlim){stopflag=true;return;}
  }
  long double add=0;
  for(const Row&r:rowsAt[k]){
    int v=r.off? (bglob%7):0;
    for(int j=0;j<k;j++) v+=(int)r.lam[j]*t[j];
    v=((v%7)+7)%7;
    if(v!=1 && v!=6) add+=r.q;
  }
  long double acc2=acc+add;
  if(acc2>=theta){ pruned++; if(acc2<minAcc) minAcc=acc2; return; }
  if(k==d){
    leaves++;
    if(acc2<theta){
      badleaf++; found=true;
      if(badleaf<=5){
        printf("COUNTEREXAMPLE b=%d bad=%.15Lg t=",bglob,acc2);
        for(int j=0;j<d;j++) printf("%d,",t[j]); printf("\n"); fflush(stdout);
      }
    }
    return;
  }
  if(bglob==0){
    bool nonzero=false; for(int j=0;j<k;j++) if(t[j]){nonzero=true;break;}
    static const int ord[7]={0,1,6,2,5,3,4};
    if(nonzero){ for(int ii=0;ii<7;ii++){t[k]=ord[ii]; dfs(k+1,acc2,t); if(stopflag) return;} }
    else { t[k]=0; dfs(k+1,acc2,t); if(stopflag) return;
      for(int v=1;v<=3;v++){t[k]=v; dfs(k+1,acc2,t); if(stopflag) return;} }
  } else {
    static const int ord[7]={0,1,6,2,5,3,4};
    for(int ii=0;ii<7;ii++){t[k]=ord[ii]; dfs(k+1,acc2,t); if(stopflag) return;}
  }
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: bnb2 input b theta [nodecap timecap]\n");return 1;}
  bglob=atoi(argv[2]); theta=strtold(argv[3],nullptr);
  nodecap=(argc>4)? atoll(argv[4]):(1LL<<62);
  tlim=(argc>5)? atof(argv[5]):1e18;
  FILE*f=fopen(argv[1],"r"); if(!f){perror("input");return 1;}
  char name[256]; int nrows; if(fscanf(f,"%255s %d %lld",name,&d,&Ntot)!=3) return 2;
  rowsAt.assign(d+1,{});
  for(long long i=0;i<Ntot;i++){
    int depth; if(fscanf(f,"%d",&depth)!=1) break;
    Row r; r.lam.fill(0);
    for(int j=0;j<depth;j++){int x; fscanf(f,"%d",&x); r.lam[j]=(unsigned char)(((x%7)+7)%7);}
    double q; int isc; fscanf(f,"%lf %d",&q,&isc); r.q=q; r.off=isc;
    rowsAt[depth].push_back(r);
  }
  fclose(f);
  tstart=chrono::steady_clock::now();
  array<int,MAXD> t; t.fill(0);
  dfs(0,0.0L,t);
  double el=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
  printf("{\"name\":\"%s\",\"b\":%d,\"d\":%d,\"theta\":%.17Lg,\"nodes\":%lld,\"pruned\":%lld,\"leaves\":%lld,\"badleaf\":%lld,\"found\":%s,\"stopped\":%s,\"complete\":%s,\"elapsed\":%.3f,\"minPrunedAcc\":%.17Lg,\"minSlack\":%.6Le}\n",name,bglob,d,theta,nodes,pruned,leaves,badleaf,found?"true":"false",stopflag?"true":"false",stopflag?"false":"true",el,minAcc,minAcc-theta);
  return 0;
}
