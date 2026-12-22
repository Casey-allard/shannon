// p102-w1: optimize p_+(t,b)=beta*A0(t)+alpha*Ac(t,b), and S=A0+Ac, over t in F7^13,b in F7.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
using namespace std;
using namespace std;
static const int D=13;
int n0,nc; vector<signed char> C0,Cp; vector<double> q0,qc; double u,Z21,Z24,beta,alpha;
void eval_t(const int*t,double&S0,double Sc[7]){
  S0=0; for(int i=0;i<7;i++) Sc[i]=0;
  for(int i=0;i<n0;i++){
    int r=0; const signed char*p=&C0[(size_t)i*D];
    for(int j=0;j<D;j++) r+= (int)p[j]*t[j];
    r=((r%7)+7)%7;
    if(r==1||r==6) S0+=q0[i];
  }
  for(int i=0;i<nc;i++){
    int r=0; const signed char*p=&Cp[(size_t)i*D];
    for(int j=0;j<D;j++) r+= (int)p[j]*t[j];
    r=((r%7)+7)%7;
    double q=qc[i];
    Sc[(1-r+7)%7]+=q; Sc[(6-r+7)%7]+=q;
  }
}
double bestS_all=-1,bestP_all=-1; int bt[D],bb,bpt[D],bpb;
void consider(const int*t,double S0,double Sc7[7],double&A0){
  A0=S0/Z21;
  double bestp=-1,bs=-1;int bi=0,bj=0;
  for(int b=0;b<7;b++){
    double A=A0+Sc7[b]/Z21;
    double p=(S0+2*u*u*u*Sc7[b])/Z24;
    if(p>bestp){bestp=p;bi=b;}
    if(A>bs){bs=A;bj=b;}
  }
  if(bs>bestS_all){bestS_all=bs; memcpy(bt,t,sizeof(int)*D); bb=bj;}
  if(bestp>bestP_all){bestP_all=bestp; memcpy(bpt,t,sizeof(int)*D); bpb=bi;}
  if(bs>1.0){
    printf("SUM>1! S=%.12f S0=%.12f Sc=%.12f t=",bs,S0,Sc7[bj]);
    for(int j=0;j<D;j++) printf("%d,",t[j]); printf(" b=%d\n",bj); fflush(stdout);
  }
}
int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]):0;
  int nstart= argc>2? atoi(argv[2]): 200;
  int maxit= argc>3? atoi(argv[3]): 200;
  u= argc>4? atof(argv[4]):0.5549581320873711914;
  n0=7721; nc=7517;
  C0.resize((size_t)n0*D); Cp.resize((size_t)nc*D); q0.resize(n0); qc.resize(nc);
  FILE*f=fopen("C0.bin","rb"); if(!f){perror("C0");return 1;} fread(C0.data(),1,C0.size(),f); fclose(f);
  f=fopen("Cp.bin","rb"); fread(Cp.data(),1,Cp.size(),f); fclose(f);
  f=fopen("q0.bin","rb"); fread(q0.data(),8,n0,f); fclose(f);
  f=fopen("qc.bin","rb"); fread(qc.data(),8,nc,f); fclose(f);
  Z21=0; for(double x:q0) Z21+=x; double Mc=0; for(double x:qc) Mc+=x;
  Z24=Z21+2*u*u*u*Mc; beta=1.0/(1+2*u*u*u); alpha=1-beta;
  mt19937_64 rng(1020001);
  int t[D]; double S0,Sc7[7],A0;
  for(int s=0;s<nstart;s++){
    if(s<D){ for(int j=0;j<D;j++) t[j]=0; t[s]=1; }
    else if(s<2*D){ for(int j=0;j<D;j++) t[j]=0; t[s-D]=6; }
    else { for(int j=0;j<D;j++) t[j]=rng()%7; }
    eval_t(t,S0,Sc7); consider(t,S0,Sc7,A0);
    for(int it=0;it<maxit;it++){
      double curp=-1,cursum=-1;
      for(int b=0;b<7;b++){ double pp=(S0+2*u*u*u*Sc7[b])/Z24; double ss=S0/Z21+Sc7[b]/Z21;
        curp=max(curp,pp); cursum=max(cursum,ss);}
      double cur= mode==0?curp:cursum;
      double bestval=cur+1e-13; int bj=-1,bv=-1; double bs02=0,bsc2[7]; double bA0=0;
      for(int j=0;j<D;j++){
        int old=t[j];
        for(int v=0;v<7;v++){ if(v==old) continue; t[j]=v;
          double s02,sc2[7]; eval_t(t,s02,sc2); consider(t,s02,sc2,A0);
          for(int b=0;b<7;b++){
            double val = mode==0 ? (s02+2*u*u*u*sc2[b])/Z24 : s02/Z21+sc2[b]/Z21;
            if(val>bestval){bestval=val;bj=j;bv=v;bs02=s02;memcpy(bsc2,sc2,sizeof sc2);bA0=A0;}
          }
        }
        t[j]=old;
      }
      if(bj<0) break;
      t[bj]=bv; S0=bs02; memcpy(Sc7,bsc2,sizeof bsc2); A0=bA0;
    }
  }
  printf("bestS=%.12f bestP=%.12f\n",bestS_all,bestP_all);
  printf("bestS_t="); for(int j=0;j<D;j++) printf("%d,",bt[j]); printf(" b=%d\n",bb);
  printf("bestP_t="); for(int j=0;j<D;j++) printf("%d,",bpt[j]); printf(" b=%d\n",bpb);
  return 0;
}
