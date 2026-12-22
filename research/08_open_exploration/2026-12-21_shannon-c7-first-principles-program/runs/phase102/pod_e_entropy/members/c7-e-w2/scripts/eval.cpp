// p102-w2: exact factorized n30 evaluator: ell(y,x)=tau(y)+phi(x~)
// Reads outputs/n30_factor.bin. Modes:
//  eval  <c0..c12> <t0..t5>       exact double P1 for phi=c,tau=tvec
//  best  <c0..c12>                maximize over all tau in F7^6
//  coord                          evaluate all 30 physical coordinates
//  search <seed> <iters> <restarts> [T0]  simulated annealing/hillclimb over phi with exact tau max
//  bench
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
using namespace std;
static int M0,M1,K0,K1; static double Z,U,PSTAR;
static vector<array<int8_t,13>> C0,C1; static vector<double> W0,W1;
static vector<array<int8_t,6>> Y0,Y1; static vector<double> WY0,WY1;
static vector<uint8_t> yv0, yv1; // [tauIndex][row]
static const int NT=117649;
static inline int dot13(const int8_t*a,const int*c){int s=0;for(int j=0;j<13;j++)s+=a[j]*c[j];return s%7;}
static inline int dot6(const int8_t*a,const int*c){int s=0;for(int j=0;j<6;j++)s+=a[j]*c[j];return s%7;}
static void load(){
 FILE*f=fopen("outputs/n30_factor.bin","rb"); if(!f){fprintf(stderr,"no data\n");exit(1);}
 fread(&Z,8,1,f); fread(&U,8,1,f); fread(&PSTAR,8,1,f); fread(&M0,4,1,f); fread(&M1,4,1,f); fread(&K0,4,1,f); fread(&K1,4,1,f);
 C0.resize(M0); W0.resize(M0); C1.resize(M1); W1.resize(M1);
 Y0.resize(K0); WY0.resize(K0); Y1.resize(K1); WY1.resize(K1);
 fread(C0.data(),1,M0*13,f); fread(W0.data(),8,M0,f); fread(C1.data(),1,M1*13,f); fread(W1.data(),8,M1,f);
 fread(Y0.data(),1,K0*6,f); fread(WY0.data(),8,K0,f); fread(Y1.data(),1,K1*6,f); fread(WY1.data(),8,K1,f);
 fclose(f);
 // precompute yval[t][row]
 yv0.assign((size_t)NT*K0,0); yv1.assign((size_t)NT*K1,0);
 for(int t=0;t<NT;t++){
   int tv[6], x=t; for(int j=0;j<6;j++){tv[j]=x%7;x/=7;}
   for(int r=0;r<K0;r++){int s=0;for(int j=0;j<6;j++)s+=Y0[r][j]*tv[j]; yv0[(size_t)t*K0+r]=s%7;}
   for(int r=0;r<K1;r++){int s=0;for(int j=0;j<6;j++)s+=Y1[r][j]*tv[j]; yv1[(size_t)t*K1+r]=s%7;}
 }
}
static inline double evalQV(const int*c,double*Q0,double*Q1){
 double N0[7]={0},N1[7]={0};
 for(int i=0;i<M0;i++){int v=dot13(C0[i].data(),c); N0[v]+=W0[i];}
 for(int i=0;i<M1;i++){int v=dot13(C1[i].data(),c); N1[v]+=W1[i];}
 for(int s=0;s<7;s++){Q0[s]=N0[(1-s+14)%7]+N0[(6-s+14)%7]; Q1[s]=N1[(1-s+14)%7]+N1[(6-s+14)%7];}
 return 0;
}
static double maxTauParts(const int*c,double*out0,double*out1,double*outTot,int*outT=nullptr){
 double Q0[7],Q1[7]; evalQV(c,Q0,Q1);
 double best0=-1,best1=-1,bestT=-1; int bt=0;
 for(int t=0;t<NT;t++){
   const uint8_t*a=&yv0[(size_t)t*K0]; const uint8_t*b=&yv1[(size_t)t*K1];
   double s0=0,s1=0;
   for(int r=0;r<K0;r++) s0+=WY0[r]*Q0[a[r]];
   for(int r=0;r<K1;r++) s1+=2.0*WY1[r]*Q1[b[r]];
   if(s0>best0)best0=s0; if(s1>best1)best1=s1; if(s0+s1>bestT){bestT=s0+s1;bt=t;}
 }
 *out0=best0/Z; *out1=best1/Z; *outTot=bestT/Z; if(outT)*outT=bt;
 return bestT/Z;
}
static double maxTau(const int*c,double*outP1=nullptr,int*outT=nullptr){
 double Q0[7],Q1[7]; evalQV(c,Q0,Q1);
 double best=-1; int bt=0;
 for(int t=0;t<NT;t++){
   const uint8_t*a=&yv0[(size_t)t*K0]; const uint8_t*b=&yv1[(size_t)t*K1];
   double sum=0;
   for(int r=0;r<K0;r++) sum+=WY0[r]*Q0[a[r]];
   for(int r=0;r<K1;r++) sum+=2.0*WY1[r]*Q1[b[r]];
   if(sum>best){best=sum;bt=t;}
 }
 if(outT)*outT=bt;
 if(outP1)*outP1=best/Z;
 return best/Z;
}
static double evalFixed(const int*c,const int*tv,double*goodnum=nullptr){
 double Q0[7],Q1[7]; evalQV(c,Q0,Q1);
 double sum=0;
 for(int r=0;r<K0;r++){int s=dot6(Y0[r].data(),tv); sum+=WY0[r]*Q0[s];}
 for(int r=0;r<K1;r++){int s=dot6(Y1[r].data(),tv); sum+=2.0*WY1[r]*Q1[s];}
 if(goodnum)*goodnum=sum;
 return sum/Z;
}
int main(int argc,char**argv){
 load();
 if(argc<2){fprintf(stderr,"usage: eval mode...\n");return 1;}
 string mode=argv[1];
 if(mode=="bench"){
   auto t0=chrono::steady_clock::now(); double acc=0; int c[13]={0};
   for(int i=0;i<100;i++){c[i%13]=i%5+1; acc+=maxTau(c);} auto t1=chrono::steady_clock::now();
   printf("100 besttau in %.3f s (acc %.6f)\n",chrono::duration<double>(t1-t0).count(),acc);
 } else if(mode=="eval"){
   int c[13],tv[6]; for(int j=0;j<13;j++)c[j]=atoi(argv[2+j]); for(int j=0;j<6;j++)tv[j]=atoi(argv[15+j]);
   double num; double p=evalFixed(c,tv,&num);
   printf("P1=%.17g num=%.17g Z=%.17g\n",p,num,Z);
 } else if(mode=="best"){
   int c[13]; for(int j=0;j<13;j++)c[j]=atoi(argv[2+j]);
   int bt; double p=maxTau(c,nullptr,&bt);
   printf("maxP1=%.17g tau=",p); int x=bt; for(int j=0;j<6;j++){printf("%d ",x%7);x/=7;} printf("\n");
 } else if(mode=="coord"){
   // physical coordinates loaded externally? handle via args: physical m vector for x, s for y
 } else if(mode=="qsearch"){
   // qsearch <which 0|1> <s> <seed> <iters> <restarts> <T0>
   int which=atoi(argv[2]); int ss=atoi(argv[3]); unsigned long long seed=strtoull(argv[4],0,10); int iters=atoi(argv[5]); int restarts=atoi(argv[6]); double T0=atof(argv[7]);
   srand48(seed); double Z21=7.832192218161073; double gbest=-1; int gc[13];
   for(int rr=0;rr<restarts;rr++){
     int c[13]; for(int j=0;j<13;j++)c[j]=(int)(drand48()*7);
     auto evalq=[&](int*cc)->double{ double Q0[7],Q1[7]; evalQV(cc,Q0,Q1); return (which==0?Q0[ss]:Q1[ss])/Z21; };
     double cur=evalq(c); double best=cur; int bc[13]; memcpy(bc,c,sizeof c);
     for(int it=0;it<iters;it++){
       double T=T0*(1.0-(double)it/iters)+1e-6;
       int nc[13]; memcpy(nc,c,sizeof c); int nm=1+(int)(drand48()*2);
       for(int k=0;k<nm;k++){int j=(int)(drand48()*13); int delta=(int)(drand48()*6)+1; nc[j]=(nc[j]+delta)%7;}
       double val=evalq(nc);
       if(val>cur || drand48()<exp((val-cur)/T)){memcpy(c,nc,sizeof c);cur=val; if(cur>best){best=cur;memcpy(bc,c,sizeof c);}}
     }
     if(best>gbest){gbest=best;memcpy(gc,bc,sizeof gc);}
     printf("r %d best %.10f\n",rr,best); fflush(stdout);
   }
   printf("QMAX which=%d s=%d val=%.12f c=",which,ss,gbest); for(int j=0;j<13;j++)printf("%d ",gc[j]); printf("\n");
 } else if(mode=="qsummary"){
   int nrand=argc>2?atoi(argv[2]):1000; unsigned long long seed=argc>3?strtoull(argv[3],0,10):42; srand48(seed);
   double maxQ0[7]={0},maxQ1[7]={0}; int argT0[7]={0},argT1[7]={0};
   for(int it=0;it<nrand;it++){
     int c[13]; if(it<21){ for(int j=0;j<13;j++) c[j]=0; /* fill physical coords outside? skip */ }
     for(int j=0;j<13;j++) c[j]=(int)(drand48()*7);
     double Q0[7],Q1[7]; evalQV(c,Q0,Q1);
     for(int s=0;s<7;s++){ if(Q0[s]>maxQ0[s]){maxQ0[s]=Q0[s];argT0[s]=it;} if(Q1[s]>maxQ1[s]){maxQ1[s]=Q1[s];argT1[s]=it;} }
   }
   printf("maxQ0/Z21:"); for(int s=0;s<7;s++)printf(" %.6f",maxQ0[s]/7.832192218161073); printf("\n");
   printf("maxQ1/Z21:"); for(int s=0;s<7;s++)printf(" %.6f",maxQ1[s]/7.832192218161073); printf("\n");
 } else if(mode=="hc"){
   int c[13]; for(int j=0;j<13;j++)c[j]=atoi(argv[2+j]); int maxsteps=argc>16?atoi(argv[15]):100;
   double cur=maxTau(c); printf("start %.17g c=",cur); for(int j=0;j<13;j++)printf("%d ",c[j]); printf("\n"); fflush(stdout);
   for(int st=0;st<maxsteps;st++){
     double best=cur; int bc[13]; memcpy(bc,c,sizeof c); int bj=-1,bv=0;
     for(int j=0;j<13;j++)for(int v=1;v<=6;v++){
       int nc[13]; memcpy(nc,c,sizeof c); nc[j]=(nc[j]+v)%7;
       double val=maxTau(nc);
       if(val>best+1e-15){best=val;memcpy(bc,nc,sizeof bc);bj=j;bv=v;}
     }
     if(bj<0){printf("LOCALMAX %.17g c=",cur);for(int j=0;j<13;j++)printf("%d ",c[j]);printf("\n");break;}
     memcpy(c,bc,sizeof c); cur=best;
     printf("step %d %.17g move j=%d +%d c=",st+1,cur,bj,bv); for(int j=0;j<13;j++)printf("%d ",c[j]); printf("\n"); fflush(stdout);
   }
 } else if(mode=="parts"){
   int c[13]; for(int j=0;j<13;j++)c[j]=atoi(argv[2+j]);
   double a,b,t; int bt; maxTauParts(c,&a,&b,&t,&bt);
   printf("maxC0=%.17g maxC1=%.17g maxTot=%.17g tau=",a,b,t); int x=bt; for(int j=0;j<6;j++){printf("%d ",x%7);x/=7;} printf("\n");
 } else if(mode=="searchpart"){
   int which=atoi(argv[2]); unsigned long long seed=strtoull(argv[3],0,10); int iters=atoi(argv[4]); int restarts=atoi(argv[5]); double T0=atof(argv[6]);
   srand48(seed); double gbest=-1; int gc[13]={0};
   for(int rr=0;rr<restarts;rr++){
     int c[13]; for(int j=0;j<13;j++)c[j]=(int)(drand48()*7);
     if(rr==0){for(int j=0;j<13;j++)c[j]=0;}
     double a,b,t; maxTauParts(c,&a,&b,&t); double cur=which==0?a:(which==1?b:t);
     double best=cur; int bc[13]; memcpy(bc,c,sizeof c);
     for(int it=0;it<iters;it++){
       double T=T0*(1.0-(double)it/iters)+1e-5;
       int nc[13]; memcpy(nc,c,sizeof c); int nm=1+(int)(drand48()*3);
       for(int k=0;k<nm;k++){int j=(int)(drand48()*13);int delta=(int)(drand48()*6)+1;nc[j]=(nc[j]+delta)%7;}
       maxTauParts(nc,&a,&b,&t); double val=which==0?a:(which==1?b:t);
       if(val>cur || drand48()<exp((val-cur)/T)){memcpy(c,nc,sizeof c);cur=val;
         if(cur>best){best=cur;memcpy(bc,c,sizeof c);}}
       if((it&255)==0){fprintf(stderr,"r %d it %d cur %.9f best %.9f\n",rr,it,cur,best);}
     }
     printf("RESTART %d best %.17g c=",rr,best); for(int j=0;j<13;j++)printf("%d ",bc[j]); printf("\n"); fflush(stdout);
     if(best>gbest){gbest=best;memcpy(gc,bc,sizeof gc);}
   }
   printf("GLOBALBEST %.17g c=",gbest); for(int j=0;j<13;j++)printf("%d ",gc[j]); printf("\n");
 } else if(mode=="search"){
   unsigned long long seed=argc>2?strtoull(argv[2],0,10):1; int iters=argc>3?atoi(argv[3]):100; int restarts=argc>4?atoi(argv[4]):5; double T0=argc>5?atof(argv[5]):0.01;
   srand48(seed);
   double gbest=-1; int gc[13]={0};
   for(int rr=0;rr<restarts;rr++){
     int c[13]; for(int j=0;j<13;j++)c[j]=(rr==0&&j<13)?0:(int)(drand48()*7);
     if(rr==0){for(int j=0;j<13;j++)c[j]=0;}
     double cur=maxTau(c); double best=cur; int bc[13]; memcpy(bc,c,sizeof c);
     for(int it=0;it<iters;it++){
       double T=T0*(1.0-(double)it/iters)+1e-5;
       int nc[13]; memcpy(nc,c,sizeof c);
       int nm=1+(int)(drand48()*3);
       for(int k=0;k<nm;k++){
         int j=(int)(drand48()*13); int delta=(int)(drand48()*6)+1;
         nc[j]=(nc[j]+delta)%7;
       }
       double val=maxTau(nc);
       if(val>cur || drand48()<exp((val-cur)/T)){
         memcpy(c,nc,sizeof c); cur=val;
         if(cur>best){best=cur;memcpy(bc,c,sizeof c);}
       }
       if((it&63)==0){fprintf(stderr,"restart %d iter %d cur %.10f best %.10f\n",rr,it,cur,best);}
     }
     printf("RESTART %d best %.17g c=",rr,best); for(int j=0;j<13;j++)printf("%d ",bc[j]); printf("\n"); fflush(stdout);
     if(best>gbest){gbest=best;memcpy(gc,bc,sizeof gc);}
   }
   printf("GLOBALBEST %.17g c=",gbest); for(int j=0;j<13;j++)printf("%d ",gc[j]); printf("\n");
 }
 return 0;
}
