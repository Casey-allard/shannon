#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <utility>
#include <string>
using namespace std;
int main(int argc,char**argv){
 if(argc<3){fprintf(stderr,"usage raw N dim\n");return 1;}
 string fn=argv[1]; int N=atoi(argv[2]), ncols=atoi(argv[3]), dim=atoi(argv[4]); double target=atof(argv[5]); const char*outfn=argv[6];
 vector<int8_t> D((size_t)N*ncols); FILE*f=fopen(fn.c_str(),"rb"); fread(D.data(),1,D.size(),f); fclose(f);
 // weights
 vector<int> wt(N); vector<double> uPow(0); double u=0.5549581320873712; uPow.push_back(1); for(int i=1;i<=60;i++) uPow.push_back(uPow.back()*u);
 double Z=0; vector<pair<int,int>> ord; 
 for(int i=0;i<N;i++){int w=0; for(int k=0;k<ncols;k++) if(D[(size_t)i*ncols+k]!=0) w++; wt[i]=w; Z+=uPow[w]; ord.push_back({w,i});}
 sort(ord.begin(),ord.end()); fprintf(stderr,"DBG N=%d dim=%d Z=%.12f firstw=%d secondw=%d\n",N,dim,Z,ord[0].first,ord[1].first);
 vector<char> used(N,0);
 double sum=0; int targetbases=0; vector<pair<int,double>> minpairs; vector<int> allrows;
 for(int bi=0;bi<2500;bi++){
  int pcol[dim]; long long piv[dim][dim]; memset(piv,0,sizeof(piv)); int nrow=0; vector<int> rows; double minpair=1e9;
  for(auto &pr:ord){int idx=pr.second; if(used[idx])continue; long long y[dim]; for(int k=0;k<dim;k++){int val=D[(size_t)idx*ncols+k]; val%=7; if(val<0)val+=7; y[k]=val;}
   // reduce by existing pivots ordered by pcol
   for(int q=0;q<nrow;q++){int pc=pcol[q]; if(y[pc]){long long mult=y[pc]; for(int k=0;k<dim;k++){y[k]=(y[k]-mult*piv[q][k])%7; if(y[k]<0)y[k]+=7;}}}
   int pc=-1; for(int k=0;k<dim;k++) if(y[k]){pc=k;break;}
   if(pc<0) continue;
   long long inv=1; while((y[pc]*inv)%7!=1) inv++; for(int k=0;k<dim;k++) y[k]=(y[k]*inv)%7;
   pcol[nrow]=pc; for(int k=0;k<dim;k++) piv[nrow][k]=y[k]; nrow++; rows.push_back(idx); used[idx]=1; double mp=2*uPow[wt[idx]]/Z; if(mp<minpair)minpair=mp; if(nrow==dim)break;
  }
  if(bi==0){fprintf(stderr,"DBG basis0 rows:"); for(int idx:rows)fprintf(stderr," %d(w%d)",idx,wt[idx]); fprintf(stderr,"\n");}
  sum+=minpair; minpairs.push_back({0,minpair}); for(int idx:rows)allrows.push_back(idx); fprintf(stderr,"basis %d sum %.12f minpair %.3e maxw %d\n",bi,sum,minpair, [&](){int mw=0;for(int idx:rows)mw=max(mw,wt[idx]);return mw;}());
  if(sum>target) {targetbases=bi+1;break;}
 }
 // output certificate: n_bases, rows per basis dim, minpair double
 FILE*out=fopen(outfn,"wb"); int nb=minpairs.size(); fwrite(&nb,sizeof(int),1,out); fwrite(&dim,sizeof(int),1,out); for(int i=0;i<nb*dim;i++){int idx=allrows[i]; fwrite(&idx,sizeof(int),1,out);} for(int i=0;i<nb;i++) {double d=minpairs[i].second; fwrite(&d,sizeof(double),1,out);} fclose(out); printf("PACK n30 bases %d sum %.15f Hbound %.15f rows %zu\n",nb,sum,1-sum,allrows.size());
}
