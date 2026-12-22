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
 if(argc<7){fprintf(stderr,"raw N ncols rankdim target out\n");return 1;}
 string fn=argv[1]; int N=atoi(argv[2]), ncols=atoi(argv[3]), rankdim=atoi(argv[4]); double target=atof(argv[5]); const char*outfn=argv[6];
 vector<int8_t> D((size_t)N*ncols); FILE*f=fopen(fn.c_str(),"rb"); fread(D.data(),1,D.size(),f); fclose(f);
 double u=0.5549581320873712; vector<double> uPow(61); uPow[0]=1; for(int i=1;i<=60;i++)uPow[i]=uPow[i-1]*u;
 vector<int> wt(N); vector<pair<int,int>> ord; double Z=0;
 for(int i=0;i<N;i++){int w=0; for(int k=0;k<ncols;k++) if(D[(size_t)i*ncols+k]!=0) w++; wt[i]=w; Z+=uPow[w]; ord.push_back({w,i});}
 sort(ord.begin(),ord.end()); vector<int> remaining; remaining.reserve(N); for(auto &p:ord) if(p.first>0) remaining.push_back(p.second);
 vector<int> allrows; vector<double> minpairs; double sum=0;
 for(int bi=0;bi<6000;bi++){
  int pcol[rankdim]; long long piv[rankdim][64]; memset(piv,0,sizeof(piv)); int nrow=0; vector<int> rows; vector<long long> y(ncols); double minpair=1e9; vector<int> newrem; newrem.reserve(remaining.size());
  for(size_t pos=0;pos<remaining.size();pos++){int idx=remaining[pos]; if(nrow>=rankdim){ newrem.insert(newrem.end(),remaining.begin()+pos,remaining.end()); break; }
   for(int k=0;k<ncols;k++){int val=D[(size_t)idx*ncols+k]; val%=7; if(val<0)val+=7; y[k]=val;}
   for(int q=0;q<nrow;q++){int pc=pcol[q]; if(y[pc]){long long mult=y[pc]; for(int k=0;k<ncols;k++){y[k]=(y[k]-mult*piv[q][k])%7; if(y[k]<0)y[k]+=7;}}}
   int pc=-1; for(int k=0;k<ncols;k++) if(y[k]){pc=k;break;}
   if(pc<0){newrem.push_back(idx); continue;}
   long long inv=1; while((y[pc]*inv)%7!=1) inv++; for(int k=0;k<ncols;k++) y[k]=(y[k]*inv)%7;
   pcol[nrow]=pc; for(int k=0;k<ncols;k++) piv[nrow][k]=y[k]; nrow++; rows.push_back(idx); double mp=2*uPow[wt[idx]]/Z; if(mp<minpair)minpair=mp;
  }
  remaining.swap(newrem);
  if(nrow<rankdim){fprintf(stderr,"stop bi %d nrow %d remaining %zu\n",bi,nrow,remaining.size());break;}
  for(int idx:rows) allrows.push_back(idx); minpairs.push_back(minpair); sum+=minpair;
  if(bi%100==0 || sum>target) fprintf(stderr,"basis %d sum %.12f minpair %.3e remaining %zu\n",bi,sum,minpair,remaining.size());
  if(sum>target) break;
 }
 FILE*out=fopen(outfn,"wb"); int nb=minpairs.size(); fwrite(&nb,4,1,out); fwrite(&rankdim,4,1,out); for(int i=0;i<nb*rankdim;i++){int idx=allrows[i]; fwrite(&idx,4,1,out);} for(double d:minpairs)fwrite(&d,8,1,out); fclose(out); printf("PACK n %d bases %d sum %.15f Hbound %.15f rows %zu\n",N,nb,sum,1-sum,allrows.size());
}
