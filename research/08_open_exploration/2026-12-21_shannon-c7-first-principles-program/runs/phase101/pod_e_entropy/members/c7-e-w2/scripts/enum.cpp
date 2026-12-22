#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <fstream>
#include <algorithm>
#include <chrono>
using namespace std;
int dd,MM,KK,ffull; vector<uint8_t> vv; vector<double> qq;
vector<pair<double,vector<int>>> topv; int topn=12; int vals[6]={1,6,2,5,3,4}; int nv=2; int tt[64];
double eval(const int* t,double&p2,double&p3){double s1=0,s2=0,s3=0;const uint8_t*v=vv.data();for(int i=0;i<MM;i++,v+=dd){int r=0;for(int j=0;j<dd;j++)if(t[j])r+=t[j]*v[j];r%=7;if(r==1||r==6)s1+=qq[i];else if(r==2||r==5)s2+=qq[i];else if(r==3||r==4)s3+=qq[i];}p2=s2;p3=s3;return s1;}
void rec(int start,int chosen){
 if(chosen>0){double p2,p3;double s=eval(tt,p2,p3);if((int)topv.size()<topn||s>topv.back().first){vector<int> t(dd);for(int j=0;j<dd;j++)t[j]=tt[j];auto it=topv.begin();while(it!=topv.end()&&it->first>=s)++it;topv.insert(it,{s,t});if((int)topv.size()>topn)topv.pop_back();}}
 if(chosen==KK)return;
 for(int j=start;j<dd;j++){for(int a=0;a<nv;a++){tt[j]=vals[a];rec(j+1,chosen+1);}tt[j]=0;}
}
int main(int argc,char**argv){if(argc<4){fprintf(stderr,"enum inst K full [top]\n");return 1;}
 ifstream in(argv[1]);in>>dd>>MM;KK=atoi(argv[2]);ffull=atoi(argv[3]);if(argc>4)topn=atoi(argv[4]);nv=ffull?6:2;
 vv.resize((size_t)MM*dd);qq.resize(MM);for(int i=0;i<MM;i++){int w;in>>w>>qq[i];for(int j=0;j<dd;j++){int x;in>>x;vv[(size_t)i*dd+j]=x;}}
 for(int j=0;j<64;j++)tt[j]=0;
 auto t0=chrono::steady_clock::now();rec(0,0);auto t1=chrono::steady_clock::now();
 printf("d=%d M=%d K=%d full=%d sec=%.2f\n",dd,MM,KK,ffull,chrono::duration<double>(t1-t0).count());
 for(auto&pr:topv){double p2,p3;double s=eval(pr.second.data(),p2,p3);printf("pp=%.15g p2=%.15g p3=%.15g t=",s,p2,p3);for(int j=0;j<dd;j++)printf("%d",pr.second[j]);printf("\n");}
 return 0;}
