#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <chrono>
#include <algorithm>
#include <cstdint>
using namespace std;
static const double U=1.0/(2.0*cos(M_PI/7.0));
static const double LN1U=log(1.0/U);
static const double LN7=log(7.0);
static vector<array<signed char,9>> GO[343];
static vector<double> GW[343];
static unordered_map<long long,double> PHIC;
static inline double phi_exact(double C){
    if(C>=1.0-1e-15) return 0.0;
    if(C<=1.0/7.0+1e-15) return LN7;
    double best=1e100;
    for(int m=1;m<=7;m++){
        if(C < 1.0/m) continue;
        for(int k=1;k<m;k++){
            int l=m-k; double val=m*C-1.0;
            if(val<0){ if(val>-1e-12) val=0; else continue; }
            double d=sqrt(max(0.0,val/(double)(k*l)));
            double a=(1.0-k*d)/m; double b=a+d;
            if(a<-1e-12 || b>1.0+1e-12) continue;
            if(a<0) a=0; if(b<0) b=0;
            double H=0;
            if(b>0) H-=k*b*log(b);
            if(a>0) H-=l*a*log(a);
            if(H<best) best=H;
        }
    }
    if(best>1e90) return C>0? -log(C):0.0;
    return max(0.0,best);
}
static inline double phi_c(double C){
    long long key=llround(C*1e12);
    auto it=PHIC.find(key); if(it!=PHIC.end()) return it->second;
    double v=phi_exact(C); PHIC.emplace(key,v); return v;
}
int rankmod7(const vector<vector<int>>& K){int rows=K.size(),cols=K[0].size(); vector<vector<int>> M(rows,vector<int>(cols)); for(int i=0;i<rows;i++)for(int j=0;j<cols;j++)M[i][j]=((K[i][j]%7)+7)%7; int r=0; for(int c=0;c<cols&&r<rows;c++){int p=-1; for(int i=r;i<rows;i++)if(M[i][c]){p=i;break;} if(p<0)continue; swap(M[r],M[p]); int iv=1; for(int z=0;z<5;z++)iv=iv*M[r][c]%7; // inverse in F7
 for(int j=0;j<cols;j++)M[r][j]=M[r][j]*iv%7; for(int i=0;i<rows;i++)if(i!=r&&M[i][c]){int f=M[i][c];for(int j=0;j<cols;j++)M[i][j]=(M[i][j]-f*M[r][j])%7+7;for(int j=0;j<cols;j++)M[i][j]%=7;} r++;} return r;}
void build_groups(){
    const int K9[3][9]={{1,0,4,3,5,1,0,6,0},{0,1,2,0,0,4,0,5,3},{0,0,0,0,0,0,1,2,3}};
    for(int code=0; code<19683; code++){
        int z=code; int offs[9]; int wt=0; for(int i=8;i>=0;i--){int tr=z%3; z/=3; if(tr==0)offs[i]=0; else if(tr==1){offs[i]=1;wt++;} else{offs[i]=-1;wt++;}}
        int syn[3]={0,0,0}; int modv[9]; for(int i=0;i<9;i++)modv[i]=offs[i]>=0?offs[i]:6;
        for(int r=0;r<3;r++){int ss=0;for(int i=0;i<9;i++)ss+=K9[r][i]*modv[i]; syn[r]=ss%7;}
        int scode=syn[0]*49+syn[1]*7+syn[2];
        array<signed char,9> a; for(int i=0;i<9;i++)a[i]=(signed char)offs[i];
        GO[scode].push_back(a); GW[scode].push_back(pow(U,wt));
    }
}
struct Row{ signed char d[21]; };
static inline int di(signed char x){return x==0?0:(x==1?1:2);}
int main(int argc,char** argv){
    if(argc<4){fprintf(stderr,"usage: start end out.csv\n");return 1;}
    long long start=atoll(argv[1]), end=atoll(argv[2]); FILE* out=fopen(argv[3],"w"); if(!out){perror("fopen");return 1;}
    build_groups(); PHIC.reserve(200000);
    const double u3=U*U*U; const signed char v[3]={1,1,6}; const signed char mv[3]={6,6,1};
    vector<Row> rows; vector<double> ww; rows.reserve(12000); ww.reserve(12000);
    vector<int> gidx; vector<double> mass,mc,massnew; vector<int> cid;
    int seen=0; long long processed=0; auto t0=chrono::steady_clock::now(); double lastprint=0;
    vector<int> s(6);
    for(int code=0; code<117649; code++){
        int z=code; bool zero=true; for(int i=5;i>=0;i--){s[i]=z%7; z/=7; if(s[i])zero=false;}
        bool canon; if(zero)canon=true; else{ bool lt=false,gt=false; for(int i=0;i<6;i++){int n=(7-s[i])%7; if(s[i]<n){lt=true;break;} if(s[i]>n){gt=true;break;}} canon=lt; }
        if(!canon)continue; long long idx=seen++;
        if(idx<start || idx>=end) continue;
        int sa=s[0]*49+s[1]*7+s[2], sb=s[3]*49+s[4]*7+s[5];
        int san=((7-s[0])%7)*49+((7-s[1])%7)*7+((7-s[2])%7), sbn=((7-s[3])%7)*49+((7-s[4])%7)*7+((7-s[5])%7);
        rows.clear(); ww.clear();
        // branch 0: G0 x G0, d3=0
        for(auto &A:GO[0]) for(auto &B:GO[0]){ Row r; for(int i=0;i<9;i++){r.d[i]=A[i]; r.d[9+i]=B[i];} r.d[18]=r.d[19]=r.d[20]=0; rows.push_back(r); }
        size_t n0=rows.size(); ww.resize(n0);
        // fill weights branch0 quickly by separate loop
        { double* wp=ww.data(); size_t k=0; for(size_t ia=0;ia<GO[0].size();ia++){double wa=GW[0][ia]; for(size_t ib=0;ib<GO[0].size();ib++) wp[k++]=wa*GW[0][ib];} }
        auto addbranch=[&](int ga,int gb,const signed char last[3],double mul){
            size_t base=rows.size(); size_t na=GO[ga].size(), nb=GO[gb].size(); rows.resize(base+na*nb); ww.resize(base+na*nb); size_t k=base;
            for(size_t ia=0;ia<na;ia++){double wa=GW[ga][ia]*mul; for(size_t ib=0;ib<nb;ib++){ Row &r=rows[k]; for(int i=0;i<9;i++){r.d[i]=GO[ga][ia][i]; r.d[9+i]=GO[gb][ib][i];} r.d[18]=last[0];r.d[19]=last[1];r.d[20]=last[2]; ww[k]=wa*GW[gb][ib]; k++; }}
        };
        addbranch(san,sbn,v,u3); addbranch(sa,sb,mv,u3);
        size_t D=rows.size(); double Z=0; for(size_t j=0;j<D;j++)Z+=ww[j];
        vector<double> roww(D); for(size_t j=0;j<D;j++) roww[j]=ww[j]/Z;
        double Ea=0; for(size_t j=0;j<D;j++){int wt=0; for(int i=0;i<21;i++)if(rows[j].d[i]!=0)wt++; Ea+=roww[j]*wt;}
        double target=Ea*LN1U; double Cfull=0; for(size_t j=0;j<D;j++)Cfull+=roww[j]*roww[j];
        gidx.assign(D,0); mass.assign(1,1.0); double ephi=0,eneg=0; double EC[21]; for(int i=0;i<21;i++)EC[i]=1.0;
        for(int lev=0;lev<21;lev++){
            size_t ng=mass.size(); mc.assign(ng*3,0.0);
            for(size_t j=0;j<D;j++){int p=gidx[j]; mc[(size_t)p*3+di(rows[j].d[lev])]+=roww[j];}
            cid.assign(ng*3,-1); massnew.clear(); size_t ng2=0; double eL=0,eP=0,eC=0;
            for(size_t p=0;p<ng;p++){
                double mp=mass[p]; double C=0;
                for(int zz=0;zz<3;zz++){double m=mc[p*3+zz]; if(m>0){double r=m/mp; C+=r*r; cid[p*3+zz]=(int)ng2++;}}
                C=max(1.0/7.0,min(1.0,C)); eC+=mp*C; eL+=mp*(-log(C)); eP+=mp*phi_c(C);
            }
            massnew.resize(ng2); for(size_t p=0;p<ng;p++)for(int zz=0;zz<3;zz++){int id=cid[p*3+zz]; if(id>=0)massnew[id]=mc[p*3+zz];}
            for(size_t j=0;j<D;j++){int p=gidx[j]; gidx[j]=cid[(size_t)p*3+di(rows[j].d[lev])];}
            mass.swap(massnew); ephi+=eP; eneg+=eL; EC[lev]=eC;
        }
        double rj=0; for(int i=0;i<21;i++)rj-=log(EC[i]); rj-=target;
        double R2=eneg-target, Rphi=ephi-target, Rfull=-log(Cfull)-target;
        fprintf(out,"%d,%d,%d,%d,%d,%d,%zu,%.17g,%.17g,%.17g,%.17g\n",s[0],s[1],s[2],s[3],s[4],s[5],D,R2,Rphi,rj,Rfull);
        processed++; double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el-lastprint>5.0){fprintf(stderr,"proc %lld elapsed %.1f rows/s %.1f cache %zu\n",processed,el,processed/el,PHIC.size());fflush(stderr);lastprint=el;}
    }
    fclose(out); double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); fprintf(stderr,"DONE start %lld end %lld processed %lld sampled_idx %d elapsed %.2f rate %.1f\n",start,end,processed,seen,el,processed/el); return 0;
}
