#include <iostream>
#include <vector>
#include <fstream>
#include <cmath>
#include <algorithm>
#include <functional>
#include <iomanip>
#include <chrono>
#include <cstdint>
#include <string>
using namespace std;
static int n=18,N=1<<18,D=2069;
static vector<int8_t> dig; static vector<double> wt;
static vector<double> cphi,cneg,cJ;
static inline double phi7(double C){
    C=min(1.0,max(1.0/7.0,C));
    if(C>=1.0-1e-15) return 0.0;
    int m=(int)ceil(1.0/C - 1e-10); if(m<2)m=2; if(m>7)m=7;
    double d=sqrt(max(0.0,(m*C-1.0)/(m-1.0)));
    double b=(1.0+d)/m; double a=(1.0-(m-1.0)*d)/m; if(a<0)a=0; if(b<0)b=0;
    double H=0; if(b>0)H-=(m-1.0)*b*log(b); if(a>0)H-=a*log(a);
    return H;
}
int main(int argc,char**argv){
    string dir=argv[1];
    dig.resize((size_t)D*n); wt.resize(D);
    {ifstream f(dir+"/d18_digits.bin",ios::binary); f.read((char*)dig.data(),dig.size());}
    {ifstream f(dir+"/d18_weights.bin",ios::binary); f.read((char*)wt.data(),(size_t)D*sizeof(double));}
    double Z=0; for(double x:wt)Z+=x;
    cphi.assign((size_t)N*n,0.0); cneg.assign((size_t)N*n,0.0); cJ.assign((size_t)N*n,0.0);
    vector<vector<int>> lvl(n+1);
    for(int m=0;m<N;m++) lvl[__builtin_popcount((unsigned)m)].push_back(m);
    vector<uint16_t> Pprev,Pcur; vector<int> ngprev,ngcur; vector<int> pidx(N,-1);
    vector<int> mapv; vector<double> gmass; vector<int> gsize,amap; vector<int> activeRows,activeG; vector<double> cnt;
    auto t0=chrono::steady_clock::now();
    for(int k=0;k<=n;k++){
        int M=lvl[k].size();
        Pcur.assign((size_t)M*D,0); ngcur.assign(M,0);
        if(k==0){
            ngcur[0]=1; // Pcur already zeros
        } else {
            for(int idx=0;idx<M;idx++){
                int mask=lvl[k][idx]; int bit=mask&-mask; int j0=__builtin_ctz((unsigned)bit); int par=mask^bit; int pi=pidx[par]; int png=ngprev[pi];
                mapv.assign((size_t)png*3,-1); int ng=0; uint16_t *dst=&Pcur[(size_t)idx*D]; const uint16_t *src=&Pprev[(size_t)pi*D];
                for(int r=0;r<D;r++){
                    int key=(int)src[r]*3+(int)dig[(size_t)r*n+j0]; int &m=mapv[key]; if(m<0)m=ng++;
                    dst[r]=(uint16_t)m;
                }
                ngcur[idx]=ng;
            }
        }
        // compute costs for masks in this level
        for(int idx=0;idx<M;idx++){
            int mask=lvl[k][idx]; int ng=ngcur[idx]; const uint16_t *g=&Pcur[(size_t)idx*D];
            gmass.assign(ng,0.0); gsize.assign(ng,0);
            for(int r=0;r<D;r++){int gg=g[r]; gmass[gg]+=wt[r]; gsize[gg]++;}
            if(k==n) continue;
            amap.assign(ng,-1); activeRows.clear(); activeG.clear(); int m=0; double inactiveMass=0; double activeMass=0;
            for(int gg=0;gg<ng;gg++){ if(gsize[gg]>=2){amap[gg]=m++; activeG.push_back(gg); activeMass+=gmass[gg];} else inactiveMass+=gmass[gg]; }
            for(int r=0;r<D;r++){int gg=g[r]; if(gsize[gg]>=2) activeRows.push_back(r);}
            // remaining j
            for(int j=0;j<n;j++) if(!(mask&(1<<j))){
                if(m==0){ // all singleton -> deterministic costs zero, EC=Z -> fJ=0
                    // c arrays default0
                    continue;
                }
                cnt.assign((size_t)m*3,0.0);
                for(int r: activeRows){int gg=g[r]; int ag=amap[gg]; cnt[(size_t)ag*3+(int)dig[(size_t)r*n+j]]+=wt[r];}
                double sumPhi=0,sumNeg=0,sumEC=inactiveMass;
                for(int ag=0;ag<m;ag++){
                    double c0=cnt[ag*3],c1=cnt[ag*3+1],c2=cnt[ag*3+2]; double M=gmass[activeG[ag]];
                    double C=(c0*c0+c1*c1+c2*c2)/(M*M); if(C>1.0)C=1.0; if(C<1.0/7.0)C=1.0/7.0;
                    sumEC+=M*C;
                    if(C<1.0-1e-15){ sumPhi+=M*phi7(C); sumNeg+=M*(-log(C)); }
                }
                size_t pos=(size_t)mask*n+j;
                cphi[pos]=sumPhi/Z; cneg[pos]=sumNeg/Z; cJ[pos]=-log(max(sumEC/Z,1e-300));
            }
        }
        Pprev.swap(Pcur); ngprev.swap(ngcur); fill(pidx.begin(),pidx.end(),-1); for(int idx=0;idx<M;idx++) pidx[lvl[k][idx]]=idx;
        double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
        cerr<<"level "<<k<<" masks "<<M<<" sec "<<sec<<"\n";
    }
    // DP forward
    vector<double> dpPhi(N,1e100),dpNeg(N,1e100),dpJ(N,1e100);
    dpPhi[0]=dpNeg[0]=dpJ[0]=0;
    for(int mask=0;mask<N;mask++){
        if(!isfinite(dpPhi[mask]) && dpPhi[mask]>1e90) continue;
        for(int j=0;j<n;j++) if(!(mask&(1<<j))){
            int nm=mask|(1<<j); size_t pos=(size_t)mask*n+j;
            double v=dpPhi[mask]+cphi[pos]; if(v<dpPhi[nm])dpPhi[nm]=v;
            v=dpNeg[mask]+cneg[pos]; if(v<dpNeg[nm])dpNeg[nm]=v;
            v=dpJ[mask]+cJ[pos]; if(v<dpJ[nm])dpJ[nm]=v;
        }
    }
    int full=N-1;
    // backward and counts for minRphi
    vector<double> bPhi(N,1e100); vector<unsigned long long> ways(N,0);
    bPhi[full]=0; ways[full]=1;
    for(int mask=full-1;mask>=0;mask--){
        double best=1e100; unsigned long long cnt=0;
        for(int j=0;j<n;j++) if(!(mask&(1<<j))){
            int nm=mask|(1<<j); double v=cphi[(size_t)mask*n+j]+bPhi[nm];
            if(v<best-1e-13){best=v; cnt=ways[nm];}
            else if(fabs(v-best)<=1e-13){ cnt+=ways[nm]; }
        }
        bPhi[mask]=best; ways[mask]=cnt;
    }
    unsigned long long totalopt=ways[0];
    // enumerate optimal orders up to 200
    vector<vector<int>> optorders;
    vector<int> curpath;
    function<void(int)> dfs=[&](int mask){
        if(optorders.size()>=200) return;
        if(mask==full){optorders.push_back(curpath); return;}
        for(int j=0;j<n;j++) if(!(mask&(1<<j))){
            int nm=mask|(1<<j); double lhs=dpPhi[mask]+cphi[(size_t)mask*n+j]+bPhi[nm];
            if(fabs(lhs-dpPhi[full])<=1e-12){curpath.push_back(j); dfs(nm); curpath.pop_back();}
        }
    };
    dfs(0);

    // backward for min R2 and min J; reconstruct one optimal order each
    vector<double> bNeg(N,1e100), bJ(N,1e100);
    bNeg[full]=0; bJ[full]=0;
    for(int mask=full-1;mask>=0;mask--){
        double bn=1e100,bj=1e100;
        for(int j=0;j<n;j++) if(!(mask&(1<<j))){
            int nm=mask|(1<<j); double vn=cneg[(size_t)mask*n+j]+bNeg[nm]; if(vn<bn)bn=vn;
            double vj=cJ[(size_t)mask*n+j]+bJ[nm]; if(vj<bj)bj=vj;
        }
        bNeg[mask]=bn; bJ[mask]=bj;
    }
    auto recon=[&](const vector<double>& dp,const vector<double>& b,const vector<double>& cost){
        vector<int> ord; int mask=0;
        while(mask!=full){
            for(int j=0;j<n;j++) if(!(mask&(1<<j))){
                int nm=mask|(1<<j); double lhs=dp[mask]+cost[(size_t)mask*n+j]+b[nm];
                if(fabs(lhs-dp[full])<=1e-10){ord.push_back(j); mask=nm; break;}
            }
        }
        return ord;
    };
    vector<int> ordNeg=recon(dpNeg,bNeg,cneg), ordJ=recon(dpJ,bJ,cJ);
    // output JSON manually
    cout<<setprecision(17);
    cout<<"{\n";
    cout<<"\"n\":18,\"D\":"<<D<<",\"subsets\":"<<N<<",\n";
    cout<<"\"dp_Phi\":"<<dpPhi[full]<<",\"dp_Neg\":"<<dpNeg[full]<<",\"dp_J\":"<<dpJ[full]<<",\n";
    cout<<"\"ways_optimal_Rphi\":"<<totalopt<<",\n";
    cout<<"\"min_R2_order\":["; for(size_t s=0;s<ordNeg.size();s++){if(s)cout<<",";cout<<ordNeg[s];} cout<<"],\n";
    cout<<"\"min_J_order\":["; for(size_t s=0;s<ordJ.size();s++){if(s)cout<<",";cout<<ordJ[s];} cout<<"],\n";
    cout<<"\"optimal_orders_sample\":[";
    for(size_t q=0;q<optorders.size();q++){ if(q)cout<<","; cout<<"["; for(size_t s=0;s<optorders[q].size();s++){if(s)cout<<",";cout<<optorders[q][s];} cout<<"]"; }
    cout<<"]\n}\n";
    return 0;
}
