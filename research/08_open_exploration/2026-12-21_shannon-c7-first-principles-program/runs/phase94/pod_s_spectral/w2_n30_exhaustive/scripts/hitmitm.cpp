// Generic exact hitting checker using coefficient split bitset MITM over F7.
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdint>
#include <cstdio>
#include <cstring>
using namespace std;
int main(int argc,char**argv){
    if(argc<4){fprintf(stderr,"usage: K.bin k n\n");return 2;}
    string fn=argv[1]; int k=atoi(argv[2]), n=atoi(argv[3]);
    vector<int> K((size_t)k*n); ifstream f(fn,ios::binary); f.read((char*)K.data(),K.size()*sizeof(int));
    for(int &x:K){x%=7;if(x<0)x+=7;}
    int k1=k/2,k2=k-k1; int N1=1;for(int i=0;i<k1;i++)N1*=7; int N2=1;for(int i=0;i<k2;i++)N2*=7;
    int W=(N2+63)/64;
    vector<uint64_t> mask((size_t)n*7*W,0);
    vector<int> wb(n*N2);
    for(int j=0;j<n;j++){
        int base=(int)((size_t)j*7*W);
        for(int b=0;b<N2;b++){
            int t=b,s=0;for(int q=k1;q<k;q++){int d=t%7;t/=7;s+=d*K[(size_t)q*n+j];} s%=7; wb[j*N2+b]=s;
        }
        for(int u=0;u<7;u++){
            uint64_t *row=&mask[base+u*W];
            for(int b=0;b<N2;b++){int v=u+wb[j*N2+b];v%=7;if(v!=3&&v!=4) row[b>>6]|=(1ULL<<(b&63));}
        }
    }
    vector<int> ua(n*N1);
    for(int j=0;j<n;j++)for(int a=0;a<N1;a++){int t=a,s=0;for(int q=0;q<k1;q++){int d=t%7;t/=7;s+=d*K[(size_t)q*n+j];}ua[j*N1+a]=s%7;}
    vector<uint64_t> cur(W), full(W,~0ULL);
    if(N2%64) full.back()=(1ULL<<(N2%64))-1;
    long long badcnt=0; vector<int> wcoef;
    for(int a=0;a<N1;a++){
        memcpy(cur.data(),full.data(),W*sizeof(uint64_t));
        if(a==0) cur[0]&=~1ULL; // exclude b=0 when a=0 (zero coeff)
        bool alive=true;
        for(int j=0;j<n;j++){
            const uint64_t *m=&mask[((size_t)j*7+ua[j*N1+a])*W];
            uint64_t any=0;
            for(int w=0;w<W;w++){cur[w]&=m[w];any|=cur[w];}
            if(!any){alive=false;break;}
        }
        if(alive){
            // find first b set
            int b=-1; for(int w=0;w<W;w++)if(cur[w]){b=w*64+__builtin_ctzll(cur[w]);break;}
            badcnt++;
            if(badcnt==1){
                wcoef.clear(); int t=a; for(int q=0;q<k1;q++){wcoef.push_back(t%7);t/=7;} t=b; for(int q=0;q<k2;q++){wcoef.push_back(t%7);t/=7;}
                printf("BAD");for(int q=0;q<k;q++)printf(" %d",wcoef[q]);printf("\n");
            }
        }
    }
    printf("TOTALBAD %lld\n",badcnt);
    return badcnt==0?0:1;
}
