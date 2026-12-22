// Fast full/early hitting checker for 10x30 kernel over F7; enumerates all nonzero 7^10-1 coefficient vectors.
#include <iostream>
#include <fstream>
#include <vector>
#include <thread>
#include <atomic>
#include <string>
#include <cstdint>
using namespace std;
int R=10,N=30; int K[10][30];
long long pow7[11];
atomic<long long> badcount(0); string mode="full";
void worker(int c0){
    int syn[30]; int d[9]={0}; for(int j=0;j<N;j++) syn[j]=(c0*K[0][j])%7;
    long long total=pow7[9]; int limit=(c0==0)?1:0; // skip zero vector
    for(long long it=0; it<total; it++){
        if(it>=limit){
            bool ok=false; for(int j=0;j<N;j++) if(syn[j]==3||syn[j]==4){ok=true;break;}
            if(!ok){ long long b=badcount.fetch_add(1)+1; if(mode=="early" && b>0) return; }
        }
        // increment digits[0..8] (corresponding rows 1..9)
        for(int p=0;p<9;p++){
            if(d[p]<6){ d[p]++; int row=p+1; for(int j=0;j<N;j++){int v=syn[j]+K[row][j]; if(v>=7)v-=7; syn[j]=v;} break; }
            else { int old=d[p]; d[p]=0; int row=p+1; int dec=7-old; for(int j=0;j<N;j++){int v=syn[j]-dec*K[row][j]; v%=7; if(v<0)v+=7; syn[j]=v;} }
        }
    }
}
int main(int argc,char**argv){
    // args Kfile (binary 10*30 uint8), mode full|early
    if(argc<3) return 2; string f=argv[1]; mode=argv[2];
    ifstream in(f,ios::binary); unsigned char buf[300]; in.read((char*)buf,300);
    for(int i=0;i<10;i++)for(int j=0;j<30;j++) K[i][j]=buf[i*30+j];
    pow7[0]=1; for(int i=1;i<=10;i++)pow7[i]=pow7[i-1]*7;
    vector<thread> th; for(int c0=0;c0<7;c0++) th.emplace_back(worker,c0);
    for(auto&t:th)t.join();
    cout<<badcount.load()<<"\n"; return 0;
}
