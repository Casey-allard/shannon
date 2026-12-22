#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cstdint>
#include <cstdio>
using namespace std;
int main(int argc,char**argv){
    string fn=argv[1]; ifstream f(fn,ios::binary);
    int K[9][27]; f.read((char*)K,sizeof(K));
    // normalize mod7 0..6
    for(int i=0;i<9;i++)for(int j=0;j<27;j++){K[i][j]%=7;if(K[i][j]<0)K[i][j]+=7;}
    int delta[7][27]; for(int c=0;c<7;c++)for(int j=0;j<27;j++)delta[c][j]=(c*K[8][j])%7;
    long long bad=0; int w[9]={0};
    // iterate first 8 coefficients
    for(int c0=0;c0<7;c0++) for(int c1=0;c1<7;c1++) for(int c2=0;c2<7;c2++) for(int c3=0;c3<7;c3++)
    for(int c4=0;c4<7;c4++) for(int c5=0;c5<7;c5++) for(int c6=0;c6<7;c6++) for(int c7=0;c7<7;c7++){
        int cs[8]={c0,c1,c2,c3,c4,c5,c6,c7};
        bool allzero=true; for(int q=0;q<8;q++) if(cs[q]) allzero=false;
        int base[27]; for(int j=0;j<27;j++){int s=0;for(int q=0;q<8;q++)s+=cs[q]*K[q][j];base[j]=s%7;}
        for(int c8=0;c8<7;c8++){
            if(allzero && c8==0) continue;
            bool hit=false;
            for(int j=0;j<27;j++){int v=base[j]+delta[c8][j]; v%=7; if(v==3||v==4){hit=true;break;}}
            if(!hit){
                bad++;
                if(bad==1){for(int q=0;q<7;q++)w[q]=cs[q]; w[7]=c8; printf("BAD");for(int q=0;q<9;q++)printf(" %d",w[q]);printf("\n");}
            }
        }
    }
    printf("TOTALBAD %lld\n",bad);
    return bad==0?0:1;
}
