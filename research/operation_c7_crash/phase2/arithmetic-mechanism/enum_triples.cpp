#include <bits/stdc++.h>
using namespace std;
int M; long long ncomp=0;
set<array<int,4>> W; set<array<int,9>> T;
int n[7];
void rec(int pos,int rem){
  if(pos==6){ n[6]=rem;
    long long w0=0,w1=0,w2=0,w3=0;
    for(int a=0;a<7;a++){ w0+=1LL*n[a]*n[a]; w1+=1LL*n[a]*n[(a+1)%7]; w2+=1LL*n[a]*n[(a+2)%7]; w3+=1LL*n[a]*n[(a+3)%7]; }
    ncomp++;
    W.insert({(int)w0,(int)w1,(int)w2,(int)w3});
    array<int,9> t = {
      2*(int)(w0-w3), 2*(int)(w1-w3), 2*(int)(w2-w3),
      2*(int)(w0-w2), 2*(int)(w3-w2), 2*(int)(w1-w2),
      2*(int)(w0-w1), 2*(int)(w2-w1), 2*(int)(w3-w1)};
    T.insert(t);
    return; }
  for(int a=0;a<=rem;a++){ n[pos]=a; rec(pos+1,rem-a); }
}
int main(int argc,char**argv){
  M=atoi(argv[1]);
  rec(0,M);
  printf("M=%d comps=%lld distinct_w=%zu distinct_triples=%zu\n",M,ncomp,W.size(),T.size());
  if(argc>2){
    FILE*f=fopen(argv[2],"w");
    for(auto &t:T){ for(int i=0;i<9;i++) fprintf(f,"%d%c",t[i],i==8?10:32); }
    fclose(f);
  }
  return 0;
}