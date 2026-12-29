// Exact lower probabilities for FLEXIBLE.md, scaled by Q.
// Types R,U,long V,short V,W. Ports indexed from zero. Bits 0..6 are residues.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <iostream>
#include <map>
#include <vector>
#include <cassert>
using namespace std;
using I=long long;
const I Q=100000000000000LL;
I mul(I a,I b){return (__int128)a*b/Q;}
struct Msg{ I p[7][128]={}; };
struct Board{int z[5];I p;};
int addm[128][128],negm[128], good[5][128];
vector<Board> D;
int h[5][2]={{2,2},{2,5},{3,1},{3,6},{1,3}};
I L[4]={10646438270899,5908327496201,3278874391052,1819638007407};
Msg base[5],P[5][5],R[5][5];
void init(){
 for(int i=0;i<128;i++)for(int a=0;a<7;a++)if(i>>a&1){
  negm[i]|=1<<((7-a)%7);
  for(int j=0;j<128;j++)for(int b=0;b<7;b++)if(j>>b&1)addm[i][j]|=1<<((a+b)%7);
 }
 for(int u=-1;u<=1;u++)for(int v=-1;v<=1;v++)for(int w=-1;w<=1;w++){
  Board t; t.p=L[abs(u)+abs(v)+abs(w)];
  for(int i=0;i<5;i++){
   int z=t.z[i]=(70+h[i][0]*(v+w)+h[i][1]*(u+v-w))%7;
   base[i].p[z][1<<z]+=t.p;
   for(int B=0;B<128;B++)if(B>>z&1)good[i][B]|=1<<D.size();
  }
  D.push_back(t);
 }
}
// Couple all possible child types to a common smaller set. Retain the
// actual symbol even when discarding alternatives.
Msg meet(int port,vector<const Msg*> a){
 Msg res;
 for(int z=0;z<7;z++){
  I rem=base[port].p[z][1<<z];
  for(int B=1;B<128;B++)if(B!=(1<<z)){
   I val=Q;
   for(auto t:a)val=min(val,t->p[z][B]);
   res.p[z][B]=val;rem-=val;
  }
  assert(rem>=0);res.p[z][1<<z]=rem;
 }
 return res;
}
// For each actual parent symbol retain the allowed parent set J - (A+B).
Msg row(const Msg& a,const Msg* b=nullptr){
 Msg s,out;
 if(!b)s=a;
 else for(int i=0;i<7;i++)for(int A=1;A<128;A++)if(a.p[i][A])
  for(int j=0;j<7;j++)for(int B=1;B<128;B++)if(b->p[j][B])
   s.p[(i+j)%7][addm[A][B]]+=mul(a.p[i][A],b->p[j][B]);
 for(int i=0;i<7;i++)for(int A=1;A<128;A++)if(s.p[i][A])
  for(int y:{0,1,6})out.p[(y+7-i)%7][addm[67][negm[A]]]+=mul(s.p[i][A],y?184116639630295LL:331766720739409LL);
 return out;
}
// Intersect the four row constraints on the 27 possible triples.
Msg board(int t,int i){
 Msg res;
 for(auto &v:D){
  map<int,I> s={{(1<<27)-1,v.p}};
  for(int j=0;j<5;j++)if(j!=i){
   map<int,I> next;
   for(int B=1;B<128;B++)if(I p=R[t][j].p[v.z[j]][B])
    for(auto [A,q]:s)if(I val=mul(p,q))next[A&good[j][B]]+=val;
   s.swap(next);
  }
  for(auto [A,q]:s){
   int B=0;
   for(int a=A;a;a&=a-1)B|=1<<D[__builtin_ctz(a)].z[i];
   res.p[v.z[i]][B]+=q;
  }
 }
 return res;
}
int main(){
 init();
 for(auto &t:P)copy(base,base+5,t);
 for(int k=1;k<=5;k++){
  for(int i:{0,1}){
   Msg b=meet(i,{&P[0][i],&P[1][i],&P[2][i],&P[3][i],&P[4][i]});
   for(auto &t:R)t[i]=row(b,&b);
  }
  Msg v=meet(2,{&P[2][2],&P[3][2]});
  R[0][2]=row(P[0][3]);R[0][3]=row(P[0][2]);R[0][4]=row(P[0][4],&P[1][2]);
  R[1][2]=row(P[0][4],&P[0][4]);R[1][3]=row(P[1][4],&v);R[1][4]=row(P[1][3],&v);
  R[2][2]=R[3][2]=row(P[1][3],&P[1][4]);
  R[2][3]=row(P[2][4],&P[4][2]);R[2][4]=row(P[2][3],&P[4][2]);
  R[4][2]=row(P[2][3],&P[2][4]);
  for(int t:{3,4})for(int j:{3,4})R[t][j]=row(P[t][7-j]);
  I low=Q;
  for(int t=0;t<5;t++){
   for(int i=0;i<5;i++){
    P[t][i]=board(t,i);
    I full=0,tot=0;
    for(int z=0;z<7;z++){
     full+=P[t][i].p[z][127];
     for(int b=1;b<128;b++)tot+=P[t][i].p[z][b];
    }
    assert(tot<=Q);low=min(low,full);

   }

  }
  cout<<"depth "<<k<<" minimum full mass "<<low<<"/"<<Q<<endl;
  if(k==5)assert(low>99998000000000LL);
 }
}
