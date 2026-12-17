// BB620: enumerate small exterior halves up to cyclic rotation; coords via CRT.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <omp.h>
using namespace std;
using U=uint64_t;
using V=array<U,5>;
struct Piece{unsigned syn=0,tag=0;V v{};
 Piece operator^(const Piece& b)const{
   Piece a{syn^b.syn,tag^b.tag};
   for(int i=0;i<5;i++)a.v[i]=v[i]^b.v[i];
   return a;
 }
};
bool bit(const V& v,int i){return (v[i/64]>>(i%64))&1;}
int physical(int t){return (t%31)*10+t%10;}
int index0(int i,int j){return 10*(i/2)+i%2+2*j;}
Piece readin(){
  Piece a;cin>>a.syn>>a.tag;V w;
  for(auto& r:w)cin>>r;
  assert(cin&&a.syn<32&&a.tag<(1u<<19)&&(w[4]>>54)==0);
  for(int i=0;i<62;i++)for(int j=0;j<5;j++)
    if(bit(w,index0(i,j)))a.v[j]|=U(1)<<i;
  return a;
}
int floorweight(V x){
  U a=x[0]^x[1], b=x[2]^x[3], c=a^b;
  U many=(x[0]&x[1])^(x[2]&x[3])^(a&b)^(c&x[4]);
  U mixed=a|b|(x[0]^x[2])|(x[2]^x[4]);
  return popcount(many)+popcount(mixed);
}
vector<Piece> span0(1);
Piece outp[310];
int off,cut;
struct Record{
 U leaves=0,raw=0,valid=0,possible=0,logical=0,stabilizer=0;
 int best=10000;
 array<int,12> a{};
 void test(int k,const Piece& x){
    leaves++;
    if(x.syn)return;
    valid++;
    if(floorweight(x.v)+k>cut)return;
    possible++;
    for(auto& v:span0){
        auto y=x^v;
        int w=k;
        for(U t:y.v)w+=popcount(t);
        if(w>cut)continue;
        if(!y.tag){stabilizer++;continue;}
        logical++;
        if(w>=best)continue;
        best=w;
        #pragma omp critical
        {
           cout<<"WORD "<<off<<" "<<k<<" "<<w<<":";
           for(int j=0;j<k;j++)cout<<" "<<310-off+physical(a[j]);
           for(int i=0;i<62;i++)for(int j=0;j<5;j++)
             if(y.v[j]>>i&1)cout<<" "<<off+index0(i,j);
           cout<<endl;
        }
    }
 }
 // Anchor after a largest gap. The final gap has length 310-a[k-1].
 void dfs(int k,int d,int maxgap,const Piece& x){
    int prev=a[d-1];
    if(d+1==k){
       int hi=min(310-maxgap,(310+prev)/2);
       for(int i=prev+1;i<=hi;i++){
          a[d]=i;
          test(k,x^outp[i]);
       }
       return;
    }
    int hi=310-maxgap-(k-d-1);
    for(int i=prev+1;i<=hi;i++){
       a[d]=i;
       dfs(k,d+1,max(maxgap,i-prev),x^outp[i]);
    }
 }
};
int main(int argc,char**argv){
 assert(argc==5);
 off=stoi(argv[1]);cut=stoi(argv[2]);
 int low=stoi(argv[3]),high=stoi(argv[4]);
 int r;cin>>r;assert((off==0&&r==7)||(off==310&&r==12));
 assert(low>=0&&low<=high&&high<=10);
 for(int i=0;i<r;i++){
   auto a=readin();
   assert(!a.syn&&floorweight(a.v)==0);
   for(int t=0;t<1<<i;t++)span0.push_back(a^span0[t]);
 }
 array<Piece,310> natural;
 for(auto& y:natural)y=readin();
 for(int t=0;t<310;t++)outp[t]=natural[physical(t)];
 for(int k=low;k<=high;k++){
    double start=omp_get_wtime();
    vector<Record> records(310);
    if(k<=1)records[0].test(k,k?outp[0]:Piece{});
    else if(k==2)records[0].dfs(k,1,155,outp[0]);
    else {
       #pragma omp parallel for schedule(dynamic)
       for(int t=1;t<310;t++){
          auto& a=records[t];a.a[1]=t;
          a.dfs(k,2,max(t,(310+k-1)/k),outp[0]^outp[t]);
       }
    }
    Record z;
    for(auto& a:records){
       z.leaves+=a.leaves;z.valid+=a.valid;z.possible+=a.possible;
       z.stabilizer+=a.stabilizer;z.logical+=a.logical;z.best=min(z.best,a.best);
    }
    cout<<"k="<<k<<" sets="<<z.leaves<<" consistent="<<z.valid<<" tested="<<z.possible
        <<" trivial="<<z.stabilizer<<" logical="<<z.logical<<" best="<<z.best<<" time="<<omp_get_wtime()-start<<endl;
 }
}
