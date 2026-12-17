// Enumerate 9 sites on Z-left by horizontal multiplicities, not by cyclic gaps.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <omp.h>
using namespace std;
using U=uint64_t;
struct V{
    U a=0,b=0,c=0,d=0,e=0;
    V operator^(V o)const{return {a^o.a,b^o.b,c^o.c,d^o.d,e^o.e};}
    int bound()const{
        U x=a^b,y=c^d;
        return popcount(x|y|(a^c)|(c^e))+popcount((a&b)^(c&d)^(x&y)^((x^y)&e));
    }
};
int readvec(V& v){
    int s,t;U w[5];
    assert(scanf("%d%d%lu%lu%lu%lu%lu",&s,&t,w,w+1,w+2,w+3,w+4)==7);
    for(int j=0;j<62;j++)for(int k=0;k<5;k++){
        U *g[]={&v.a,&v.b,&v.c,&v.d,&v.e};
        int q=10*(j/2)+j%2+2*k;
        if((w[q/64]>>(q%64))&1)*g[k]|=U(1)<<j;
    }
    return s;
}
int label[31];
V data0[310];
struct List {int x;vector<int> bits; vector<V> vals;};
List lists[31][11][2];
struct Job{int count=0;array<List*,9> parts;};
vector<Job> jobs;
int n;
U expected=0;
void build(array<int,31>& m,int start,int left){
    if(left){
        for(int j=start;j<31;j++){
            m[j]+=2;
            build(m,j,left-2);
            m[j]-=2;
        }
        return;
    }
    int pivot=-1;
    for(int j=0;j<31;j++)if(m[j]%2&&m[j]!=5){pivot=j;break;}
    assert(pivot>=0);
    Job J{};U size=1;
    int sy=0;
    for(int j=0;j<31;j++)if(m[j]){
        auto L=&lists[j][m[j]][j==pivot];
        assert(!L->vals.empty());
        J.parts[J.count++]=L;
        size*=L->vals.size();
        if(m[j]%2)sy^=label[j];
    }
    assert(!sy&&J.count>=3);
    expected+=size;
    sort(J.parts.begin(),J.parts.begin()+J.count,[](auto a,auto b){return a->vals.size()<b->vals.size();});
    jobs.push_back(J);
}
void odd(int lo,int cnt,int s,unsigned mask){
    bool keep=!(cnt%2||s);
    if(keep){
        for(int i=1;i<31;i++)if((((mask<<i)|(mask>>(31-i)))&0x7fffffffu)<mask)keep=false;
    }
    if(keep){
        array<int,31> m{};
        for(int i=0;i<31;i++)m[i]=(mask>>i)&1;
        build(m,0,n-popcount(mask));
    }
    if(cnt)for(int j=lo;j<31;j++)odd(j+1,cnt-1,s^label[j],mask|(1u<<j));
}
struct Search{
    const Job& job;
    U tested=0,hits=0;
    int selected[9]{};
    __attribute__((noinline)) void hit(int i,int w){
        hits++;
        selected[job.count-1]=i;
        #pragma omp critical
        {
            printf("H %d",w);
            for(int k=0;k<job.count;k++){
                auto L=job.parts[k];int bits=L->bits[selected[k]];
                for(int j=0;j<10;j++)if(bits>>j&1)printf(" %d",10*L->x+j);
            }
            puts("");fflush(stdout);
        }
    }
    void run(int h,V v){
        const auto& a=job.parts[h]->vals;
        if(h+1==job.count){
            tested+=a.size();
            for(int k=0;k<int(a.size());k++){
                int b=(v^a[k]).bound();
                if(__builtin_expect(b<=43-n,0))hit(k,b);
            }
            return;
        }
        for(int i=0;i<int(a.size());i++){
            selected[h]=i;run(h+1,v^a[i]);
        }
    }
};
int main(int argc,char** argv){
    assert(argc==2);n=atoi(argv[1]);assert(n==7||n==9);
    int d;assert(scanf("%d",&d)==1&&d==12);
    for(int i=0;i<12;i++){V v{};assert(readvec(v)==0&&v.bound()==0);}
    for(int i=0;i<310;i++){
        int t=readvec(data0[i]);
        if(i%10==0)label[i/10]=t;
        assert(t==label[i/10]&&t>0&&t<32);
    }
    for(int i=0;i<31;i++)for(int j=0;j<i;j++)assert(label[i]!=label[j]);
    for(int i=0;i<31;i++)for(unsigned mask=1;mask<1024;mask++){
        V v{};int sum=0;
        for(int j=0;j<10;j++)if((mask>>j)&1){sum+=j;v=v^data0[10*i+j];}
        for(int b=0;b<=(sum%10==0);b++){
            auto &L=lists[i][popcount(mask)][b];
            L.x=i;L.bits.push_back(mask);L.vals.push_back(v);
        }
    }
    // All nonempty least-rotation masks include bit 0.
    odd(1,n-1,label[0],1);
    printf("PLAN %d %zu %lu\n",n,jobs.size(),expected);fflush(stdout);
    U tested=0,hits=0;
    int done=0;
    double start=omp_get_wtime();
    #pragma omp parallel for schedule(dynamic) reduction(+:tested,hits)
    for(int h=0;h<int(jobs.size());h++){
        Search a{jobs[h]};
        a.run(0,{});
        tested+=a.tested;hits+=a.hits;
        #pragma omp critical
        {
            if(++done%1000==0)fprintf(stderr,"%d/%zu %.2f\n",done,jobs.size(),omp_get_wtime()-start);
        }
    }
    assert(tested==expected);
    printf("DONE %d %lu %lu %.3f\n",n,tested,hits,omp_get_wtime()-start);
}
