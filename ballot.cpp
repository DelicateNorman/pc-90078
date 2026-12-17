// Anchor at the minimum deviation from evenly spaced positions.
// The polynomial table encodes four bit planes; the fifth is their XOR.
#include <array>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <omp.h>
using namespace std;
using U=uint64_t;
struct V{
    U a,b,c,d;
    V operator^(V o)const{return {a^o.a,b^o.b,c^o.c,d^o.d};}
    int bound()const{
        return popcount(a|b|c|d)+popcount((a|b)^(c|d)^((a^b)&(c^d)));
    }
};
V layer[310];
int tag[310],pos[32],limit,n;
struct Stats {
    U count=0,consistent=0,passed=0;
    int p[12]{};
    void emit(int i,int lb) {
        p[n-1]=i;
        passed++;
        #pragma omp critical
        {
            printf("C %d",lb);
            for(int k=0;k<n;k++)printf(" %d",p[k]);
            puts("");
        }
    }
    void rec(int j,V x,int t){
        int lo=max(p[j-1]+1,(310*j+n-1)/n);
        if(j==n-1){
            count+=310-lo;
            if(!tag[0]){
                consistent+=310-lo;
                for(int i=lo;i<310;i++){
                    int lb=(x^layer[i]).bound();
                    if(__builtin_expect(lb<=limit,0))emit(i,lb);
                }
            }else if(t){
                int a=lo+(310+pos[t]-lo)%31;
                consistent+=(340-a)/31;
                for(int i=a;i<310;i+=31){
                    int lb=(x^layer[i]).bound();
                    if(__builtin_expect(lb<=limit,0))emit(i,lb);
                }
            }
            return;
        }
        for(int k=lo;k<=310-(n-j);k++){
            p[j]=k;
            rec(j+1,x^layer[k],t^tag[k]);
        }
    }
};
int main(int argc,char**argv){
    assert(argc==3);
    n=atoi(argv[1]);limit=atoi(argv[2])-n;assert(n>=4&&n<=10);
    fill(pos,pos+32,-1);
    for(int i=0;i<310;i++){
        V &v=layer[i];
        assert(scanf("%d%lu%lu%lu%lu",&tag[i],&v.a,&v.b,&v.c,&v.d)==5);
        assert(0<=tag[i]&&tag[i]<32);
        if(tag[0]){
            assert(tag[i]&&(!i||i>=31||pos[tag[i]]==-1));
            if(i<31)pos[tag[i]]=i;
            assert(pos[tag[i]]==i%31);
        }else assert(tag[i]==0);
    }
    U a=0,b=0,c=0;
    double start=omp_get_wtime();
    vector<array<int,2>> jobs;
    for(int r=(310+n-1)/n;r<=311-n;r++)
        for(int s=max(r+1,(620+n-1)/n);s<=312-n;s++)
            jobs.push_back({r,s});
    int done=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:a,b,c)
    for(int h=0;h<int(jobs.size());h++){
        auto [r,s]=jobs[h];
        Stats L;L.p[1]=r;L.p[2]=s;
        L.rec(3,layer[0]^layer[r]^layer[s],tag[0]^tag[r]^tag[s]);
        a+=L.count;b+=L.consistent;c+=L.passed;
        #pragma omp critical
        {
            if((++done)%2000==0)fprintf(stderr,"%d/%zu %.2f\n",done,jobs.size(),omp_get_wtime()-start);
        }
    }
    printf("DONE %d %lu %lu %lu %.3f\n",n,a,b,c,omp_get_wtime()-start);
}
