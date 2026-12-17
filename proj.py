"""Project one half against the other using full binary column elimination."""
import json
from collections import Counter
from pathlib import Path
from input import pack,rank
def pivot(rows):
 b={}
 for w in rows:
    while w:
        k=w.bit_length()-1
        if k in b:w^=b[k]
        else:b[k]=w;break
 return b
def red(w,b):
 for k in sorted(b,reverse=True):
    if w>>k&1:w^=b[k]
 return w
def span(B):
 L=[0]
 for w in B:L.extend([v^w for v in L])
 return L

def project(rows,offset):
    B={};ker=[]
    cols=[sum(1<<i for i,r in enumerate(rows) if r>>j&1) for j in range(620)]
    def reduce(x,y):
        for k in sorted(B,reverse=True):
            if x>>k&1:x^=B[k][0];y^=B[k][1]
        return x,y
    for i in range(310):
        x,y=reduce(cols[offset+i],1<<i)
        if x:B[x.bit_length()-1]=(x,y)
        else:ker.append(y)
    out=[reduce(cols[310-offset+j],0) for j in range(310)]
    return ker,out

def initialize():
    X,Z=([pack(r) for r in json.load(open('case78.json'))['checks'][n]] for n in 'XZ')
    for side in (0,310):
        ker,rest=project(X,side)
        b=pivot(Z)
        print('free',side,'kernel',len(ker),'residual dimension',rank(x for x,y in rest))
        words=span(ker)
        print('kernel',sorted(Counter(v.bit_count() for v in words).items()))
        print('kernel logical',sorted(Counter(v.bit_count() for v in words if red(v<<side,b)).items()))
        ids={x:i for i,x in enumerate(sorted(set(x for x,y in rest)))}
        print('labels',Counter(ids[x] for x,y in rest),'samples',[ids[x] for x,y in rest[:31]])
        tags=[red(v<<side,b) for v in ker]+[red((w<<side)^(1<<(310-side+i)),b) for i,(x,w) in enumerate(rest)]
        assert rank(tags)==len(tags)-303
        print('free tags',rank(tags[:len(ker)]),'quotient rank',rank(tags))
        basis=pivot(tags)
        def encode(t):
            q=0
            for i,k in enumerate(sorted(basis,reverse=True)):
                if t>>k&1:t^=basis[k];q|=1<<i
            assert t==0
            return q
        G=pivot(x for x,y in rest)
        def syndrome(x):
            v=0
            for j,k in enumerate(sorted(G,reverse=True)):
                if x>>k&1:x^=G[k];v|=1<<j
            assert x==0
            return v
        with open('data'+str(side)+'.txt','w') as file:
            print(len(ker),file=file)
            for (x,w),tag in zip([(0,k) for k in ker]+rest,tags):
                print(syndrome(x),encode(tag),*((w>>(i*64))&((1<<64)-1) for i in range(5)),file=file)
if __name__=='__main__':initialize()
