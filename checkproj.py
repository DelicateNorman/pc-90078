from pathlib import Path
import json
from itertools import product
import math

def rows(terms):
    masks=[]
    for i,j in product(range(31),range(10)):
        masks.append(sum(1<<(310*b+10*((i+x)%31)+(j+y)%10) for b,T in enumerate(terms) for x,y in T))
    return masks
A=[(0,0),(5,8),(6,7),(15,7)]
B=[(0,0),(14,8),(18,4),(20,6)]
H=rows([A,B])
S=rows([[(-x,-y) for x,y in t] for t in [B,A]])

def rank(V):
    z={}
    for x in V:
        while x and x&-x in z:x^=z[x&-x]
        if x:z[x&-x]=x
    return len(z)
def syn(x):return sum(((x&v).bit_count()&1)<<k for k,v in enumerate(H))
def block(x,i):
    return (x>>i)&((1<<310)-1)
assert rank(H)==rank(S)==303 and not any(syn(v) for v in S)
assert sorted((10*(t%31)+t%10) for t in range(310))==list(range(310))
print('input OK, even/odd five-site group test')
for val in range(32):
    bits=[(val>>j)&1 for j in range(5)]
    a,b,c,d,e=bits
    mixed=(a^b)|(c^d)|(a^c)|(c^e)
    many=(a&b)^(c&d)^((a^b)&(c^d))^((a^b^c^d)&e)
    assert mixed+many==min(sum(bits),5-sum(bits))

def check(side,table):
    r=int(table[0])
    assert r==(7 if side==0 else 12)
    vectors=[]; resid=[]; tags=[]
    for j,line in enumerate(table[1:]):
        s,t,*parts=map(int,line.split())
        assert 0<=s<32 and 0<=t<(1<<19) and len(parts)==5
        assert all(0<=a<(1<<64) for a in parts)
        w=sum(a<<(64*i) for i,a in enumerate(parts))
        assert w<1<<310
        x=w<<side
        if j<r:
            assert all((w>>(i*10+a)&1)==(w>>(i*10+a%2)&1)
                       for i in range(31) for a in range(10))
        else:x|=1<<(310-side+j-r)
        vectors.append(x)
        resid.append(s)
        tags.append(t)
    assert len(vectors)==rank(vectors)==310+r
    full=list(map(syn,vectors))
    assert not any(full[:r]+resid[:r])
    assert rank(full)==rank(resid)==rank([32*v+s for v,s in zip(full,resid)])==r-7
    codes=[x|(s<<620)|(t<<625) for x,s,t in zip(vectors,resid,tags)]
    assert rank(codes+S)==310+r
    assert rank([s|(t<<5) for s,t in zip(resid,tags)])==r+7
    if side:
        vals=[resid[r+10*(i%31)+i%10] for i in range(310)]
        assert sorted(vals[:31])==list(range(1,32)) and vals==vals[:31]*10
    print(side,'rank and projection',rank(vectors),rank(resid),'joint kernel dimension',len(codes)-rank([s|(t<<5) for s,t in zip(resid,tags)]))
for side in (0,310):
    inp=Path('data'+str(side)+'.txt').read_text().splitlines()
    check(side,inp)
    for j in range(7):
        bad=inp.copy()
        at=1 if j<2 else 4
        z=list(map(int,inp[at].split()))
        z[j]^=1
        bad[at]=' '.join(map(str,z))
        try:check(side,bad)
        except AssertionError:continue
        raise RuntimeError(('failed mutation',side,j))
    print('rejected 7 perturbations')
