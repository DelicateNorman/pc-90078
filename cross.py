"""Check every survivor of the second (polynomial + ballot) search."""
from poly import *
from collections import Counter
from itertools import combinations
import sys

def full(H):
    return [sum(1<<(310*c+10*((i+x)%31)+(j+y)%10)
                for c,T in enumerate(H) for x,y in T)
            for i,j in product(range(31),range(10))]
X=full([A,B])
Z=full([[(-i,-j) for i,j in M] for M in [B,A]])
def reduce(x,b,carry=0):
    while x:
        t=x&-x
        if t not in b:break
        y,v=b[t]
        x^=y;carry^=v
    return x,carry
def basis(cols):
    b={}
    kernel=[]
    for i,z in enumerate(cols):
        x,t=reduce(z,b,1<<i)
        if x:b[x&-x]=(x,t)
        else:kernel.append(t)
    return b,kernel
stab=basis(Z)[0]
assert len(stab)==303
def small(T):
    return [sum(1<<(2*((x-i)%31)+(y-j)%2) for i,j in T)
            for x,y in product(range(31),range(2))]
def repeat(t):
    return sum(1<<(10*i+2*k+b) for i,b in product(range(31),range(2)) if t>>(2*i+b)&1 for k in range(5))
def xor(v):
    x=0
    for k in v:x^=k
    return x
def choices(rows):
    L=[0]
    for x in rows:
        v=repeat(x)
        L.extend([i^v for i in L])
    return L

def stats(P):
    # Multiplicities in the two actual cyclic coordinates.
    a=[t for t in range(310) if coord(site(t)) in P]
    b=[t for t in range(310) if (t%31)*10+t%10 in P]
    assert len(a)==len(b)==len(P)
    wrap=[(b[i]-b[i-1])%310 for i in range(len(b))]
    ballot=[310*i-len(a)*t for i,t in enumerate(a)]
    reps=[tuple(sorted((z-h)%310 for z in b)) for h in b]
    den=reps.count(min(reps))
    return min(reps),wrap.count(max(wrap))//den,ballot.count(max(ballot))//den
def counts(k):
    row=[1]+[0]*309
    for j in range(1,k):
        total=0;nxt=[]
        for t,c in enumerate(row):
            nxt.append(total if k*t>=310*j else 0)
            total+=c
        row=nxt
    return sum(row)

def tagged_counts(k,off):
    # Count clockwise k-subsets obeying each prefix condition by
    # updating in descending degree, tracking the 5-bit GF(32) sum.
    a=[[0]*32 for j in range(k+1)]
    label=lambda t:powers[-site(t)[0]%31] if off else 0
    a[1][label(0)]=1
    for i in range(1,310):
        v=label(i)
        for j in range(min(i*k//310+1,k),1,-1):
            for r,n in enumerate(a[j-1]):a[j][r^v]+=n
    return sum(a[k]),a[k][0]

def run(k,off,folder=Path('logs')):
    F,D=(A,B) if off==0 else (B,A)
    b,K=basis(small(F));d=small(D)
    if off==0:
        assert len(K)==7
        groups=[((1<<310)-1,choices(K))]
    else:
        assert len(K)==12
        groups=[(repeat(sum(1<<(2*i+h) for i in range(31))),
                 choices([u for u in K if (u.bit_length()-1)%2==h])) for h in [0,1]]
        assert all(len(g)==64 and all((v&m)==v for v in g) for m,g in groups)
    x=solve(F,D)
    W=[sum(1<<coord(r) for r in tr(x,*site(t))) for t in range(310)]
    def finish(T):
        z=xor(d[2*i+j%2] for i,j in map(site,T))
        r,a=reduce(z,b)
        assert not r
        t=xor(W[i] for i in T)^repeat(a)
        parts=[]
        for m,g in groups:
            u=t&m
            parts.append(min((u^w for w in g),key=int.bit_count))
        w=xor(parts)
        return w
    if k>=4:
        out=(folder/f'bal{k}-{off}.txt').read_text().splitlines()
    else:
        out=[]
        valid=total=0
        for R in combinations(range(1,310),k-1):
            T=(0,)+R
            if any(t*k<310*i for i,t in enumerate(T)):continue
            total+=1
            if off and xor(powers[-site(t)[0]%31] for t in T):continue
            valid+=1
            y=xor(W[t] for t in T)
            pop=[sum(y>>(10*i+2*j+h)&1 for j in range(5)) for i,h in product(range(31),range(2))]
            if sum(min(z,5-z) for z in pop)<=43-k:
                out.append('C '+str(sum(min(z,5-z) for z in pop))+' '+' '.join(map(str,T)))
        out.append(f'DONE {k} {total} {valid} {len(out)} 0')
    assert out and out[-1].startswith('DONE ')
    m,total,valid,passed=map(int,out[-1].split()[1:-1])
    assert m==k and total==counts(k) and passed==len(out)-1
    assert (total,valid)==tagged_counts(k,off)
    assert d and len(stab)==303
    seen=Counter();expected={};G={}
    # The 43-site witnesses provide actual positive controls for the independent solver.
    from input import dual
    import json
    data=json.load(open('case78.json'))['distance']
    ctl=list(map(dual,data['X']['witness'])) if off else data['Z']['witness']
    T0=[t for t in range(310) if 310-off+coord(site(t)) in ctl]
    assert finish(T0)==sum(1<<(q-off) for q in ctl if q//310==off//310)
    for line in out[:-1]:
        h,w,*T=line.split()
        assert h=='C'
        T=tuple(map(int,T))
        assert len(T)==len(set(T))==k and T[0]==0 and tuple(sorted(T))==T
        assert all(t*k>=310*i for i,t in enumerate(T))
        support={coord(site(t)) for t in T}
        key,wrap,times=stats(support)
        assert all(0<=i<310 for i in T) and T not in seen
        seen[T]=1
        assert expected.setdefault(key,times)==times
        base=xor(W[t] for t in T)
        pop=[sum(base>>(10*i+2*j+h)&1 for j in range(5)) for i,h in product(range(31),range(2))]
        assert sum(min(v,5-v) for v in pop)==int(w)<=43-k
        word=finish(T)<<off|sum(1<<q for q in support)<<(310-off)
        assert not any((word&r).bit_count()%2 for r in X)
        if 2*(43-k)<75:
            # No two distinct completions at this cutoff: kernel minimum at least 75.
            hits=[word] if word.bit_count()<=43 else []
        else:
            hits=[word^(v<<off) for v in choices(K) if (word^(v<<off)).bit_count()<=43]
        for v in hits:assert reduce(v,stab)[0]==0
        assert G.setdefault(key,(wrap,len(hits)))==(wrap,len(hits))
    assert Counter(stats({coord(site(t)) for t in T})[0] for T in seen)==expected
    projected=sum(v[0] for v in G.values())
    trivial=sum(v[0]*v[1] for v in G.values())
    print(k,off,'enumerated',total,'screens passed',passed,'distinct orbits',len(G),'mapped visits',projected,'stabilizers',trivial)
    raw=(folder/(f'k{k}-{off}.log' if k>6 else f'small{off}.log')).read_text().splitlines()
    a,=[l for l in raw if l.startswith(f'k={k} ')]
    d=dict(t.split('=') for t in a.split())
    assert int(d['tested'])==projected and int(d['trivial'])==trivial and int(d['logical'])==0
    print('All final counts agree.')
if __name__=='__main__':
    for n in sys.argv[1:]:
        k,off=map(int,n.split('-'))
        run(k,off)
