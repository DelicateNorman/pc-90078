"""Verify the two independent nine-left lists and extract all light logicals."""
import json
from collections import Counter
from math import comb
from pathlib import Path
from itertools import product

from cross import X,Z,basis,xor,reduce,stab,tagged_counts,small,repeat,choices
from input import dual,move,pack,W,rank
from poly import solve,A,B,tr,coord,site,powers

N=9
# Lexicographic minimum must translate a left site to zero.
def norm(Q):
    return min(tuple(sorted(move(j,-(i//10),-i%10)
                                for j in Q)) for i in Q if i<310)


def jobs(n):
    # DP through the 31 groups of ten sites, tracking the five-bit sum;
    # one unit per multiplicity pattern, binomial factors per support.
    d={(0,0): (1,1)}
    for i in range(31):
        z={}
        for (k,t),(a,b) in d.items():
            for j in range(n-k+1):
                key=k+j,t^(powers[-i%31] if j%2 else 0)
                m,r=z.get(key,(0,0))
                z[key]=m+a,r+b*comb(10,j)
        d=z
    a,b=d[n,0]
    assert a%31==0 and b%310==0 and b//310==tagged_counts(n,310)[1]
    return a//31,b//310


def rows(s,kind):
    lines=s.splitlines()
    assert lines and lines[-1].startswith('DONE ')
    _,k,t,h,time=lines.pop().split()
    m,n=jobs(N)
    assert int(t)==n and int(k)==N
    if kind=='H':
        assert lines.pop(0)==f'PLAN 9 {m} {n}'
    assert int(h)==len(lines)
    got={}
    for l in lines:
        flag,w,*raw=l.split()
        p=list(map(int,raw))
        assert flag==kind and len(set(p))==len(p)==9 and min(p)>=0 and max(p)<310
        if flag=='C':
            assert p[0]==0 and p==sorted(p)
            assert all(N*v>=310*i for i,v in enumerate(p))
            p=[coord(site(x)) for x in p]
        else:
            M=Counter(i//10 for i in p)
            odd=[i for i,c in M.items() if c%2]
            assert pack(odd)==min(pack((i+k)%31 for i in odd) for k in range(31))
            z=min(i for i in odd if M[i]!=5)
            assert sum(i%10 for i in p if i//10==z)%10==0
        assert xor(powers[-(i//10)%31] for i in p)==0
        key=norm(p)
        assert key not in got and 0<=int(w)<=34
        got[key]=int(w)
    return got


def bits(w):
    while w:
        i=w&-w
        yield i.bit_length()-1
        w-=i


def two_solvers():
    # 310-row physical reduction, no use of any compressed tag or field.
    cols=[sum(((h>>q)&1)<<r for r,h in enumerate(X)) for q in range(620)]
    basis0,K=basis(cols[310:])
    assert len(basis0)==298 and len(K)==12
    sums=[0]
    for v in K:sums.extend([v^u for u in sums])
    assert min(v.bit_count() for v in sums if v)==75
    def direct(P):
        syndrome=xor(cols[i] for i in P)
        rem,y=reduce(syndrome,basis0)
        assert rem==0
        return min((y^v for v in sums),key=int.bit_count)
    # Polynomial action on the even subspace, 62-row reduction on the
    # fibre-constant subspace. Minimize independently on the two parities.
    J,L=basis(small(B))
    D=small(A)
    x=solve(B,A)
    corrected=[pack(coord(q) for q in tr(x,*divmod(j,10))) for j in range(310)]
    variants=[]
    for j in (0,1):
        mask=repeat(sum(1<<(2*i+j) for i in range(31)))
        vec=choices([v for v in L if (v.bit_length()-1)%2==j])
        assert len(vec)==64 and all((v&mask)==v for v in vec)
        variants.append((mask,vec))
    def poly(P):
        rem,c=reduce(xor(D[2*(q//10)+q%2] for q in P),J)
        assert rem==0
        y=xor(corrected[i] for i in P)^repeat(c)
        return xor(min(((y&mask)^a for a in vs),key=int.bit_count) for mask,vs in variants)
    return direct,poly


def verify(candidates):
    direct,poly=two_solvers()
    weights=Counter();out=[]
    for P,lb in sorted(candidates.items()):
        y=direct(P);z=poly(P)
        assert y.bit_count()==z.bit_count()
        pop=[sum(y>>(10*i+h+2*k)&1 for k in range(5)) for i,h in product(range(31),range(2))]
        assert lb==sum(min(t,5-t) for t in pop)
        for v in [y,z]:
            assert all(((pack(P)|(v<<310))&r).bit_count()%2==0 for r in X)
        weights[y.bit_count()+9]+=1
        if y.bit_count()<=34:
            assert y==z
            w=pack(P)|(y<<310)
            assert rank(Z+[w])==304 and reduce(w,stab)[0]
            out.append(list(bits(w)))
    return out,weights


def basic():
    q=[dual(i) for i in W['X']]
    p=norm(q)
    assert sum(i<310 for i in p)==9
    left=[i for i in p if i<310]
    for fn in two_solvers():assert fn(left)==pack(i-310 for i in p if i>=310)
    print('Normalized challenge X witness completes in Z from nine left positions.')
    print('Counts',jobs(N))


def class_distribution(out):
    # reduce() alone tests membership; it stops at a nonpivot and
    # is NOT canonical on a nonzero coset. Eliminate every pivot.
    rows0=sorted((p,w) for p,(w,_) in stab.items())
    def normal(w):
        for p,z in rows0:
            if w&p:w^=z
        return w
    # Independent invariant: pair with a basis of ker Z. Equal
    # pairings iff the difference is in row Z.
    cols=[sum(((h>>q)&1)<<r for r,h in enumerate(Z)) for q in range(620)]
    _,K=basis(cols)
    assert len(K)==317 and rank(K)==317
    assert all(not (h&v).bit_count()%2 for h in Z for v in K)
    table={};counts=Counter();seen=set()
    for w in out:
        local=Counter()
        for i,j in product(range(31),range(10)):
            u=pack(move(q,i,j) for q in w)
            assert u not in seen and u.bit_count()==43
            assert all(not (h&u).bit_count()%2 for h in X)
            seen.add(u)
            a=normal(u)
            b=sum(((v&u).bit_count()%2)<<r for r,v in enumerate(K))
            assert a and b and table.setdefault(a,b)==b
            local[a]+=1
        assert len(local)==62 and set(local.values())=={5}
        counts.update(local)
    assert len(out)==7 and len(seen)==2170
    assert len(set(table.values()))==len(table)==62 and set(counts.values())=={35}
    print('2170 distinct Z supports; 62 nonzero logical classes x 35 words, five per class per orbit.')

def full(folder):
    basic()
    T=rows((folder/'triple9.txt').read_text(),'C')
    U=rows((folder/'columns9.txt').read_text(),'H')
    assert U==T
    out,weights=verify(T)
    assert list(norm([dual(q) for q in W['X']])) in out
    print('Matched',len(T),'orbits passing the fibre bound.')
    print('Minimum weight per left pattern, counts by weight:',sorted(weights.items()))
    print('Light orbits',len(out),'weights',sorted(Counter(map(len,out)).items()))
    class_distribution(out)
    return out

if __name__=='__main__':
    full(Path('logs'))
