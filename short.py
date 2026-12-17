"""A short basis in each sector. No use of the long exclusion searches."""
from itertools import product
from pathlib import Path
import json
from input import W, pack, rank, move, dual
from cross import X, Z, basis

extra = [10,43,54,74,122,170,173,214,263,319,321,328,340,342,353,364,
         375,377,386,400,411,422,447,468,471,478,480,490,493,501,503,524,
         525,527,536,547,549,551,573,583,585,594,595,606,616,619]


def orbit(w):
    return [pack(move(q,i,j) for q in w) for i,j in product(range(31),range(10))]


def direct(vs):
    for v in vs:
        assert all((v&x).bit_count()%2==0 for x in X)
        assert rank(Z+[v])==304


def both(cols, target):
    assert rank(cols)==len(basis(cols)[0])==target


def check():
    U=json.loads(Path('orbits.json').read_text())
    L=[x for w in U for x in orbit(w)]
    D=orbit(W['Z'])
    C=orbit([dual(q) for q in W['X']])
    assert set(C)<=set(L)
    both(L,310)
    both(L+Z,310)
    both(C+Z,310)
    both(D,310)
    both(C+D,316)
    both(L+D,316)
    both(L+D+Z,316)
    assert all((x>>310).bit_count()%2==0 for x in L+D+Z)
    print('Nine-left words: span 310, logical rank 7.')
    print('Both challenge orbits: span 316, logical rank 13, even right.')
    assert len(extra)==len(set(extra))==46 and min(extra)>=0 and max(extra)<620
    assert sum(i>=310 for i in extra)==37
    E=orbit(extra)
    direct([pack(extra)])
    both(D+E,317)
    both(Z+E,310)
    direct(C+D+E)
    # Select a basis consisting of 13 words from C and D, and one extra.
    B=[]
    for v in C+D+E:
        if rank(Z+B+[v])>303+len(B):B.append(v)
        if len(B)==14:break
    assert [w.bit_count() for w in B]==[43]*13+[46]
    F=[pack(dual(i) for i in range(620) if w>>i&1) for w in B]
    assert all((w&z).bit_count()%2==0 for w in F for z in Z)
    both(Z+B,317)
    both(X+F,317)
    M=[sum(((f&w).bit_count()%2)<<j for j,f in enumerate(F)) for w in B]
    both(M,14)
    print('Z challenge + extra orbits: span 317.')
    print('Bases in X and Z: 13 x 43, 1 x 46. Overlap rank 14.')
    print('Overlap row masks:', ' '.join(map(str,M)))


if __name__=='__main__':
    check()
