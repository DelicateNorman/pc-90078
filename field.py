"""Direct field construction of the two single-half kernels."""
from checkproj import rank,rows,H,S,A,B
from itertools import product
from collections import Counter
P=61 # z^5+z^4+z^3+z^2+1
def times_z(a):
    t=a<<1
    return t^P if t&32 else t
power=[1]
for k in range(31):power.append(times_z(power[-1]))
assert sorted(power[:-1])==list(range(1,32)) and power[-1]==1
def eval0(T):
    v=0
    for i,j in T:v^=power[i]
    return v
assert eval0(A)==eval0(B)==0

def trace_bit(b,i):return (b&power[i]).bit_count()%2
def build(b,c,p):
    return sum((c^trace_bit(b,i))<<(10*i+j) for i in range(31) for j in range(p,10,2))
C=[[build(b,c,p) for b in (0,1,2,4,8,16) for c in ([1] if not b else [0])] for p in [0,1]]
KB=C[0]+C[1]
KA=[a^b for a,b in zip(*C)]+[C[1][0]]
def span0(rows0):
    N=[0]
    for v in rows0:N.extend([x^v for x in N])
    return N
LA=KA
LB=[v<<310 for v in KB]
for k,D in enumerate([LA,LB]):
    assert rank(D)==len(D) and rank([x>>310 if k else x&((1<<310)-1) for x in H])==310-len(D)
    assert not any((x&z).bit_count()%2 for x in D for z in H)
    print(k,'dimension',len(D),'nontrivial quotient',rank(S+D)-303,'weights',sorted(Counter(w.bit_count() for w in span0(D)).items()))
triv=[(a^b)<<310 for a,b in list(zip(*C))[1:]]
assert rank(triv)==5 and rank(S+triv)==303
assert rank(S+LA+LB)==317
print('Verified direct sum, dimension 14.')
