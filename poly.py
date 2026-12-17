"""Construct inverses on the 248-dimensional even-per-fibre summand."""
from itertools import product
from pathlib import Path
A=((0,0),(5,8),(6,7),(15,7))
B=((0,0),(14,8),(18,4),(20,6))
def mul(T,w,power=1):
    s=set()
    for i,j in w:
        for a,b in T:s.symmetric_difference_update({((i-power*a)%31,(j-power*b)%10)})
    return s
def tr(w,i,j):return {((i+x)%31,(j+y)%10) for x,y in w}
def solve(F,D):
    w=mul(D,{(0,2*j) for j in range(1,5)})
    x=w
    for k in range(21):
        if k!=1:x=mul(F,x,1<<k)
    assert mul(F,x)==w
    return x
def encode(x):
    data=[sum(1<<(2*i+j) for i in range(31) for j in (0,1) if (i,j+2*l) in x) for l in range(5)]
    assert data[0]^data[1]^data[2]^data[3]==data[4]
    return data[:4]
powers=[1]
for j in range(31):
    k=powers[-1]<<1
    powers.append(k^61 if k&32 else k)
assert len(set(powers))==31 and powers[-1]==1
assert all(not (powers[a]^powers[b]^powers[c]^powers[d]) for a,b,c,d in [(0,5,6,15),(0,14,18,20)])
def site(t):return (13*t%31,3*t%10)
def coord(q):return q[0]*10+q[1]
def generate():
    for n,F,D in [(0,A,B),(310,B,A)]:
        x=solve(F,D)
        with open('poly'+str(n)+'.dat','w') as f:
            for t in range(310):
                i,j=site(t)
                z=tr(x,i,j)
                assert mul(F,z)==mul(D,tr({(0,2*l) for l in range(1,5)},i,j))
                label=0 if n==0 else powers[-i%31]
                print(label,*encode(z),file=f)
        print(n,'inverse weight',len(x))
    assert len({site(t) for t in range(310)})==310
    for m in range(16):
        a,b,c,d=[m>>j&1 for j in range(4)]
        one_two=(a|b)^(c|d)^((a^b)&(c^d))
        w=m.bit_count()+m.bit_count()%2
        assert (a|b|c|d)+one_two==min(w,5-w)
if __name__=='__main__':generate()
