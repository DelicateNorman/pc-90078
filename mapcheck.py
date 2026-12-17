from cross import *
def project(w):
    return xor(1<<(10*i+2*j+b) for i,b in product(range(31),range(2)) for j in range(5) if sum((w>>(10*i+2*t+b))&1 for t in range(5) if t!=j)%2)
for off in [0,310]:
    d=Path('data'+str(off)+'.txt').read_text().splitlines()
    vals=d[1+int(d[0]):]
    pol=solve(*((A,B) if not off else (B,A)))
    K=[];R=[]
    for q,r in enumerate(vals):
        s,t,*a=map(int,r.split())
        calc=project(sum(y<<(64*j) for j,y in enumerate(a)))
        diff=calc^sum(1<<coord(z) for z in tr(pol,*divmod(q,10)))
        K.append(s)
        R.append(s|(diff<<5)|((powers[-(q//10)%31] if off else 0)<<315))
    assert len(basis(K)[0])==len(basis(R)[0])==(5 if off else 0)
    print(off,len(vals),'both projected maps agree on the entire feasible exterior space')
