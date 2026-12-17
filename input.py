"""Build PC-90078 and attest to the pinned matrix fingerprint."""
import hashlib,json,sys
from pathlib import Path

if not __debug__:
    raise RuntimeError('Enable Python assertions')
# Upper witnesses from the pinned QEC Challenge input (see README).
W = {'X': [3, 5, 25, 37, 42, 49, 54, 76, 83, 85, 88, 90, 95, 107, 112, 131, 134, 136, 141, 153, 165, 175, 180, 187, 192, 197, 201, 202, 214, 248, 257, 262, 267, 293, 328, 340, 350, 383, 410, 473, 512, 594, 603], 'Z': [5, 18, 24, 27, 36, 57, 62, 66, 71, 75, 80, 93, 96, 105, 123, 126, 135, 138, 141, 171, 186, 192, 216, 243, 247, 252, 261, 273, 277, 291, 300, 304, 306, 325, 353, 375, 397, 411, 463, 502, 548, 559, 578]}
def move(q,dx,dy):
    return (q//310)*310+10*((q//10+dx)%31)+(q+dy)%10
def dual(q):
    return (1-q//310)*310+10*((-(q//10))%31)+(-q)%10

def expand(A,B):
    return [sorted([move(r,a,b) for a,b in A]+[310+move(r,a,b) for a,b in B]) for r in range(310)]
def pack(row):
    return sum(1<<i for i in row)
def rank(M):
    piv={}
    for v in M:
        while v:
            k=v.bit_length()-1
            if k not in piv:piv[k]=v;break
            v^=piv[k]
    return len(piv)

def check(original=None):
    A=[(0,0),(5,8),(6,7),(15,7)]
    B=[(0,0),(14,8),(18,4),(20,6)]
    X=expand(A,B)
    Z=expand([(-a,-b) for a,b in B],[(-a,-b) for a,b in A])

    matrix_hash=hashlib.sha256(json.dumps([620,X,Z],separators=(',',':')).encode()).hexdigest()
    assert matrix_hash=='823b7a15fbefe10dcb295fb4d215a792f503f77d3bedc230fbe2746cf6e4157b'
    j={'checks':{'X':X,'Z':Z},'distance':{s:{'witness':W[s]} for s in 'XZ'}}
    if original:
        raw=Path(original).read_bytes()
        assert hashlib.sha256(raw).hexdigest()=='223692ff0e0ddcb9bf4249ec2047d7e4805791646788ba5d74a38010745604db'
        ref=json.loads(raw)
        assert ref['checks']==j['checks']
        assert all(ref['distance'][s]['witness']==W[s] for s in 'XZ')
    Path('case78.json').write_text(json.dumps(j)+'\n')
    print('Physical matrices match',matrix_hash)
    assert all(dual(dual(i))==i for i in range(620))
    assert all(sorted(map(dual,row))==Z[dual(r)%310] for r,row in enumerate(X))
    for a,b in [(1,0),(0,1)]:
        for rows in [X,Z]:
            assert all(sorted(move(q,a,b) for q in row)==rows[move(r,a,b)] for r,row in enumerate(rows))
    print('translations and involutory X/Z exchange verified')
    X,Z=[list(map(pack,m)) for m in (X,Z)]
    assert rank(X)==rank(Z)==303
    assert not any((x&z).bit_count()%2 for x in X for z in Z)
    for s,H,S in [('X',Z,X),('Z',X,Z)]:
        q=j['distance'][s]['witness']
        assert len(q)==len(set(q))==43 and min(q)>=0 and max(q)<620
        v=pack(q)
        assert not any((v&h).bit_count()%2 for h in H)
        assert rank(S+[v])==304
        print(s,'verified 43, rank 303 -> 304, zero syndrome')
    return X,Z
if __name__=='__main__':
    check(*sys.argv[1:])
