"""Independent counts for all anchored largest-gap supports, incl. GF(32) test."""
from poly import powers
from math import comb
from pathlib import Path

def count(k):
    if k==0:return 1,1
    if k==1:return 1,0
    label=[powers[-t%31] for t in range(310)]
    all0=eligible=0
    for g in range((310+k-1)//k,312-k):
        # The origin is occupied; after k-1 further choices end at 310-g.
        n=310-g
        dp=[[0]*32 for _ in range(n+1)]
        dp[0][1]=1
        for j in range(1,k):
            window=[0]*32
            nxt=[[0]*32 for _ in range(n+1)]
            for t in range(1,n+1):
                prior=dp[t-1]
                if t>g:
                    expired=dp[t-1-g]
                    for i,y in enumerate(prior):window[i]+=y-expired[i]
                else:
                    for i,y in enumerate(prior):window[i]+=y
                if t<j or t>j*g or t>n-(k-1-j) or n-t>(k-1-j)*g:continue
                z=label[t]
                nxt[t]=[window[z^i] for i in range(32)]
            dp=nxt
        all0+=sum(dp[n])
        eligible+=dp[n][0]
    closed=sum((-1)**j*comb(k-1,j)*comb(310-g-j*g-1,k-2)
           for g in range(1,310) for j in range(k) if 310-g-j*g>=k-1)
    assert all0==closed
    return all0,eligible

def validate(rows,expected,off):
    records={}
    for line in rows:
        pairs=[x.split('=') for x in line.split()]
        d=dict(pairs)
        assert len(pairs)==len(d)
        assert set(d)=={'k','sets','consistent','tested','trivial','logical','best','time'}
        k=int(d['k'])
        assert k in expected and k not in records
        total,consistent=expected[k]
        assert int(d['sets'])==total
        assert int(d['consistent'])==(total if off==0 else consistent)
        assert int(d['best'])==10000 and int(d['logical'])==0
        assert 0<=int(d['trivial'])<=int(d['tested'])<=int(d['consistent'])
        records[k]=d
    assert set(records)==set(expected)
    return records
def audit(folder=Path('logs')):
    want={k:count(k) for k in range(9)}
    for k,t in want.items():print(k,*t,flush=True)
    for off in [0,310]:
        rows=[]
        for name in ['small','k7-','k8-']:
            rows.extend((folder/(name+str(off)+'.log')).read_text().splitlines())
        validate(rows,want,off)
        for damaged in ([],rows[:-1],rows[:1]+rows,rows[:-1]+[rows[-1].replace('consistent=','consistent=7')],rows[:-1]+[rows[-1].replace('logical=0','logical=1')]):
            try:validate(damaged,want,off)
            except (ValueError,AssertionError):continue
            raise RuntimeError('accepted bad record')
        print(off,'structural audit ok incl. 5 bad-record controls')

if __name__=='__main__':
    audit()
