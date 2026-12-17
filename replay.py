"""Replay one proof or the independent checks of the PC-90078 support restriction."""
import argparse
import json
import os
import subprocess as sp
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import cross
import gap
import nine

if not __debug__:
    raise RuntimeError("Python assertions must be enabled")

REF=Path('logs')
DIGEST={
 'data0.txt':'e0d9e22d5b8031d880a75dab831f0aeca092be39f85858c228317995d3b02a35',
 'data310.txt':'0102a8b7f908e9bdc2611769600aab10301db1c51821b4d483ad0804d4c351b0',
 'poly0.dat':'34071532b09cd9233c9b888647dd42c17ee030f378305935dd256459ddc796e9',
 'poly310.dat':'75ebe56e46b5a71057fb22ae247a17f221d7230b11a004a56711d47d56fe23c0',
}

def prepare(case):
    for part in ('input','proj','poly','field','mapcheck'):
        sp.run([sys.executable,'-B',part+'.py']+([case] if case and part=='input' else []),check=True)
    for f,h in DIGEST.items():
        assert sha256(Path(f).read_bytes()).hexdigest()==h

def compare(name,actual,reference):
    def canonical(txt):
        lines=txt.splitlines()
        if name in ('small','fast'):
            assert lines and all(l.startswith('k=') and l.count(' time=')==1 for l in lines)
            return [l.split(' time=')[0] for l in lines]
        assert lines and lines[-1].startswith('DONE ')
        return [lines[-1].rsplit(' ',1)[0]]+sorted(lines[:-1])
    assert canonical(actual)==canonical(reference),name

def execute(name,side,args,filename):
    src=Path((f'poly{side}.dat' if name in ('ballot','triple') else f'data{side}.txt'))
    b=src.read_bytes()
    assert sha256(b).hexdigest()==DIGEST[src.name]
    with TemporaryDirectory() as d:
        exe=str(Path(d).resolve()/'search')
        sp.run(['g++','-O3','-std=c++20','-march=native','-fopenmp','-Wall',
                '-Wextra',name+'.cpp','-o',exe],check=True)
        print('Running',name,side,args,flush=True)
        result=sp.run([exe,*map(str,args)],input=b,stdout=sp.PIPE)
        if result.returncode:
            print(result.stdout.decode()[-2000:])
            result.check_returncode()
        compare(name,result.stdout.decode(),(REF/filename).read_text())
        print(filename,'matched apart from timing and output order',flush=True)

def through8():
    gap.audit()
    for side in (0,310):
        for k in range(1,9):cross.run(k,side)
    print('Archive and final completions verified for both sides through eight.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('audit','gap','ballot','nine','all'))
    parser.add_argument('--case',help='optional pinned upstream JSON, distinct from generated case78.json')
    parser.add_argument('--side',type=int,choices=(0,310),help='free half for gap/ballot replays only')
    a=parser.parse_args()
    if a.side is not None and a.mode not in ('gap','ballot'):parser.error('side applies only to gap/ballot')
    os.environ.setdefault('OMP_NUM_THREADS','1')
    prepare(a.case)
    through8()
    if a.mode in ('audit','all'):
        sp.run([sys.executable,'-B','control.py'],check=True)
    if a.mode in ('all','gap','ballot'):
        for side in [a.side] if a.side is not None else (0,310):
            if a.mode in ('all','gap'):
                execute('small',side,[side,43,0,6],f'small{side}.log')
                execute('small',side,[side,43,7,7],f'k7-{side}.log')
                execute('fast',side,[side,43,8,8],f'k8-{side}.log')
            if a.mode in ('all','ballot'):
                for k in range(4,9):
                    execute('ballot',side,[k,43],f'bal{k}-{side}.txt')
    if a.mode in ('nine','all'):
        execute('triple',310,[9,43],'triple9.txt')
        execute('columns',310,[9],'columns9.txt')
    if a.mode in ('all','nine','audit'):
        out=nine.full(REF)
        assert out==json.loads(Path('orbits.json').read_text())
        import short
        short.check()
        if a.mode in ('all','audit'):
            import reject
            reject.run()
    if a.mode=='audit':print('No exclusion inferred from audit alone. Full replay: see README.')
    else:print('Requested replay completed:',a.mode,'free half',a.side)
if __name__=='__main__':main()
