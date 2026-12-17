import json,subprocess,tempfile
from pathlib import Path
from input import dual
J=json.load(open('case78.json'))
for name in ['fast']:
 src=Path(name+'.cpp').read_text()
 probe='''
 Record z;
 Piece x{};
 for(int i=0;i<low;i++){
    int t;cin>>t;assert(t>=0&&t<310&&cin);
    z.a[i]=t;x=x^outp[t];
 }
 z.test(low,x);
 assert(z.logical==(cut==43?1:0));
 return 0;
'''
 src=src[:src.index(' for(int k=low;')]+probe+'}\n'
 with tempfile.TemporaryDirectory() as d:
    exe=d+'/probe'
    subprocess.run(['g++','-std=c++20','-O2','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=src,text=True,check=True)
    for name,side in [('Z',0),('X',310)]:
        q=J['distance'][name]['witness']
        if name=='X':q=list(map(dual,q))
        ext=[t for t in range(310) if 310-side+10*(t%31)+t%10 in q]
        data=Path('data'+str(side)+'.txt').read_text()+' '.join(map(str,ext))+'\n'
        for w in (42,43):
            txt=subprocess.check_output([exe,str(side),str(w),str(len(ext)),str(len(ext))],input=data,text=True)
            if w==42:assert not txt
            else:assert sorted(map(int,txt.split(':')[1].split()))==sorted(q)
            print(name,len(ext),w,'verified',txt.strip() or 'no hit')
