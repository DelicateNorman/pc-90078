"""Corruption and count tests for the nine-site transcripts and supports."""
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
import io
import json
from nine import full
from replay import compare
from input import W,pack,rank
from cross import X,Z
from short import extra

def must_fail(fn):
    try:
        with redirect_stdout(io.StringIO()):
            fn()
    except (AssertionError, ValueError):
        return
    raise AssertionError("bad fixture accepted")


def witness(P):
    assert len(P)==len(set(P))==43 and min(P)>=0 and max(P)<620
    assert sum(i<310 for i in P)==9
    v=pack(P)
    assert all((x&v).bit_count()%2==0 for x in X) and rank(Z+[v])==304


def run():
    U=json.loads(Path("orbits.json").read_text())
    for w in U:witness(w)
    with TemporaryDirectory() as d:
        local=Path(d)
        for name in ('triple9.txt','columns9.txt'):
            (local/name).write_text((Path('logs')/name).read_text())
        for name in ('triple9.txt','columns9.txt'):
            f=local/name
            data=f.read_text()
            lines=data.splitlines()
            a,b=lines[-3:-1]
            bad=a.split()
            bad[-1]=bad[-2]
            for text in (data.split('DONE')[0],data.replace('6532492987200','6532492987199'),
                         data.replace(b,a), data.replace(a,' '.join(bad)),
                         data.replace(a+'\n','').replace('7200 7 ','7200 6 '),
                         data.replace(' 33 ',' 34 ',1)):
                assert text!=data
                f.write_text(text)
                must_fail(lambda:full(local))
                must_fail(lambda:compare(name,text,data))
            f.write_text(data)
        # Same wrong fibre bound in both files: equality of the lists is insufficient.
        for f in local.iterdir():
            text=f.read_text()
            f.write_text(text.replace("C 33 ","C 34 ").replace("H 33 ","H 34 "))
        must_fail(lambda:full(local))
    w=U[0]
    new=next(i for i in range(310,620) if i not in w)
    for p in (w[:-1],w[:-1]+[w[0]],w[:-1]+[new],W['Z'],extra):
        must_fail(lambda:witness(p))
    print("Rejected 12 single-file corruptions, matching false bounds, and five bad restricted witnesses.")


if __name__=='__main__':
    run()
