"""Finite recognition tests. Absence of a match is not proof of novelty."""
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.parse import urlencode
import argparse,json,re
from mpmath import mp

mp.dps=104
def read_constants():
    log=Path(__file__).with_name('certify.log').read_text()
    values=re.findall(r"strict bounds: (-?\d+) < 10\^100 \* constant_[02] <", log)
    assert len(values)==2
    return [(mp.mpf(val)+mp.mpf('0.5'))/10**100 for val in values]


def oeis(digits):
    url='https://oeis.org/search?'+urlencode({'q':','.join(digits),'fmt':'json'})
    raw=urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=15).read()
    data=json.loads(raw)
    print('OEIS', digits, url, '->', 'null' if not data else [(r['number'],r['name']) for r in data[:2]])
    return data


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--oeis',action='store_true')
    args=ap.parse_args()
    values=read_constants()
    if args.oeis:
        control=oeis('6257358072052700')
        assert any(r['number']==93601 for r in control)
        for v in values:
            oeis(mp.nstr(abs(v),25)[2:18])
    basis=[mp.mpf(1),mp.pi,mp.log(2),mp.log(3),mp.sqrt(3),mp.sqrt(3)*mp.log(2),
           mp.sqrt(3)*mp.log(3),mp.euler,mp.catalan]
    for v in values:
        for name,test in [('algebraic degree <=8',[v**k for k in range(9)]),
                          ('pi times value with fixed basis',[mp.pi*v]+basis),
                          ('value with fixed basis',[v]+basis)]:
            result=mp.pslq(test,tol=mp.mpf('1e-85'),maxcoeff=1000000,maxsteps=5000)
            print(mp.nstr(v,20),name,'PSLQ result',result)
    print('Cross-test',mp.pslq([v*mp.pi for v in values]+basis,
                               tol=mp.mpf('1e-85'),maxcoeff=1000000,maxsteps=5000))
