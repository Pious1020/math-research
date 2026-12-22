"""Search for the prefix and the exact finite sequence, plus two OEIS controls."""
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode
import json
import re
import sys
from mpmath import mp


def query(prefix):
    url = "https://oeis.org/search?" + urlencode({'q':prefix,'fmt':'json'})
    response = urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=20)
    rows = json.loads(response.read())
    print(url, [(r['number'],r['name']) for r in (rows or [])[:2]] or 'no matches',flush=True)
    return rows or []


if __name__=="__main__":
    root=Path(__file__).parent
    digits = re.search(r'\n(\d+) < 10\^120 C', (root/'certify.log').read_text())[1]
    sample = (root/'finite.log').read_text().splitlines()[2].split(",")
    if "--oeis" in sys.argv:
        assert any(x['number']==93601 for x in query(','.join("6257358072052700")))
        query(','.join(digits[:16]))
        query(','.join(sample[2:11]))
        assert any(x['number']==45 for x in query("2,3,5,8,13,21,34,55,89,144"))
    mp.dps = 120
    v = mp.mpf("0."+digits[:115])
    basis = [1,mp.pi,mp.euler,mp.exp(1),mp.exp(-mp.euler),mp.log(2),mp.zeta(3),mp.catalan]
    for label,seq in [('degree up to 10',[v**i for i in range(11)]),
                      ('C in usual basis',[v]+basis),('log C in usual basis',[mp.log(v)]+basis)]:
        print(label,mp.pslq(seq,tol=mp.mpf('1e-99'),maxcoeff=10**6,maxsteps=5000))
