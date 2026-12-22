"""Export duals as independent certificates in the ordered graph format."""
from pathlib import Path
import json

base = Path(__file__).resolve().parent
def read(name):
    return json.loads((base / name).read_text())

D = read('graphs.json')
for t, (u,v,h) in read('graph_extra.json').items():
    D[t] = [u,v,h]
    dual = {'20':'29','23':'35','0':'1'}[t]
    D[dual] = [255-u,255-v,(1<<64)-1-h]
(base/'graphs.json').write_text(json.dumps(D,indent=1,sort_keys=True)+'\n')
