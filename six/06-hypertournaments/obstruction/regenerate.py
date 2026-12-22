"""Regenerate the template list using the broader search."""
from sparse import per_type
from pathlib import Path
import json
out = per_type()
rows = [[t,*v[min(v,key=len)]] for t,v in out.items() if v]
(Path(__file__).parent/'templates.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
