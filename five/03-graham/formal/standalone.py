"""Make a self-contained Mathlib file with a smaller (2^21) kernel certificate."""
from pathlib import Path
import re, struct
base=Path(__file__).resolve().parent
def inline_block(m):
    file,start,n=m.groups()
    start,n=int(start),int(n)
    raw=(base/file).read_bytes()
    ns=struct.unpack_from(f'<{1<<n}Q',raw,start*8)
    v=sum(x<<(43*i) for i,x in enumerate(ns))
    return hex(v)
def main():
    imports,parts=[],[]
    for mod in ('GrahamDefs','Normalize','Forbidden','Residues','Pairs','Ticket','Criterion',
                *(f'Short{i}' for i in range(7)), 'Middle','Covered','Graham'):
        lines=[]
        for line in (base/f'{mod}.lean').read_text().splitlines():
            if line.startswith('import '):
                if (line.startswith('import Mathlib') or line=='import Lean') and line not in imports:
                    imports.append(line)
            elif mod=='Ticket' and line=='    exact Nat.dvd_refl _': pass  # Mathlib closes this reflexive goal during rw
            elif line.startswith('#print') and mod!='Graham': pass
            elif mod=='Covered' and line.startswith('  (merge'):pass
            elif mod=='Covered' and line.startswith('theorem tall'):
                lines.append('theorem tall : Range 680 2097152 := merge Short6.covers Middle.covers')
            else:
                line=re.sub(r'proposeBlock "([^"]+)" at (\d+) depth (\d+)',inline_block,line)
                lines.append(line.replace('2220000000000','2097152').replace('entire finite range','range through 2^21'))
        parts.append('\n'.join(lines).strip())
    out=base.parent.parent/'lean'/'GrahamFinite.lean'
    out.write_text('\n'.join(imports)+'\n\n'+'\n\n'.join(parts)+'\n')
    print(out,out.stat().st_size)
if __name__=='__main__':main()
