"""Emit the proof for 2113536! in 129 independently kernel-checked subproducts."""
from pathlib import Path
here = Path(__file__).resolve().parent
start = """import Numbers
namespace PrimeWindows
set_option maxHeartbeats 0
set_option maxRecDepth 2000
"""
def tree(items, join):
    if len(items)==1:
        return items[0]
    m=1<<((len(items)-1).bit_length()-1)
    return join(tree(items[:m],join),tree(items[m:],join))

def main():
    lines=[start]
    for i in range(129):
        s=i<<14
        lines += [f'def block{i} : Nat := proposeFactor 14 from {s}',
                  f'theorem dvd{i} : divs {s} 16384 block{i} := fac_ticket 14 {s} _ (by decide +kernel)']
    expr=tree([f'block{i}' for i in range(129)],lambda x,y:f'({x} * {y})')
    proof=tree([f'dvd{i}' for i in range(129)],lambda x,y:f'(divs_combine {x} {y})')
    lines += ['def common : Nat := proposeTotal',
              'theorem common_gt : 1 < common := by decide +kernel',
              'theorem common_dvd : divs 0 2113536 common := by',
              f'  have h : {expr} = common := by decide +kernel',
              '  rw [← h]',
              f'  exact {proof}',
              'end PrimeWindows',
              '#print axioms PrimeWindows.common_dvd']
    (here/'Factorial.lean').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':main()
