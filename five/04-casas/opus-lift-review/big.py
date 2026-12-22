import sys, json
from fractions import Fraction
sys.path.insert(0, '.')
import indep as I
w, polys = I.build('211134567')
n = max(w) - 1
F = [I.forms(f, Fraction(1, 4))[0] for f in polys]
f0 = [x[0] for x in F]; f1 = [x[1] for x in F]
store = {'f0': [[[list(e), c] for e, c in f.items()] for f in f0],
         'f1': [[[list(e), c] for e, c in f.items()] for f in f1]}
json.dump(store, open('big_forms.json', 'w'))
rv = ','.join(f'x{i}' for i in range(2, n + 2))
src = 'LIB "primdec.lib";\n' + f'ring R=11,({rv}),dp;\n'
src += 'ideal I=' + ','.join(I.sing_poly(f) for f in f0) + ';\n'
src += 'ideal J=std(I);print("vdim "+string(vdim(J)));\n'
src += 'list L=minAssGTZ(I);print("nprimes "+string(size(L)));\n'
src += 'int k; for(k=1;k<=size(L);k++){ideal P=std(L[k]);print("prime "+string(k)+" vdim "+string(vdim(P)));print(P);kill P;}\n'
src += f'ring S=11,({rv}),lp;\nlist L=imap(R,L);int k;\n'
src += 'for(k=1;k<=size(L);k++){ideal P=std(L[k]);print("lexprime "+string(k));print(P);kill P;}\n'
print('\n'.join(I.run(src)))
