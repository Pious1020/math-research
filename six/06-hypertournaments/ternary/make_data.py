"""Expand compact search output into explicit one-point diagrams for checking."""
from module import omega,here,it
import json


def expand(c,x,y,u,v,t):
    outer=[w for w in range(6) if w not in (x,y)]
    inner=[w for w in range(6) if w not in (u,v)]
    def triple(i,j,k):
        if i//4==k//4:
            return omega(c,6,inner[i%4],inner[j%4],inner[k%4])
        if i//4==j//4:
            return omega(t,4,i%4,j%4)
        if j//4==k//4:
            return omega(t,4,j%4,k%4)
        return omega(c,6,outer[i//4],outer[j//4],outer[k//4])
    def pair(i,j,top,bot):
        if i//4==j//4:return omega(c,6,bot,inner[i%4],inner[j%4])
        return omega(c,6,top,outer[i//4],outer[j//4])
    def pack(fn,r):
        return hex(sum(fn(*T)<<j for j,T in enumerate(it.combinations(range(16),r))))
    return dict(code=c,n=16,base=pack(triple,3),a=pack(lambda i,j:pair(i,j,x,u),2),
                b=pack(lambda i,j:pair(i,j,y,v),2))


def main():
    with (here/'diagrams.txt').open('w') as output:
        for line in (here/'blowup.txt').read_text().splitlines():
            row=line.split()
            if len(row)>2:
                obj=expand(*map(int,row))
            else:
                obj=json.loads((here/'special'/f'{row[0]}.json').read_text())
            print(*(obj[k] for k in ('code','n','base','a','b')),file=output)


if __name__=='__main__':main()
