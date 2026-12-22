from math import comb, factorial, ceil
def bound(m,s,g,c=1.25):
 t=m+2;k=t-s-g
 n=t-s
 P= g*comb(n//g,2)+(n%g)*(n//g)
 # choose g groups, composition, inner positions, labeling
 options=comb(m,g)*comb(n-1,g-1)*min((m*m/2)**k,comb(m*g,n))
 labels= (factorial(t)//factorial(t-k))*(g+s)*3**((g+s-2)/2)
 return options*labels*(1+s)*P*((c*2**(1-g))**P)/(m*comb(m,2))
def tot(m,c=1.25):
 out=sorted([(bound(m,s,g,c),s,g) for s in (0,1) for g in range(2,m+1-s)],reverse=True)
 return sum(x for x,g,s in out),out[:3]
if __name__=='__main__':
 for m in [36,40,42,44,46,48,50,52,56,64,72,80,96,112,128]:
  print(m,tot(m))
