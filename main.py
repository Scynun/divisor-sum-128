from math import gcd,isqrt,prod
from os import environ,listdir,makedirs
P=(2,3,5,7,11,13,17,19,23,29,31,37)
def prime(n):
 d=n-1;s=(d&-d).bit_length()-1;d>>=s
 for a in P:
  x=pow(a,d,n)
  if x in(1,n-1):continue
  for _ in range(s-1):
   x=x*x%n
   if x==n-1:break
  else:return False
 return True
def rho(n):
 c=1
 while True:
  y=2;r=1;q=1;g=1
  while g==1:
   x=y
   for _ in range(r):y=(y*y+c)%n
   k=0
   while k<r and g==1:
    ys=y
    for _ in range(min(64,r-k)):
     y=(y*y+c)%n;q=q*(x-y)%n
    g=gcd(q,n);k+=64
   r*=2
  if g==n:
   g=1
   while g==1:
    ys=(ys*ys+c)%n;g=gcd(x-ys,n)
  if g<n:return g
  c+=1
def fac(n,d):
 for p in P:
  if p*p>n:break
  while n%p==0:
   d[p]=d.get(p,0)+1;n//=p
 if n==1:return
 if n<1369:d[n]=d.get(n,0)+1;return
 r=isqrt(n)
 if r*r==n:
  e={};fac(r,e)
  for p,k in e.items():d[p]=d.get(p,0)+2*k
 elif prime(n):d[n]=d.get(n,0)+1
 else:
  g=rho(n);fac(g,d);fac(n//g,d)
def sigma(n):
 d={};fac(n,d)
 return prod((p**(e+1)-1)//(p-1) for p,e in d.items())
s=environ.get('MAKEFUN_INPUT_DIR','/input');t=environ.get('MAKEFUN_OUTPUT_DIR','/output')
f=next(f for f in listdir(s)if f.endswith('.in'))
a=list(map(int,open(f'{s}/{f}').read().split()))
xs=a[1:a[0]+1];c={x:sigma(x) for x in set(xs)}
makedirs(t,exist_ok=True)
open(f'{t}/{f[:-3]}.out','w').write('\n'.join(map(str,map(c.get,xs)))+'\n')
