"""Run under Python 3.11, SymPy 1.13.1. Pass the V97 directory as the sole argument.
Reconstruct ordinary and short C2 inputs from the bounds stated in the paper, using no input from checks/ until comparison.
All arithmetic is over QQ. An endpoint means a polynomial family, not a sample.
"""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product, permutations
from math import comb,isqrt
import sys,runpy
from sympy.polys.rings import ring
from sympy import QQ,Rational
if not __debug__: raise RuntimeError("Enable assertions.")
R,X,T=ring("xi,t",QQ)
one=R.one
def c(v):return QQ.convert(Rational(str(v)))
def interval(a,b):return a+T*(b-a)
def ceil1000(f):
    k=isqrt(10**6*f.numerator//f.denominator)
    return QQ(k+(k*k!=10**6*f),1000)
# Lines 1204-07, 1422-24, 1472-74, 1583-85. None denotes the variable degree.
def data():
 for typ,sign,D,beta,phi,V in [
     ('a',1,None,'0.60','.07','.046'),('a',-1,None,'.55','.03','.046'),
     ('b',1,None,'1/2','.06','.42'),('b',-1,None,'.675','.06','.42'),
     ('a',1,5,'.58','.1','.00235'),('a',-1,6,'.39','.041','.0022'),
     ('a',-1,7,'.46','.039','.0012'),('b',1,5,'.668','.077','.012544'),
     ('b',-1,6,'.59','.045','.009')]:
  yield typ,sign,D,c(beta),c(phi),c(V)
def endpoints():
 for typ,s,D,beta,phi,V in data():
  big=D is None
  chi=c(1 if typ=='a' else '.53' if s<0 else '.478' if D==5 else '.5')
  families=['count']+(['extra'] if s<0 and big else [])+(['reflect'] if s==1 and typ=='a' else [])
  for family in families:
   m=3 if family=='extra' else 2
   n= D or (9 if m==3 else 6 if s==1 else 8 if typ=='a' else 7)
   u=(X if big else one)/n
   beta0=one*beta+(c('1.4')*u if typ=='b' and big and s==1 else 0)
   eta=1-u
   vratio=V*one if big else V*one/((1-c(1)/D)/D**2)
   def row(iota,W,w,Y,delta):
    h=W-s*u
    return (typ,s,D or 'large',family),(iota,s,u,w,W,Y,h*delta,beta0*W*h,phi,ceil1000(phi),vratio)
   if family=='reflect': # 1503-05: z endpoints, with a common sign parameter for w and delta
    W=interval(one*QQ(2,3),1+3*u/2)
    for z,l in product([one*QQ(2,3),W],[-1,1] if big else [0]):
     yield row(0,W,l*u,z*(W-u)-W,1+l*z)
    continue
   # 1476-89, 1507-55
   if not big:ws=[u*((D-1)%2)]
   elif s<0 and m==2:ws=[R.zero,u]
   else:ws=[-eta/3,(1+2*u)/3]
   low=u/c('.382') if s>0 else u
   def high(v):
    if m==3:return (1-3*v)/2
    if s==1 and typ=='a':return QQ(5,6)+v
    return (1+2*s*v)/(2-chi)
   W=interval(low,high(u)); h=W-s*u
   lo=(m-1)*W+(1-s)*u-1
   if s>0:
    cap=high(QQ(1,6) if big else QQ(1,D))
    if not big and cap>1:lo=W-cap
    A,B=(QQ(2,3),0) if typ=='a' else (0,chi)
    hi=A+B*(high(u)-u)-(1+A)*u/cap
   elif m==3:hi=(1+5*u)/2
   elif big and typ=='b':hi=chi*h+(1-T)*QQ(5,12)+c('2.06')*u
   else:hi=c('.6')*h
   ds=[-one,one] if big or s>0 else [(chi-QQ(1,2))*((D-1)%2)*W-1,chi*((D-1)%2)*W]
   for w,v,d in product(ws,[lo,hi],ds):yield row(1,W,w,W*v,d)
# Lines 1000-03, 1050-56, 1439-49. A = u psi H, B = u psi Sigma.
def polynomial(z,ordinary=True):
 iota,s,u,w,W,Y,d,J,phi,r,v0=z
 h=W-s*u;psi=W*h
 k=[(1-u+w)/2,u,(1-u-w)/2]
 a=[1-iota,iota,-1]
 q=[1,0,-1] if iota else [QQ(-1,2),1,QQ(-1,2)]
 g2=-s*u*Y
 g1=(u**2-g2-s*u*d)/2
 g=[g1,g2,u**2-g1-g2]
 def col(j,B):
  for i in range(3):
   jk=k[i]*k[j];lk=(k[i] if i==j else 0)-jk
   if B:yield psi*(r*lk+v0*u**3*jk/r)
   else:yield u*(psi*a[i]*a[j]-u**2*q[i]*q[j]/4+(g[i] if i==j else 0))+J*lk
 cols=[[list(col(j,B)) for B in [0,1]] for j in range(3)]
 # Multilinearity in columns weights each term by (1-number of Sigma columns).
 p=R.zero
 for flags in product([0,1],repeat=3):
  fac=1-sum(flags)
  if not fac:continue
  for i,j,k0 in permutations(range(3)):
   parity=1 if (j-i)%3==1 else -1
   p+=fac*parity*cols[0][flags[0]][i]*cols[1][flags[1]][j]*cols[2][flags[2]][k0]
 raw=(4*p).exquo(u**4)
 return raw.exquo(W if iota else h) if ordinary else raw
def coeffs(p,big):
 if big:p=p.exquo(X**min(i for i,j in p))
 n,m=p.degrees()
 # (1+X)^n (1+T)^m P(X/(1+X),T/(1+T))
 f=sum(v*X**i*T**j*(1+X)**(n-i)*(1+T)**(m-j) for (i,j),v in p.items())
 assert all(v>=0 for v in f.values())
 assert f.get((n,0),0)>0 and f.get((n,m),0)>0
 N=(n+1)*(m+1)
 return N,N-len(f),n,m
def tokey(z):
 def val(a):
  if hasattr(a,'items'):
   return tuple(sorted(((i,j),str(v)) for (i,j,*r),v in a.items() if v and not any(r)))
  return (((0,0),str(a)),) if a else ()
 return tuple(val(a) for a in z)
A=Counter();rows=defaultdict(Counter)
for group,z in endpoints():
 A[tokey(z)]+=1
 N,Z,n,m=coeffs(polynomial(z),group[2]=='large')
 r=rows[group];r.update(dict(tests=1,entries=N,zeros=Z))
 r['degX']=max(r['degX'],n);r['degT']=max(r['degT'],m)
for key,z in rows.items():print(*key,dict(z))
print('ordinary',sum(A.values()),'distinct inputs',len(A),'entries',sum(a['entries'] for a in rows.values()),'zeros',sum(a['zeros'] for a in rows.values()))

# Short cases, lines 1211-19 and 1609-71; T represents W before the reciprocal substitution.
def short_rows():
 for D,r0,r1,c0,level,Vmax,base,slope,ph in [
     (3,'1/8','5/24',None,'both','.008','.34',40,'.34'),
     (4,'.10',None,'.90','lower','.0064','.34',60,'.16'),
     (4,'.10',None,'.90','upper','.002','.46',140,'.16'),
     (4,'.17',None,'.83','upper','.0064','.34',60,'.16'),
     (5,'1/9','1/3',None,'both','.0064','.25',10,'.06')]:
  u=one/D;s=-1 if D==5 else 1
  h=T-s*u;phi=c(ph);V=c(Vmax)*X;J=(c(base)+slope*V)*T*h
  eps0=(1+c(r0))/(D+2*s)
  eps1=(4-c(r0))/12 if D==3 else c('.382') if D==4 else 1
  A=D*interval(eps0*one,eps1*one)
  def maker(Y,d):
   return D, (int(D>3),s,u,((D-1)%2)*u,T,Y,d,J,phi,ceil1000(phi),V/(QQ(D-1,D**3))),A
  if D==3:
   for r in [c(r0),c(r1)]:
    yield maker((1-r)*T*h-T,h-(3*r*T*h+T)/3)
  elif D==4:
   Y=T*h-3*T/4 if level=='lower' else c(c0)*T*h+h-T
   for d in [Y+T-2*h,c(c0)*T*h]:yield maker(Y,d)
  else:
   for r,p,side in [(c(r1),QQ(3,16),1),(c(r0),QQ(1,2),-1)]:
    yield maker((1-r)*T*h-T+p*h,side*h/2)
short=Counter();shorttotals=Counter()
for D,z,A0 in short_rows():
 short[tokey((*z,A0))]+=1
 F=polynomial(z,False)
 factors=[]
 for factor in [z[4],z[4]-z[1]*z[2]]:
  removed=0
  while not F.rem(factor): F=F.exquo(factor);removed+=1
  factors.append(removed)
 print("short case",D,"cancel powers W,h_0",factors)
 deg=F.degrees()[1]
 G=sum(v*X**i*A0**(deg-j) for (i,j),v in F.items())
 N,Z,n,m=coeffs(G,False)
 assert Z==0
 shorttotals[D]+=N
print('short by D',shorttotals,'total',sum(shorttotals.values()),'zeros 0')
# Only here import the authors' generator as the comparison target.
src=Path(sys.argv[1])/'checks/c2.py'
ref=runpy.run_path(str(src))
B=Counter(tokey(z) for tag,z in ref['full_count_endpoints']())
print('missing / extra',sum((A-B).values()),sum((B-A).values()))
if A!=B:
 for C in [A-B,B-A]:print(str(next(iter(C),None))[:650])
assert A==B
print('Endpoint multiset and signs verified.')
shortref=Counter()
for name,p,s,u,w,W,Y,ds,J,phi,r,v,A0 in ref['short_drop']():
 for d in ds:shortref[tokey((p,s,u,w,W,Y,d,J,phi,r,v,A0))]+=1
print('short missing / extra',sum((short-shortref).values()),sum((shortref-short).values()))
assert shortref==short
print('All 84 input tuples and Bernstein signs verified.')


