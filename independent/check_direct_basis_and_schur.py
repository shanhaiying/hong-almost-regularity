"""Audit standard Bernstein and central Schur evaluations independently.
Ordinary/short determinant data are supplied by the existing audit mode;
the transform is derived through rational substitution and the C4
values are compared to full exact matrix inverses."""
from pathlib import Path
import runpy
import sympy as S
root=Path(__file__).resolve().parents[1]
a=runpy.run_path(str(root/'checks/c2.py'))
x,t=S.symbols('x t')
counts=[0,0]
def check(P,large):
    if large:P=P.exquo(a['x']**min(i for i,j,k in P))
    n,m,k=P.degrees();assert k==0
    # (1+x)^n (1+t)^m P(x/(1+x),t/(1+t))
    q=S.Poly(sum(S.Rational(v.numerator,v.denominator)*x**i*t**j*(1+x)**(n-i)*(1+t)**(m-j)
                 for (i,j,k),v in P.items()),x,t)
    c=[q.coeff_monomial(x**i*t**j)for i in range(n+1)for j in range(m+1)]
    assert min(c)>=0
    assert all(q.coeff_monomial(x**i*t**j)>0 for i in ([n] if large else [0,n]) for j in (0,m))
    assert a['bernstein'](P,False)==(len(c),c.count(0)) if not large else True
    counts[0]+=len(c);counts[1]+=c.count(0)
def visit(label,P,F,sizes):
    check(F,len(label[0])==2)
def short(g,args,P,low,size):
    p,s,u,w,W,Y,d,J,ph,rt,v0,A=args
    Q,n=a['cancel'](P,W,W-s*u)
    check(a['reciprocal'](Q,A),False)
a['run'](visit,short)
assert counts==[987,72],counts
print('Bernstein expansion independently verified',counts,'(entries, zero entries).')
b=runpy.run_path(str(root/'checks/c4.py'))
n=0
for s in (-1,1):
    for k in (4,5,6):
        for j in (0,1) if s<0 else (0,):
            for tag,(diag,edges,w) in b['matrices'](s,k,j).items():
                h=k+1+s
                rho=w*b['Q'](2*h-1,2*h*(h-1))
                M=S.diag(*[S.Rational(v+(rho if i>=2 else 0))for i,v in enumerate(diag)])
                for i,l in edges:M[i,l]=M[l,i]=-1
                X=M.inv()
                z=X[2:,2:].trace()
                m=X[int(k==4),int(k==4)] if s>0 else 0
                phi=(rho*z)**2+w*w/(h*(k-2)+1)*((z/h)**2+m*m)
                assert phi==b['test'](k,diag,edges,w,s),(s,k,j,tag)
                n+=1
assert n==176
print('Direct central Schur values equal full inverse values on all 176 matrices.')
