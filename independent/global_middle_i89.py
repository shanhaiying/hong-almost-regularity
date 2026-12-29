"""Exact independent checks for the middle of trial 89. No project imports."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from collections import defaultdict
from sympy import symbols, Poly, cancel

if not __debug__:
    raise ArithmeticError("Run without optimization")


def sq(x, up=False):
    y = x * 10**8
    n = isqrt(y // 1)
    return F(n+int(up and n*n<y),10000)


def coverage():
    table = defaultdict(list)
    for d, s in product(range(3,8), (-1,1)):
        b = d+(s<0)
        if b < 4: continue
        for k in range(1 if d==3 else b):
            for chi in range(1,3 if k and d>=5 else 2):
                cuts = (2,) if chi==1 else {5:(2,4),6:(4,),7:()}[d]
                table[d,s,chi,0 if not k else 1+sum(k>=a for a in cuts)].append(k)
    assert len(table)==37 and sum(map(len,table.values()))==82
    return table


def finite(d,s,c,batch):
    a,b=d+(s>0),d+(s<0)
    D=a if c==1 else b
    i,h=d+1-D,D-1
    if d<=4:
        if d==3: target=(".34",".34",".008",40)
        elif s>0: target=(".25",".06",".0064",10)
        elif 0 in batch: target=(".46",".16",".002",140)
        else: target=(".34",".16",".0064",60)
    elif d>=7 or (d==6 and (i or c==2)):
        if c==1: target=(".60",".07",".046",0) if i else (".55",".03",".046",0)
        else: target=(F(1,2)+F(7,5*D) if i else ".675",".06",".42",0)
        target=(*target[:2],F(target[2])*h/D**3,0)
    else:
        target={(1,1,5):(".58",".100",".00235",0),
                (1,0,5):(".39",".041",".0022",0),(1,0,6):(".46",".039",".0012",0),
                (2,1,5):(".668",".077",F(".112")**2,0),(2,0,5):(".59",".045",".009",0)}[c,i,d]
    B,phi,V,m=map(F,target)
    I=int(0 in batch)
    if I:
        L=b+min(s/(g+s*F(".21")) for g in [b+1,2*b])
        U=b+max(F(s,g) for g in [b+1,2*b])
        H=L+1
        z0=F(b-i)
        e0=1/(8*b*H**2)
        kap=1+F(a,b*(a+1)**2)+e0/b
        cq=L*(1-2/H-a/H**2)
        eta=(1+F(s>0,b))**2/8
        K=(U+b-1)*(U+1)**2/2
        v=F(9*b,20)
        assert 3*(a+1)>2*F(a,b)*H
    else:
        def root(j,up):
            return (b-j+sq((b-j)**2+4*a*j,up))/2
        L=min(root(k+(s<0),False) for k in batch)
        U=max(root(k+(s>0),True) for k in batch)
        z0=min(L+k-(s<0)-max(k+s+int(k==b-1),F(a,4))/L for k in batch)
        C=(2+1/z0)/z0
        e0=C/(2*L**2)
        kap=1+1/(4*z0)+1/(2*L**2*z0**2)
        cp=min(L+2*k-(b+k)/L-e0 for k in batch)
        cq=min(L-2-(a+k)/L+2*a/L**2-e0 for k in batch)
        Rho=max(F(k+1,a+k+1) for k in batch)
        Fstar=1+(s>0)*C*(Rho+(1-Rho)/L)
        Hstar=min(L+max(0,b-k-2) for k in batch)
        theta=Fstar*max(1/(4*L*L),1/(2*Hstar**2))
        pi=min(F(k,a+k) if c==1 else F(a,a+k+1) for k in batch)
        assert cp>cq
    assert z0>=1 and cq>0 and U>L
    z=z0+(1-i)*(1-(c-1)/L)
    rn=(1-I)/(2*L**(2-c))
    X=sq(V)
    t=rn/z
    w=X-t
    assert w>0
    vr=D*(z*w)**2/(1+(i+(1-i)*(c-1)/L)/z+sq(D,True)*w)
    R=b-(c==1)
    N=2*d-3+4*i
    al=max(0,2*N+2-3*(L+1))
    om=c/(L+1)
    cost=[(c/vr,0),(L/(L-1),0),((R-1)/cq,2*om/cq)]
    for j in range(b-s if c==1 else 1):
        if c==1:
            g=min(z0+i+k+(j>k)-j-(b-s-j)/L-e0 for k in batch)
            denom=cq+max(0,g)**2/U
        else: denom=cp
        cost.append(((N*R-1+I-(R-1)*j)/denom,om*al/denom))
    if I:
        budget=[]
        for u in (0,b-1):
            rho=a+1+F(a*u,b)
            Delta=a*v*(2*u-v)/(K*rho)
            budget.append(((H+u)**2/(rho*eta),(H+u)**2*(kap*om-Delta)/eta))
    else: budget=[(pi/theta,kap*om/theta)]
    pairs=[(p-g,q+h0) for (p,q),(g,h0) in product(budget,cost)]
    assert min(A for A,B0 in pairs)>F(".01")
    T=max(B0/(A-F(".01")) for A,B0 in pairs)
    assert T>0 and min(A-B0/T for A,B0 in pairs)==F(".01")
    assert 1-2/(L+1)**2-T/D>0 and L*T/D>h*m*w*w
    if I:
        G=min(p-q/T for p,q in budget)
        assert K*T>max(2*v*b*(a+3)+a*v**2,(2*v+b)*(U+b)**2/G)
    # Test the minimum of the quadratic in zeta by evaluation at its vertex.
    zeta=(T*sq(h,True)*w+2*h*m*w*t)/(2*(L*T/D-h*m*w*w))
    gap=L*(1-2/(L+1))-T*((1-zeta**2)*L/D+2*h*t/D+sq(h,True)*zeta*w)-h*(B+m*(t+zeta*w)**2)
    assert gap>F(".006")
    W=U/D-1/(U+1)
    Z=max(B,W/2)
    room=phi-Z*(W-Z)/(h-1)
    assert room>0 and room**2>phi*V/h
    return gap


def positive(f):
    p,r=cancel(f).as_numer_denom()
    for e in (p,r):
        assert Poly(e,X).TC()>0 and min(Poly(e,X).all_coeffs())>=0,(f,e)


def tails():
    d=X+8
    for s,c in product((-1,1),(1,2)):
        a,b=d+int(s>0),d+int(s<0)
        D=a if c==1 else b
        i=1 if (s,c) in ((-1,1),(1,2)) else 0
        A=F("3.75") if c==2 else F("1.25")+F(".5")*i
        L=d+F(".48")*(s<0)
        z=d+(1-i)*(1-(c-1)/L)
        positive(z*z*(D-1)/D**3-F(6,7))
        positive(z*z-9*(D-1))
        gain=F(".675") if c==2 else F(".60" if i else ".55")
        positive(1-2/(L+1)-(D-1)*gain/L-(d/D+1/(6*d**(2-c))+1/(256*d))/(4*c))
        for k in ([1,2] if c==1 else [b-1]):
            pressure=F(1) if s<0 else F("1.08" if k==1 else "1.15")
            pi=k/(a+k) if c==1 else a/(a+k+1)
            positive(2*(1+int(k==1))*(d*pi-F("1.032")*4*c*c/(L+1))-A*pressure)
        if c==1:
            R=b-1
            positive(A*d*(d-3+F(".48")*i)+R*(d+F(".75")*i-F(".01")-(d+i)/(4*A))-(2*d-3+4*i)*R)
            K=(d+b)*(d+2)**2/2
            positive(1-a*b*b/K)
            positive(K*d/4-2*F(".45")*b*b*(a+3)-a*(F(".45")*b)**2)
            positive(5*K*d/4-F("1.9")*b*(d+1+b)**2)
    print("tail trace, score, k=0 support, final difference: PASS")


if __name__=="__main__":
    X=symbols("X")
    keys=coverage()
    gaps={key:finite(*key[:3],batch) for key,batch in keys.items()}
    print("tuples",sum(map(len,keys.values())),"groups",len(gaps),"score",F(".01"))
    print("trace minimum",min(gaps,key=gaps.get),min(gaps.values()))
    tails()
    for q in range(1,6):
        worst=max(sum((4*((i*q+j)//3)-2*(q-1)+t)**2 for i in range(3))
                  for j in range(q) for t in (-1,1))
        assert worst==[3,19,35,83,131][q-1]
    print("w=3 grid: PASS")
