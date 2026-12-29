"""Independent rational audit of the 30 cubic minorants, no project imports.

The shift correction uses adjugate of a diagonal plus rank-one matrix.
The pole checks use the unscaled residues, not the coefficient sign test.
"""
from collections import Counter
from sympy import QQ, Rational, Matrix, diag, symbols, cancel
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError("Run without -O")

P, x, t = ring('x,t', QQ)
one, zero = P.one, P.zero


def q(a):
    return QQ.convert(Rational(a))


def poles():
    a,d = symbols("a d")
    l1 = Matrix([1,0,-1])
    l0 = Matrix([-1,2,-1])/2
    def T(r,k,v):
        return diag((1-r+k)/2,r,(1-r-k)/2)-v*v.T/4
    def same(A):
        assert all(cancel(f)==0 for f in A)
    same(T(0,d,l1).adjugate()+diag(0,d*d/4,0))
    assert cancel(T(-a,0,l1).det()+a*a*(1+a)/4)==0
    same(T(1,0,l0).adjugate()+l1*l1.T/16)
    assert cancel(16*T(a,d,l0).det()+a*(1-a)-(4*a-1)*((1-a)**2-d*d))==0
    print("T: four symbolic determinant/adjugate identities exact")


def rows(uniform):
    # sign, u, w, W0, W1, theta*y or z, delta, beta, shift, v, correction
    for family,sign,N,chi,beta,shift,v in (
        ("a",1,6,q(1),q(".6"),q(".265"),q(".046")),
        ("b",1,6,q(".5"),q(".50")+q("7/30")*x,q(".245"),q(".42")),
        ("a",-1,8,q(1),q(".55"),q(".174"),q(".046")),
        ("b",-1,7,q(".53"),q(".675"),q(".245"),q(".42")),
    ):
        for m in ([2,3] if sign<0 else [2]):
            u=x/(9 if m==3 else N)
            w=zero if (sign,m)==(-1,2) else (u-1)/3
            lo=u/q(".382") if sign==1 else u
            hi=(1+sign*m*u)/(m-chi)
            if m==3: hi=(1-3*u)/2
            if (sign,family)==(1,"a"): hi=u+q("5/6")
            W=lo+t*(hi-lo)
            h=W-sign*u
            if sign==1:
                above=(2-5*u)/3 if family=="a" else (8-23*u)/24
            elif m==3: above=(1+5*u)/2
            elif family=="a": above=q(".6")*h
            elif uniform: above=chi*h+q("5/12")*(1-t)+q("2.06")*u
            else: above=chi*h+q(".59")*(1-t)+q("2.058")*u*t
            for j,y in enumerate([(m-1)*W+(1-sign)*u-1,above]):
                yield f"large_{family}{sign:+}_{m}_{j}",sign,u,w,W,y,(1-2*j)*one,beta+zero,shift,v,-w

    for family,sign,N,chi,beta,shift,V in (
        ("a",1,5,"1",".58",".317",".00235"),
        ("a",-1,6,"1",".39",".203",".0022"), ("a",-1,7,"1",".46",".198",".0012"),
        ("b",1,5,".478",".668",".278",".012544"),("b",-1,6,".53",".59",".213",".009"),
    ):
        u=one/N
        w=zero if N%2 else u
        chi=q(chi)
        lo=u/q(".382") if sign>0 else u
        hi=(1+sign*2*u)/(2-chi)
        if sign>0 and family=="a": hi=u+q("5/6")
        W=lo+(hi-lo)*t
        below=W+(1-sign)*u-(q("31/30") if (family,sign,N)==("a",1,5) else 1)
        Z=q("2/3")*one if family=="a" else chi*hi
        above=Z-(u*(1+Z)).exquo(hi) if sign>0 else (W+u)*q(".6")
        for j,y in enumerate([below,above]):
            d=(1-2*j)*one if sign>0 else int(N%2==0)*(chi-q(".5"))*W-1
            v=q(V)*QQ(N**3,N-1)
            yield f"small_{family}{sign:+}_{N}_{j}",sign,u,w,W,y,d,q(beta)+zero,q(shift),v,w if sign>0 else zero
    for N in (5,6):
        u=(x if N==6 else one)/N
        w=zero if N==5 else u
        chi=q(1)
        lo=one*q("2/3")
        W=lo+t*(1+3*u/2-lo)
        beta=q(".58" if N==5 else ".60")
        shift=q({5:".317",6:".265"}[N])
        v=q(".046") if N==6 else q(".00235")*QQ(N**3,N-1)
        for j,z in enumerate([one*q("2/3"),chi*W]):
            yield f"zero_{N}_{j}",1,u,w,W,z,1+int(N!=5)*z,beta+zero,shift,v,zero


def endpoint_test(F,strip,bernstein=False):
    assert F
    for f in strip:
        if f.degree(x)==0: continue
        while True:
            quotient,remainder=F.div(f)
            if remainder: break
            F=quotient
    assert F.degree(t)==0
    F=F.exquo(x**min(a for a,b in F))
    n=F.degree(x)
    co=[F.get((i,0),0) for i in range(n+1)]
    # Direct change of basis for each monomial.
    if bernstein:
        from math import comb
        values=[sum(comb(n-i,j-i)*co[i] for i in range(j+1)) for j in range(n+1)]
    else:
        values=[sum((1+j-i)*co[i] for i in range(j+1)) for j in range(n)]+[sum(co)]
    assert min(values)>=0 and values[-1]>0
    return len(values)


def audit(uniform,label,s,u,w,W,Y,d,beta,r,v,aw):
    i=not label.startswith("zero")
    h=W-s*u
    psi=W*h
    K=[(1-u+w)/2,u,(1-u-w)/2]
    a,b,c=K
    # Diagonal and three pair entries of u*psi*H, using row sums.
    G2=-s*u*u*(W*Y if i else h*Y-W)
    G1=(u**3-G2-s*u*u*h*d)/2
    G3=u**3-G1-G2
    h12=-psi*beta*a*b+(zero if i else u**3/8)
    h23=-psi*beta*b*c+(-u*psi if i else u**3/8)
    h13=-psi*beta*a*c+(u**3/4 if i else -u*psi-u**3/16)
    h11,h22,h33=G1-h12-h13,G2-h12-h23,G3-h13-h23
    det=h11*h22*h33+2*h12*h13*h23-h12**2*h33-h13**2*h22-h23**2*h11
    # Sigma'=psi*(r diag(K)+(tau-r) K K^T), tau*r=v*u^3.
    sv=v*u**3
    linear=psi**2*(sv*(b*c*h11+a*c*h22+a*b*h33)+(r*r-sv)*a*b*c*u**3)
    cubic=psi**3*r*sv*a*b*c
    raw=4*(det-linear-2*cubic)-4*u**6*psi**2*aw*h*v
    F=raw.exquo(u**4*(W if i else h))
    assert F.degree(t)==5
    def part(f,j):
        return sum((z*x**l for (l,k),z in f.items() if k==j),zero)
    A,C=part(W,0),part(h,0)
    L=part(W,1)
    B,D=A+L,C+L
    for f in (A,C,L,B,D):
        assert f.degree(x)<=1 and f.get((0,0),0)>=0 and sum(f.values())>0
    def ext(f,power,shift):
        assert f.degree(t)<=power
        return sum((part(f,j)*(-shift)**j*L**(power-j) for j in range(power+1)),zero)
    def certify(f):
        # Nonnegative on (0,1] by the transformed power coefficients.
        if f:
            from math import comb
            assert f.degree(t)==0
            n=f.degree(x)
            vals=[sum(z*comb(n-k,j-k) for (k,_),z in f.items() if k<=j) for j in range(n+1)]
            assert min(vals)>=0 and vals[-1]>0
    Y0,Yh,d0=ext(Y,1,A),ext(Y,1,C),ext(d,1,A)
    if i:
        a0=(1+(1-u)*beta)*L+Y0
        bh=L+Yh
        certify(a0)
        certify(bh)
        ra=u**3*d0*d0*a0
        rb=u**3*Yh**2*bh
    else:
        Z=Y0*(L-Y0)*L-(4*Y0-L)*((L-Y0)**2-d0**2)
        certify(Z)
        ra=u**3*Z/4
        rb=u**2*(u*(3*L+Yh)+beta*(1-u-w*w)*L)*L**2/4
    assert ext(F,5,A)==s*u*ra*L**2
    assert ext(F,5,C)==-s*u*rb*L**2
    for f in (Y,d):
        assert f.degree(t)<=1
        bound=2 if f==Y else 1
        certify(bound*L+part(f,1))
        certify(bound*L-part(f,1))
    certify(beta-2*u)
    for ki in K:certify(ki-u)
    # Polynomial part of G=F/(Wh), scaled by L^3 to avoid fractions.
    Q0=(L**3*F+ra*h+rb*W).exquo(psi)
    assert Q0.degree(t)==3 and part(Q0,3)==L*part(F,5)
    certify(-part(Q0,3))
    qsum=part(Q0,2)+part(Q0,3)
    start=part(F,0)
    end=F.compose(t,one)
    test=L**3*end-qsum*B*D
    check=endpoint_test(start,[u,A,C]),endpoint_test(end,[B,D]),endpoint_test(test,[L,B,D])
    sym=sum(endpoint_test(p,[L],not uniform)
            for p in (u*ra*L**2,u*rb*L**2,-part(F,5)) if p)
    print(label,*check,"extra",sym,"zero residues",int(not ra),int(not rb))
    return sum(check),sym


if __name__=="__main__":
    poles()
    for uniform in (True,):
        print("uniform" if uniform else "large")
        counts=Counter()
        for args in rows(uniform):
            positions,extras=audit(uniform,*args)
            counts[args[0].split("_")[0]]+=positions
            counts["extra"]+=extras
        print(counts)
        assert sum(counts.values())==506 and counts['extra']==154
    print("PASS")
