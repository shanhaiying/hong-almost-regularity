"""C2. Direct three-vertex shift, over the rational polynomial ring.
Use the proven count and assignment endpoints for 33 parameter boxes. Degree intervals
are inputs. The ordinary coordinates are 1/D and W, scaled
to unit intervals. Short cases use V, and epsilon after clearing
denominators. Executing this file requires only SymPy and the standard library.
"""
from collections import Counter
from itertools import product
from math import comb

from sympy import QQ, Rational
from sympy.polys.rings import ring

R, x, t, r = ring("x,t,r", QQ)
ZERO, ONE = R.zero, R.one


def q(literal):
    return QQ.convert(Rational(literal))


def require(condition, *tag):
    if not condition:
        raise ValueError(*tag)


def positive(P, large):
    """Exact expansion in products of z^j (1-z)^min(2,n-j)."""
    if large:
        P = P.exquo(x**min(i for i,j,k in P))
    degrees = P.degrees()
    cube = list(product(*(range(n+1) for n in degrees)))
    a = {p:P.get(p,0) for p in cube}
    for i,n in enumerate(degrees):
        for last in (n,n-1):
            for p in cube:
                if 1<=p[i]<=last:
                    a[p] += a[p[:i]+(p[i]-1,)+p[i+1:]]
    for p,c in a.items():
        require(c>0, 'coefficient', p, degrees)
    return R.from_dict({p:c for p,c in a.items() if c}), len(cube)


def bernstein(P, large):
    """Unnormalised product Bernstein coefficients.
    x=0 is not part of a large-degree parameter box.
    Positive coefficients at the required corners make the
    nonnegative expansion strictly positive on the whole domain.
    """
    if large:
        P = P.exquo(x**min(i for i,j,k in P))
    n,m,k=P.degrees()
    require(k==0,"two coordinates only")
    # x^i = x^i (x+(1-x))^(n-i); first transform x, then t.
    a={(p,j):sum(P.get((i,j,0),0)*comb(n-i,p-i)
                 for i in range(p+1))
       for p in range(n+1) for j in range(m+1)}
    c={(p,q):sum(a[p,j]*comb(m-j,q-j) for j in range(q+1))
       for p in range(n+1) for q in range(m+1)}
    require(all(v>=0 for v in c.values()),"Bernstein coefficient")
    require(all(c[p,q]>0 for p in ([n] if large else [0,n])
                            for q in (0,m)),"strictness at corners")
    return len(c),sum(v==0 for v in c.values())


def positive_factors(large, *factors):
    """Exact multilinear interpolation: only x=0 is excluded on large boxes."""
    for f in factors:
        require(f and max(f.degrees()) <= 1, "non-multiaffine factor", f)
        for corner in product((0, 1), repeat=3):
            value = sum(v for (i,j,k),v in f.items()
                        if (corner[0] or not i) and (corner[1] or not j)
                        and (corner[2] or not k))
            require(value > 0 or (value == 0 and large and not corner[0]),
                    "nonpositive factor", f, corner)


def cancel(P, W, h):
    """Remove all exact powers of W, h. positive() also strips x if large."""
    require(P, "zero polynomial")
    original, removed, n = P, ONE, 0
    for f in (W, h):
        require(any(f.degrees()), "constant divisor", f)
        while True:
            quotient, remainder = P.div(f)
            if remainder:
                break
            P, removed, n = quotient, removed*f, n+1
    require(P*removed == original, "inexact cancellation")
    return P, n


def shifted(p, s, u, w, W, Y, d, J, phi, root, v0):
    """Normalised Schur identity for 4*psi^3*(p(1)-p'(1))/u.
    B=psi; A1,A2,A12 are the cleared Schur entries, and T is
    the cleared trace of the two-dimensional compression.
    """
    B=W*(W-s*u)
    eta=1-u
    dk=eta*eta-w*w
    A1=p*B+eta*J-s*u*Y-(1-p)*u*u/4-Y*Y
    A2=u*(4-3*p)*B+(eta-w*w)*J+(1-p)*u**3+s*u*u*Y-u*d*d
    A12=p*B-w*J-Y*d
    T=dk*(2*J+p*B-s*u*Y-(QQ(1-p,4)+u)*u*u)+2*u*(
        ((2-p)*eta+p*w)*B+eta*(QQ(7-3*p,8)*u*u+s*u*Y)+s*w*u*d)
    return A1*A2-u*A12*A12-root*root*B*B*dk-v0*B*B*(T+2*root*B*dk)


# N_min or D, sign, class, chi, beta, phi, r_phi, v0 (large) or V (small).
ORDINARY = """
6 +1 a+ 1    .60  .070 .265 .046
8 -1 a- 1    .55  .030 .174 .046
6 +1 b+ .50  .50  .060 .245 .42
7 -1 b- .53  .675  .060 .245 .42
5 +1 a  1    .58  .100 .317 .00235
6 -1 a  1    .39  .041 .203 .0022
7 -1 a  1    .46  .039 .198 .0012
5 +1 b  .478 .668 .077 .278 .012544
6 -1 b  .53  .59  .045 .213 .009
"""


def lerp(lo, hi):
    return lo + (hi-lo)*t


def ordinary():
    for line in ORDINARY.strip().splitlines():
        N, s, group, *data = line.split()
        N, s = int(N), int(s)
        chi, beta, phi, root, v = map(q, data)
        large, a = len(group) == 2, group[0] == "a"
        u = (x if large else ONE)/N
        if group=='b+': beta=beta+q('7/5')*u
        params = (phi, root, v if large else (ZERO+v).exquo((1-u)*u**2))
        parity=(N-1)%2
        if a and s==1:
            W=lerp(q("2/3"),1+3*u/2)
            h=W-u
            l=int(large or parity)
            for side,z in enumerate((q("2/3"),chi*W)):
                label=(group,N,s,0,2,side)
                yield label, (0,s,u,l*u,W,z*h-W,(1+l*z)*h,beta*W*h,*params)
        for m in ((2,3) if large and s<0 else (2,)):
            floor=9 if m==3 else N
            u=(x if large else ONE)/floor
            w=parity*u
            if large:
                w=ZERO if s<0 and m==2 else -(1-u)/3
            lo=u/q(".382") if s>0 else u
            hi=(1+2*s*u)/(2-chi)
            if m==3: hi=(1-3*u)/2
            if s>0 and a: hi=q("5/6")+u
            W=lerp(lo,hi)
            h=W-s*u
            shift=q("31/30") if a and N==5 and s>0 else 1
            lower=(m-1)*W+(1-s)*u-shift
            if s>0:
                A,B=(q("2/3"),q("0")) if a else (q("0"),chi)
                cap=q("5/6")+q("1/6") if a else (1+q("1/3"))/(2-chi)
                if not large: cap=hi[(0,0,0)]
                upper=A+B*(hi-u)-(u*(1+A)).quo_ground(cap)
            elif m==3:
                upper=(1+5*u)/2
            elif a or not large:
                upper=q(".60")*h
            else:
                upper=chi*h+q("5/12")*(1-t)+q("2.06")*u
            for side,X in enumerate((lower,upper)):
                d=(1-2*side)*h if large or s>0 else (parity*(chi-q("1/2"))*W-1)*h
                label=(group,floor,s,1,m,side)
                yield label,(1,s,u,w,W,W*X,d,beta*W*h,*params)


def cubic(F,W,h,s,u,large):
    """G=F/(Wh). Clear only the positive factors listed in the proof."""
    require(F and F.degree(t)<=5 and F.degree(r)==0, 'degree')
    f=[sum((a*x**i for (i,j,k),a in F.items() if j==n),ZERO) for n in range(6)]
    L,M=W.compose(t,ZERO),W.compose(t,ONE)
    H,K=h.compose(t,ZERO),h.compose(t,ONE)
    gap=M-L
    positive_factors(large,L,M,H,K,gap)
    J=(f[4]+f[5])*gap-f[5]*(L+H)
    # Evaluate gap^5 F at the two poles.
    def pole(c):
        return sum(f[j]*(-c)**j*gap**(5-j) for j in range(6))
    def count(P,*factors):
        if not P:
            return 0
        for a in factors:
            if a.degree(x)<=0: continue
            while True:
                z,rem=P.div(a)
                if rem:break
                P=z
        return positive(P,large)[1]
    p1=sum(f)
    sizes=(count(f[0],u,L,H),count(p1,M,K),count(p1*gap**3-J*M*K,gap,M,K),
           count(s*pole(L),gap),count(-s*pole(H),gap),count(-f[5],gap))
    require(all(sizes[:3]),'vanishing endpoint bound')
    return sizes


def short_drop():
    # t denotes W until reciprocal substitution. x parametrizes V.
    W, u, V = t, ONE/3, q(".008")*x
    h = W-u
    A = 3*lerp(q('9/40'), q('31/96'))
    for m in (q("1/8"),q("5/24")):
        d=h-m*W*h-u*W
        yield ("N3", 0, 1, u, ZERO, W, (1-m)*W*h-W, (d,),
               (q(".34")+40*V)*W*h, q(".34"), q(".584"), V.exquo((1-u)*u**2), A)

    u = ONE/4
    h = W-u
    for upper,hi,b,slope,vmax in (
            (False, ".90",".34",60,".0064"),
            (True,  ".90",".46",140,".002"),
            (True,  ".83",".34",60,".0064")):
        V=q(vmax)*x
        A=4*lerp((2-q(hi))/6,q(".382"))
        Y=q(hi)*W*h+h-W if upper else W*h-3*W/4
        yield ("N4", 1, 1, u, u, W, Y, (Y+W-2*h,q(hi)*W*h), (q(b)+slope*V)*W*h,
               q(".16"), q(".400"), V.exquo((1-u)*u**2), A)

    u, V = ONE/5, q(".0064")*x
    h = W+u
    A = 5*lerp(q("10/27"),1)
    J = (q("1/4")+10*V)*W*h
    for k,m in ((q("3/16"),q("1/3")),(q("1/2"),q("1/9"))):
        yield ("N5", 1, -1, u, ZERO, W, (1-m)*W*h-W+k*h, ((h/2,) if k==q("3/16") else (-h/2,)), J,
               q(".06"), q(".245"), V.exquo((1-u)*u**2), A)

def reciprocal(P, A):
    """Return A^n P(x,1/A,r), with n=degree in t before substitution."""
    n = P.degrees()[1]
    return sum(c*x**i*A**(n-j)*r**k for (i,j,k),c in P.items())


def scalars(audit=False):
    # D=3, A >= (1+sqrt(1/8))^2 > 9/5. Use the tangent at epsilon=1/3.
    require(4*q("1/8") > (q("9/5")-1-q("1/8"))**2, "N3 sum")
    require(4-q("91/24")==q("5/24"), "N3 range")
    require((1-9*t)*(1-t)+4*t==(1-3*t)**2, "N3 tangent")
    require((1+q("5/24"))/5 < (4-q("5/24"))/12 and q("1/3") < q(".382"), "N3,N4 domains")
    require((4+q("1/3"))**2>q("75/4") and q("8.21")<9, "N5 domains")
    require((q("405")/8-26)**2 < 36*17,"D=8")
    # At theta=sqrt(2) the two normalized bounds agree.
    require((1+q("5/12"))**2>2,"steep")
    if not audit:return
    # Small negative families. k=-theta*y at the lower endpoint.
    for N,chi,beta in [(6,q("1"),q(".39")),(6,q(".53"),q(".59")),(7,q("1"),q(".46"))]:
        u=QQ(1,N)
        w=u*((N-1)%2)
        require(3*(1+(1-u)*beta)>=4*(1-beta*w),"negative direction")
        for W in [u,(1-2*u)/(2-chi)]:
            k=1-2*u-W
            require(0<=k<=1 and ((N-1)%2)*(2*chi-q("1/2"))*W-1<=-3*k/2,"sum")
    # Positivity for both missing count endpoints (ordinary boxes).
    # Gamma<=1/2, u<=1/6 and h<=1-u on the large iota=1 faces.
    require(q("3/32")+q("1/36")>2*q(".42")*q("5/36"),"direction margin")
    require(q(".58")/2>q("1/5")+q("9/280"),"reflected direction")

def run(visit=None,short_visit=None):
    audit = visit is not None or short_visit is not None
    boxes,counts,arrays=Counter(),Counter(),Counter()
    extra=vanishing=0
    for label,args in ordinary():
        g,N,s,p,m,side=label
        big=len(g)==2
        _,_,u,w,W,Y,d,J,ph,rt,v0=args
        h=W-s*u
        positive_factors(big,u,1-u+w,1-u-w,W,h)
        require((rt-q(".001"))**2<ph<=rt**2,"root",g)
        P=shifted(*args)
        if p and (big or s>0):
            aw=-w if big else w
            require(aw==ZERO or aw==u or aw==(1-u)/3,"direction")
            P-=4*(u*W*h)**2*aw*h*v0
        if not p:
            require(shifted(p,s,u,-w,W,Y,-d,J,ph,rt,v0)==P,"symmetry")
        F=P.exquo(W if p else h)
        if audit:
            sizes=cubic(F,W,h,s,u,big)
            vanishing+=sizes[3:5].count(0)
        else:
            size,zeros=bernstein(F,big)
            sizes=(size,)
            vanishing+=zeros
        if visit:visit(label,P,F,sizes)
        boxes[g]+=1
        counts[g]+=1
        arrays[g]+=sum(sizes)
        extra+=sum(sizes[3:])
    ordinary_total=sum(arrays.values())
    require((ordinary_total,extra,vanishing)==((506,154,8) if audit else (816,0,72)),'ordinary tally')
    for g,p,s,u,w,W,Y,ds,J,ph,rt,v0,A in short_drop():
        boxes[g]+=1
        positive_factors(False,u,1-u+w,1-u-w,A,1-s*u*A)
        require((rt-q(".001"))**2<ph<=rt**2,"root",g)
        for d in ds:
            args=p,s,u,w,W,Y,d,J,ph,rt,v0
            P=shifted(*args)
            if not p:
                require(shifted(p,s,u,-w,W,Y,-d,J,ph,rt,v0)==P,"symmetry")
            Q,n=cancel(P,W,W-s*u)
            if audit:
                low,size=positive(reciprocal(Q,A),False)
                if short_visit:short_visit(g,(*args,A),P,low,size)
            else:
                size,zeros=bernstein(reciprocal(Q,A),False)
                require(zeros==0,"short signs")
            counts[g]+=1
            arrays[g]+=size
    print("group  boxes  endpoints  array entries")
    for g in boxes:
        print(f"{g:>5} {boxes[g]:6} {counts[g]:10} {arrays[g]:14}")
    total=sum(boxes.values()),sum(counts.values()),sum(arrays.values())
    require(total==((33,36,677) if audit else (33,36,987)),'counts',total)
    require(list(boxes.values())==[4,4,2,4,8,4,2,3,2],boxes)
    require(list(counts.values())==[4,4,2,4,8,4,2,6,2],counts)
    if audit:
        print("Original cubic audit: 352 +",extra,"including 8 zero residues. Short 171.")
    else:
        print("Ordinary Bernstein entries",ordinary_total,"including",vanishing,"structural zeros. Short 171.")
    print("Total",total)


def full_count_endpoints():
    """All assignment-count and contrast endpoints, no lower-bound correction."""
    for label,args in ordinary():
        g,N,s,p,m,side=label
        big=len(g)==2
        _,_,u,w,W,Y,d,J,ph,rt,v0=args
        h=W-s*u
        if p:
            ws=((ZERO,u) if big and s<0 and m==2 else
                (-(1-u)/3,(1+2*u)/3) if big else (w,))
            ds=(h,-h) if big or s>0 else (
                d,((N-1)%2)*q('1' if g=='a' else '.53')*W*h)
        else:
            ws=(-u,u) if big else (w,)
        for ww in ws:
            for dd in ds if p else (h+(Y+W)*ww.exquo(u),):
                yield label,(p,s,u,ww,W,Y,dd,J,ph,rt,v0)

def run_full():
    """Primary proof: direct Bernstein sign tests on all 74 count/contrast endpoints."""
    entries=zeros=ordinary_n=0
    for label,args in full_count_endpoints():
        g,N,s,p,m,side=label
        big=len(g)==2
        _,_,u,w,W,Y,d,J,ph,rt,v0=args
        h=W-s*u
        positive_factors(big,u,1-u+w,1-u-w,W,h)
        require((rt-q(".001"))**2<ph<=rt**2,"root",g)
        P=shifted(*args)
        size,nz=bernstein(P.exquo(W if p else h),big)
        ordinary_n+=1;entries+=size;zeros+=nz
    require((ordinary_n,entries)==(74,2916),"ordinary endpoints")
    print("Ordinary endpoints",ordinary_n,"Bernstein entries",entries,"zeros",zeros)
    short_n=short_entries=0
    for g,p,s,u,w,W,Y,ds,J,ph,rt,v0,A in short_drop():
        positive_factors(False,u,1-u+w,1-u-w,A,1-s*u*A)
        require((rt-q(".001"))**2<ph<=rt**2,"root",g)
        for d in ds:
            P=shifted(p,s,u,w,W,Y,d,J,ph,rt,v0)
            if not p:
                require(shifted(p,s,u,-w,W,Y,-d,J,ph,rt,v0)==P,"symmetry")
            Q,n=cancel(P,W,W-s*u)
            size,nz=bernstein(reciprocal(Q,A),False)
            require(nz==0,"short signs")
            short_n+=1;short_entries+=size
    require((short_n,short_entries)==(10,171),"short endpoints")
    print("Short endpoints",short_n,"Bernstein entries",short_entries)
    print("Total",ordinary_n+short_n,entries+short_entries)


if __name__=="__main__":
    scalars()
    run_full()
    print("Direct shifted determinants verified. The plane bound is analytic.")
