"""C4. Scalar checks for the distant root and the double star."""
from fractions import Fraction as Q
from collections import Counter


def weight(b, lam):
    return Q(13-b,100)+Q(1,2)*(lam-b)


DEGREES = (4, 5, 6)
LO = {4: Q("3.8729"), 5: Q("4.8989"), 6: Q("5.916")}
HI = {4: Q("4.124"), 5: Q("5.10"), 6: Q("6.084")}


class star_Rejection(Exception):
    pass


def star_require(ok, detail):
    if not ok:
        raise star_Rejection(detail)


def ell(s, b):
    k = b - (1 + s) // 2
    return Q(k + 1, k)


def domain(s, b, j):
    star_require(b in DEGREES and s in (-1, 1) and 0 <= j <= b - 3, ("domain", s, b, j))
    k = b - (1 + s) // 2
    nx, ny = k - j - 1, k - j
    star_require(nx >= 1 and ny == nx + 1 and (s == 1 or nx >= 2), "list lengths")
    return nx, ny, ell(s, b), Q(2)


def star_price(s, b, lam):
    return (lam - Q(b + s) / lam) / (b - 1)


def tangent(s, b, lam):
    return (lam - (b + s) * (2 * b - lam) / b**2) / (b - 1)


def cap(b):
    return 1 + 1 / ((b - 1) ** 2 + Q(".3"))


def gmin(b, a):
    return Q(1)


class Bounds:
    """Record every failed inequality and the extremal slack per family."""

    def __init__(self):
        self.stats, self.failures = {}, []

    def check(self, label, slack, at, strict=True):
        star_require(isinstance(slack, (int, Q)), "nonexact bound")
        entry = self.stats.setdefault(label, dict(n=0, minimum=slack, at=at, strict=strict))
        star_require(strict == entry["strict"], "inconsistent inequality")
        entry["n"] += 1
        if slack < entry["minimum"]:
            entry["minimum"], entry["at"] = slack, at
        if slack < 0 or (strict and slack == 0):
            self.failures.append(dict(label=label, slack=slack, at=at, strict=strict))


def below_checks(out, b):
    f = out.check
    n, G = (b - 1) ** 2, cap(b)
    # a increases with lambda. The forbidden-pair threshold minus
    # sigma_bound^2 is concave in a (g0 fixed, w convex in a, G constant).
    L=Q({4:".0571",5:".0376",6:".0265"}[b])
    early = b-L+Q(".125")/b**4
    assert Q(1,b*b+2)>(G-1)/2 and Q(8,15*b)-Q(b-1,9*b*b)>Q(5,4*b*b)
    deep = Q(5,4*b*b)
    for depth, interval in ((1, (LO[b], early)), (2, (Q(b),))):
        for lam in interval:
            at = (b, depth, lam)
            a = star_price(-1, b, lam)
            g = gmin(b, a)
            w = Q(8,15*b)+Q(b-1,9)*(lam-b)
            sigma = w if depth == 1 else deep
            lower = (n - b) * (a - g) * (G - a) - b * (G + g - 2 * a) ** 2 / 4
            f("forbidden-pair contradiction", lower - sigma**2-Q(".00038"), at)
            f("lower mean", a-1,at)
            f("fixed g1",1-1/G-Q(1,b*(b-1)),at)
            if depth == 2:
                f("w sufficient deeper", w - deep, at)
                if b == 5:
                    f("a upper", Q("1.05") - a, at, False)
    if b == 5:
        P=Q('1.0738')
        f("fourth row product",4-(5-2/P)*(5-4/P),b)
        x=Q(1,1200)
        A=P-Q('1.05')
        assert A==Q('.0238') and A>Q('3.4')*x
        assert Q(1,27)**2>x and Q(1,20)/60==x and (1+Q(4,25))/4==Q('.29')
        f("fourth target",Q('.29')-Q(1,25)/12-Q('3.4')/12,b)
        f("fourth cost",(A+Q('3.4')*x)**2*(1/P+Q(1,4))-x,b)
        assert 5-Q(1,25)>Q("4.95")

def above_checks(out, b):
    f = out.check
    n = b * b - 1
    # In deeper cases 1-a0 >= .99/(b²+2).
    deep = Q(5,4*b*b)
    f("w deep", weight(b, b) - deep, b)
    twice = 2 * Q(".99") / (b*b+2)
    allowance=Q(1,20) if b==5 else Q(1,2*n)
    f("deep variance",twice-8*deep**2,b)
    f("half allowance",allowance*n-Q(1,2),b,False)
    if b==5:
        f("negative tail",allowance-deep,b,False)
        f("positive tail (squared)", twice**2 - 2 * deep**2, b)


def star_scalar_checks():
    bounds = Bounds()
    for b in DEGREES:
        below_checks(bounds, b)
        above_checks(bounds, b)
    star_require(not bounds.failures, bounds.failures)
    star_require(bounds.stats["forbidden-pair contradiction"]["n"] == 9, "incomplete parameter set")
    return bounds.stats


I1 = star_scalar_checks()
print("C4a  Verified", len(I1), "families of parameter-domain scalar bounds,", sum(v["n"] for v in I1.values()), "checks in total.")

# Additional uniform root-small scalar certificates.
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")

def root_small_certificates():
    def triple(values):
        return Q(values[b-4])

    def rootpoly(x, k):
        nu=b+s*x
        return x*(nu*nu-a+(nu+1)*k)-k

    def Wmin(x):
        return Q(8,15*b)-Q(b-1,9)*x

    def budgets(deep):
        special=deep and b==5
        prime=Q(1) if special else 1-Q(1,b+1 if s<0 else (b*b+1)//2)
        J=b-3
        D=l*(2*b-s-2)+J-(l-1)-Q(1,2)
        assert D==l*(2*b-s-2)-Q(3,2)
        assert D>=l*(b-s) and prime>=Q(4,5)
        return prime,D

    assert Q('.45')*Q('.125')*Q(8,7)**2/12<Q('.01')
    for b,s in product((4,5,6),(-1,1)):
        a=b+s
        if s>0 and b<6:
            c=Q((b+1)**2,b*(2*b+1))
            k=b-1
            assert k+Q(k*(k-1))/HI[b]>b and HI[b]/(HI[b]+k-1)<c
            assert c*(1-Q(b,b+1)**2)==Q(1,b)
        l=b-1
        assert (1+a/(b-Q('.13'))**2)/l<Q('.45')
        assert Q(1,b)+Q(1,l)<1
        assert Q(1,12)*Q('2.6')<1 and b*l>4*(l-1)
        assert l*l//(b+1)==b-3
        L=triple(('.0571','.0376','.0265') if s<0 else ('.0604','.0393','.0275'))
        assert rootpoly(L,1)<0<rootpoly(L+Q('.0001'),1)
        nu=b+s*L
        w=a/nu
        y=(nu-w)/l
        z=s*(1-y)
        assert 0<z<Q(1,b*b)
        H=max(Q(0),(w*w+a)/y**2-(a+1)) if s>0 else Q(0)
        p,D=budgets(False)
        C=(1+b*a+H)/(12*p)
        assert Q('.125')*(a+1+Q(a*l,2)+H)<p*C
        # At depth one omega/z=xi+nu-b. Minimize at independent lower endpoints.
        V=b+L if s==1 else b-Q('.13')
        assert 2*V**2>2*(a+1) and 3*V**2>a+1
        assert C<min(4,(V+2)/2)
        cubic=V**3-(a*l-s)-(a+1)*(2+V-b)
        gap=cubic-Q('.125')*H-D*C
        assert gap>0
        if s>0:
            W=weight(b,b+L)
            assert W<1 and 2*z*(1+W)<y+W
            assert 4*(1+y*y)*C*z*(y+W)<Q('.99')
        else:
            U=triple(('.1271','.1011','.084'))
            assert rootpoly(U,b)>0 and Wmin(U)>0
            assert Q(8,15)*(1+Q(a,b**2))>Q(l,9)
            W=Wmin(L)
            assert b-L+Q('.125')/b**4<=triple(('3.944','4.9631','5.9742'))
        score=(1+y*y)*C*z*z*(y+W)/(W*W)
        assert 0<score<Q('.97')
        p2,D2=budgets(True)
        yc=1-Q(max(0,s),b*(l-1))
        M=max(1,Q(a,b))/(12*b*b*l*yc*p2)
        zlo=Q(1,b*b+2)
        assert M<zlo**2 and Q('.26')/b>D2*M
        Y=1+Q(1,b*l) if s<0 else 1-zlo
        Wdeep=Q(5,4*b*b)
        assert Wdeep**2>(1+Y*Y)*M*(Y+Wdeep)
        if s>0:
            assert 4*Wdeep**2<Q('.99')*zlo
        else:
            assert L+Q('.0001')<Q(1,b*b) and Wmin(Q(1,b*b))>Wdeep
        if b==5:
            lo=Q('4.8989') if s<0 else 5+L
            hi=Q('4.9631') if s<0 else Q('5.10')
            width=Wmin(5-hi) if s<0 else W
            assert (lo-a/lo)/l-width>Q('.86')
            assert (hi-a/hi)/l+width<Q('1.13')
            assert Q('.0369')*((1+Q('4.8989'))*Q('.86')-1)>Q('.14')
        print("b,s",b,s,"D",D,"C",float(C),"gap",float(gap),"W ratio",float(score),
              "D deep",D2,"gap deep",Q('.26')/b-D2*M)
    print("All distant-root endpoint and bridge checks passed.")

if __name__=='__main__':
    root_small_certificates()
