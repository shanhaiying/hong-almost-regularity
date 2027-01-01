#!/usr/bin/env python3
# Almost regularity of graphs with minimum adjacency spectral radius
# Exact arithmetic checks for Sections 5-7
#
# Run as a script with Python 3.11 and SymPy 1.13.1 using python verify.py
# Assertions must be enabled. Run the entire file in order. Importing this
# file also runs the checks. No input files, downloads or random seeds are used.
#
# Each block reproduces one code cell in verification.ipynb. Notebook numbers
# count all cells, including Markdown, starting at 1. Names are reused across
# blocks as in the original notebook. README.md links the tests to the paper.
# Decimal displays are rounded after the exact quantities have been formed.

# -----------------------------------------------------------------------------
# %% [01/14] Runtime and assertion checks
# Notebook cell 2
# The test suite uses SymPy and the Python standard library. Abort on disabled
# assertions. Print the two software versions used in this run.

import sys
import sympy as sp
if not __debug__:
    raise RuntimeError("Restart Python with assertions enabled.")
print("Python", sys.version.split()[0], "SymPy", sp.__version__)

# -----------------------------------------------------------------------------
# %% [02/14] Proposition 5.2 | Rounding in Types I and II
# Notebook cell 4
# Check the two-step estimate and the rounding constants with the extreme
# admissible group sizes. Print the positive slacks for the Type I alternating
# case and for Type II.

from fractions import Fraction as F
if not __debug__:
    raise RuntimeError('Enable assertions')
def q(x):return F(str(x))

# Type I, z >= 15/16, sigma0 >= 3/4, |h| <= 1/16.
u,v=F(15,16),F(17,16)
assert 9/(2*u*u)<6
assert q('3.4')**2<17*u*F(3,4)
assert q('14.5')*q('.4')/256<q('.4')
for m,g in ((F(1,4),F(1,12)),(F(2,5),F(1,8))):
    assert g*v*v<q('.4')*m
    assert 2*q('8.5')+F(12,3)==21
# z^2 + (b-1)/b^2 -1 -(21*12/16)h^2
# >= [(b-1)-2-(21*12/16-1)/b^2]/b^2.
assert 3-2-(F(21*12,16)-1)/16>0
# Alternating case b=4. Use z^2/8 - z/12 increasing, h^2<=1/256.
slack=(u*u+F(3,16))/8-(u+F(1,2))/12-21*q('.4')**2/256
assert slack>0
print('Type I alternating minimum slack',slack)
# Type II, including the transfer from B to the actual parent.
assert q('.35')**2<q('.2')*q('.70')*u
assert F(1,4)+q('.2')/64+q('.1')/256+v*v/12<q('.35')
surplus=(u*u*3+q('.70')**2)/12-F(1,4)-F(3,320)
assert surplus>0 and u*u/12>F(1,320)
print('Type II minimum slack',surplus)
# Bound for the adjusted edge ratios.
assert F(1,8)*v/16<q('.009')
assert 1+q('1.009')/(15*2)<q('1.034')
# (i-1/15)(i+1) >= (i+.4)^2 at i=2 and by slopes.
assert (2-F(1,15))*3>q('2.4')**2 and F(14,15)>q('.8')
assert F(15,256)*5>q('.29')+q('.06')*q('.009') and F(15,256)<q('.06')
assert q('1.06')**2/4 < q('.29')
assert q('.517')/q('2.4')**2 < q('.09')
assert q('.517')-q('.87')+q('3.18')**2/12<q('.57')
assert q('.36')-q('.87')+q('3.54')**2/(4*q('2.91'))<q('.57')
# alpha*eta has one factor 1, so eta^3/alpha >= (15/16)^3.
assert min(q('2.4')**2/8,q('3.4')**2/12)*u**3>q('.57')

# -----------------------------------------------------------------------------
# %% [03/14] Proposition 5.3 | Ordinary rounding
# Notebook cell 6
# Check signs of the two quadratic differences, denominator perturbations and the
# exceptional branch. For i = 1 the target is 0.045.

from fractions import Fraction as F
if not __debug__:raise RuntimeError('Enable assertions')
def q(x):return F(str(x))
# Rounding on P.  Test (1+t/H)^2 - p t(1-t) - d(1+rt)^2.
for H,p,d,r,disc in (
    (6,F(5,4),F(8,15),F(1,2),-F(73,2160)),
    (7,F(5,12),F(16,25),F(5,12),-F(551,19600))):
    A,B,C=F(1,H**2)+p-d*r*r,F(2,H)-p-2*d*r,1-d
    assert A>0 and B*B-4*A*C==disc<0
assert 2*(q('.78')-q('.03'))**2>q('.78')
assert 1/q('.94')<F(16,15)
assert 1+q('.03')/q('.78')<F(16,15)
assert F(5,6)-q('.06')/3>F(4,5)
# Relative perturbation of each denominator; z differs from t by <= 5v/8.
v=q('.06')
u=(1+5*v/8)*v
assert (1+u)*(1+u/2)<q('1.1')
assert 1+5*v/8 < 2*q('.52')
assert F(5,4)*(1+v/2)<2*(1-v)
assert 16<27*q('.78')**2
# Negative mean contribution when D=1/2.
m=q('.78')
# i=1: a >= 4, so the required coefficient is at most .18/4.
assert m*(m-F(1,2))/q('4.4') == F(273,5500) > q('.045') > q('.04') > F(1,30)
assert m*(m-F(1,4))/q('2.2')>q('.18')
assert q('.18')*3>F(1,2)
assert q('.18')*F(3,4)>F(1,8)
assert (1+q('.52')*v)/(2*F(5,6))<F(5,8)
# Exceptional gamma>1.
assert F(25,16)*(1/(1-v*v)-F(1,2))/(2*(1-v))<F(1,2)
print("All ordinary-round rational checks passed")

# -----------------------------------------------------------------------------
# %% [04/14] C1 | Proposition 6.2 | Small degrees
# Notebook cell 8
# Check the table for d = 3,...,7. Each row tests one pair (T,G) over a range of
# k. The last assertion compares the disjoint union with an independently
# generated set of admissible parameters. The proof for d >= 8 is in the paper.

"""Independent arithmetic check of the small-degree hand table."""
if not __debug__:
    raise RuntimeError("Restart Python without -O or -OO.")

from fractions import Fraction as F
from math import isqrt


# Use integer arithmetic for the lower and upper radical bounds.
def down(x, p=4):
    return F(x * 10**p // 1, 10**p)


def root(x, up=False, p=4):
    a = isqrt(x * 10**(2*p) // 1)
    return F(a + int(up and a*a < x * 10**(2*p)), 10**p)


# Return the gain, phi, variance cap and slope for this parameter family.
def target(d, s, k, D, i, chi):
    slope = 0
    # chi=2 means D=b. Only D=a with i=0 retains the threshold d>=7.
    if d >= 7 or (d >= 6 and (chi == 2 or i)):
        gain, phi, scale = (".675", ".06", ".42") if chi == 2 else (
            (".60", ".07", ".046") if i else (".55", ".03", ".046"))
        if chi==2 and i:
            gain=F(1,2)+F(7,5*D)
        cap = F(scale)*(D-1)/D**3
    elif d >= 5:
        gain, phi, cap = {
            (1,2):[(".668",".077",".012544")],
            (0,2):[(".59",".045",".009")],
            (1,1):[(".58",".100",".00235")],
            (0,1):[(".39",".041",".0022"),(".46",".039",".0012")],
        }[i,chi][d-5]
    elif d == 3:
        gain, phi, cap, slope = ".34", ".34", ".008", 40
    elif s > 0:
        gain, phi, cap, slope = ".25", ".06", ".0064", 10
    elif k:
        gain, phi, cap, slope = ".34", ".16", ".0064", 60
    else:
        gain, phi, cap, slope = ".46", ".16", ".002", 140
    return F(gain), F(phi), F(cap), slope

lo,hi = root(F(2)),root(F(2),up=True)
assert lo**2 < 2 < hi**2
print(lo, "< sqrt(2) <", hi)

def check(d, s, k, chi, khi, required):
    tag = (d, s, k, chi, khi)
    a, b = d + int(s > 0), d + int(s < 0)
    D = a if chi == 1 else b
    i, h = d+1-D, D-1
    N = 2*d-3+4*i
    C = slope_loss = 0

    def require(ok, *details):
        if not ok:
            raise ArithmeticError(tag, *details)

    # Separate positive k from k = 0. L and U enclose the spectral parameter.
    if k:
        require(1 <= k <= khi < b)
        t,j=(k,khi+1) if s>0 else (khi+1,k)
        def spectral(j,up):
            return (b-j+root((b-j)**2+4*a*j,up))/2
        L,U=spectral(t,False),spectral(j,True)
        require((L-b)*(L+t)<=s*t and (U-b)*(U+j)>=s*j)
        require(L>=d and U<=d+1 and L<U)
        z0 = L+k-int(s<0)-max(k+s+int(k==b-1), F(a,4))/L
        err = 1/(2*z0**2*L**2)
        left, right = F(k, a+k), F(khi+1,a+khi+1)
        kap = 1+1/(4*z0)+err
        err_res=(2*z0+1)*err
        cp = L+2*k-(b+k)/L-err_res
        cq = L-2-(a+khi)/L+2*a/L**2-err_res
        require(cp > cq > 0)
        norm = 1 if s<0 else 1+(right+(1-right)/L)*(2+1/z0)/z0
        H = L+max(0, b-khi-2)
        pressure = norm*max(1/(4*L**2),1/(2*H**2))
        density = left if chi == 1 else 1-right
    else:
        L=b+min(s/(g+s*F(".21")) for g in (b+1,2*b))
        U=b+max(F(s,g) for g in (b+1,2*b))
        require(khi == 0 and i == int(s<0) and D == a and b-i == d)
        z0 = F(b-i)
        cq = L*(1-2/(L+1)-a/(L+1)**2)
        require(cq > 0)
        kap = 1+F(a, b*(a+1)**2)+F(".125")/(b*(L+1))**2
        err_res = F(".125")/(b*(L+1)**2)
        eta = F(".125")*(1+F(int(s>0),b))**2
        K = (U+b-1)*(U+1)**2/2
        v = F(9*b, 20)
        C = (2*v*(b*(a+3))+a*v*v)/K
        slope_loss = (2*v+b)*(U+b)**2/K
        require(3*(a+1)>2*F(a,b)*(L+1))

    gain, phi, cap, sl = target(d,s,k,D,i,chi)
    z = z0+(1-i)*(1-(chi-1)/L)
    require(k or z==a)
    rn = 1/(2*L**(2-chi)) if k else 0
    tau = rn/z
    X = root(cap)
    w = X-tau
    require(w > 0)
    E = D*(z*w)**2/(1+(i+(1-i)*(chi-1)/L)/z+root(D,True)*w)
    m = L/D
    p, q = F(2*h,D)*tau, root(h,True)*w
    A = L*(1-2/(L+1))-h*gain-h*sl*tau**2
    u, v2 = 2*h*sl*tau*w, h*sl*w**2

    # T clears the pressure inequalities, then verify trace and derivative.
    W = U/D-1/(U+1)
    g0 = max(W/2,gain)
    vg = phi-g0*(W-g0)/(D-2)
    require(vg > 0 and vg*vg>phi*cap/h, vg)
    R=b-int(chi==1)
    omega=chi/(L+1)
    alpha=max(0,2*N+2-3*(L+1))
    terms=[(chi/E,0),(L/(L-1),0),((R-1)/cq,2*omega/cq)]
    if chi==1:
        for j in range(b-s):
            g=z0+i+k+int(j>k)-j-(b-s-j)/L-err_res
            cost=cq+max(0,g)**2/U
            terms.append(((N*(b-1)-int(k>0)-(b-2)*j)/cost,omega*alpha/cost))
    else:
        cost = cp
        terms.append(((N*b-1)/cost,omega*alpha/cost))
    # For k = 0 check both endpoints of the budget.
    if k:
        budgets=[(density/pressure, kap*omega/pressure)]
    else:
        budgets=[]
        for x in (0,b-1):
            pi=F(b,b*(a+1)+a*x)
            f=(L+1+x)**2/eta
            budgets.append((pi*f,(kap*omega-a*(2*v*x-v*v)*pi/K)*f))



    T,G=required
    assert m*T>v2 and T/D < 1-2/(L+1)**2 and G*T>slope_loss and T>C
    trace = A-(m+p)*T-(q*T+u)**2/(4*(m*T-v2))
    pressure=min(P-Q/T for P,Q in budgets)-G
    score=min(G-m0-n0/T for m0,n0 in terms)
    aux=min(G-m0-n0/T for m0,n0 in terms[:3])

    assert min(trace,pressure,score)>0
    # At the jump, clip the stationary point separately on the two relaxed
    # intervals.
    if chi==1:
        c=1-1/L
        def chk(mn,mx,offset):
          Y=z0+i+k-(b-s)/L-err_res+offset
          Z=(Y-(R-1)*U/(2*c*G))/c
          j=min(mx,max(mn,Z))
          return G*(cq+max(0,Y-c*j)**2/U)+(R-1)*j-(N*(b-1)-int(k>0)+omega*alpha/T)
        last=min(chk(0,k,0),chk(0,b-s-1,1))
    else:
        last=G*cp-(N*b-1+omega*alpha/T)
    vd=vg-root(phi*cap/h,True,10)
    extras = min(m*T-v2,1-2/(L+1)**2-T/D,T-C,G*T-slope_loss,w)
    assert min(vd,last,extras)>0
    assert trace>F('.002') and pressure>F('.02') and aux>F('.04')
    assert last>F('.05') and vd>F('.0006')
    values=[trace,pressure,aux,last,vd,extras,score]
    print(d,s,chi,k,khi,*[float(z) for z in [T,G]],*(int(x*1000000) for x in values))
    rows.append(values)
    for kval in range(k,khi+1):
        assert (d,s,chi,kval) not in seen
        seen.add((d,s,chi,kval))


# Generate index ranges in the same order as the entries in inputs below.
def ranges(d,s,chi):
 if d==3:return [(0,0)]
 end=d-int(s>0)
 if chi==1:return [(0,0),(1,1),(2,end)]
 if d==5:return [(1,1),(2,3),(4,end)]
 if d==6:return [(1,3),(4,end)]
 if d==7:return [(1,end)]
def singles():
 for d in range(3,8):
   for s in [-1,1]:
    if d==3 and s>0:continue
    for chi in range(1,2+int(d>=5)):
     yield d,s,chi,ranges(d,s,chi)

# Pairs give T and G. For chi = 1 the third pair follows a formula in the loop.
inputs=[
'1.2 7.2',
'1.3 11 1.5 6.7',
'1.77 3.6 1.76 2.25',
'1.5 14 1.45 7.8',
'.7 35 .8 12 .81 3.6',
'1.71 4.8 1.7 3.8',
'.69 23 .77 8 .75 5',
'1.5 15 1.7 11',
'.6 21 .685 5',
'1.7 7 1.7 5',
'.61 14 .7 8',
'1.5 16 1.5 10',
'.9 21',
'1.65 7.5 1.6 5.8',
'1 18'
]
rows,seen=[],set()
print("d s chi kmin kmax T G then gaps in millionths (floor): trace budget first3 last variance aux score")
for (d,s,chi,rr),numbers in zip(singles(),inputs):
   vals=list(map(F,numbers.split()))
   assert len(vals)==2*(len(rr)-int(chi==1 and d>=4))
   for idx,(left,right) in enumerate(rr):
    required=vals[2*idx:2*idx+2]
    if chi==1 and idx==2: required=(F(5,4),2*d-F(9,10)) if s<0 else (F(3,2),d-1)
    check(d,s,left,chi,right,required)
# Construct the target set without using the table partition.
expected={(d,s,chi,k) for d in range(3,8) for s in (1,-1)
              if d+int(s<0)>=4
              for k in range(d+int(s<0) if d>=4 else 1)
              for chi in range(1,2+int(k>0 and d>=5))}
assert seen==expected and len(seen)==82 and len(rows)==37
print("37 groups covering",len(seen),"cases")
print("Minimum gaps (millionths)",*(int(min(col)*1000000) for col in zip(*rows)))

# -----------------------------------------------------------------------------
# %% [05/14] Proposition 6.3 | Forward and nonforward estimates
# Notebook cell 10
# Substitute b = 7 + X. In the forward case use y = Y/(1+Y). Test 34 polynomial
# comparisons and check the forward endpoint y = 1 separately.

X,Y=sp.symbols("X Y")
Q=sp.Rational
count=0
# Use coefficient signs, constant terms and leading powers of Y to control the
# whole parameter range.
def positive(expr,weak=False):
    """Check X>=0,Y>=0 including Y=infinity (for rational parametrizations).
    Cancellation is used only on expressions with positive original divisors.
    """
    global count
    p,q=sp.cancel(expr).as_numer_denom()
    if q.subs({X:0,Y:0})<0: p,q=-p,-q
    p,q=(sp.Poly(f,X,Y) for f in (p,q))
    if p.is_zero and weak: return
    for f in (p,q):
        if weak and f is p:
            assert min(f.coeffs())>=0,f
            continue
        assert min(f.coeffs())>=0 and f.coeff_monomial(1)>0,f
        assert f.coeff_monomial(Y**f.degree(Y))>0,f
    assert p.degree(Y)==q.degree(Y),(p,q)
    count+=1


def seven():
    # Rational majorants for sqrt(b) and 1/sqrt(b-1).
    b=X+7
    h=b-1
    sq=(b+7)*Q(25,132)
    positive(sq**2-b)
    assert 6*Q(41,100)**2>1
    y=Y/(1+Y)
    # The two branches have different size, trace and variance estimates.
    for forward in (True,False):
        if forward:
            f=1+49*y/36
            zxi=(b/7)**2*(41+55*y)
            H=Q(".25")+Q(".76")*y
            time=Q(".645")
            cx=Q("1.05")
            K=Q(".67")
            P=Q(".662")
            r=Q(".073")
            sv=Q(".9")/b**2
            positive(1-Q("2.03")*f/(Q("7.927")*time)-Q(".027")*f/H**2)
            positive((cx-1)*zxi-1-sq*H)
            positive(sv*zxi-H-Q(1,2))
            positive(b-Q(".072")+b*y-Q("1.95")*b*H)
        else:
            z=b-Q(".15")
            zxi=z*(b+Q(".86"))
            H=Q(1,2)
            time=Q(".43")
            cx=Q("1.25")
            K=Q(".61")
            P=Q(".496")
            r=Q(".14")
            sv=Q(".576")/b
            positive(Q(".85")-Q("2.05")/((b+1-r)*time)-cx/(3*b*H**2))
            positive((cx-1)*zxi-(b+Q(".86"))-sq*H)
            positive(sv*zxi-H-(b+Q(".86"))/2)
            positive(b+Q(".86")-Q("1.95")*b*H)
        positive(4*b**2-3*b**2-4*b-7-6/time)
        positive(2*cx*Q("1.95")**2*(b-Q("3.3"))-4*b)
        positive(Q(".42")*h/b**3-sv**2)
        positive(1-K/h-(b+r)/b+1/(b+r+1))
        gap = Q(".135")**2-P*(1-(K+P)/h)/(h*(h-1))-Q(".135")*sv*Q(".41")
        positive(gap)
        assert gap.subs(X,0) > Q(".00004" if forward else ".00018")
        for sign in (-1,1):
            if forward:
                lo=b if sign>0 else b-Q(".072")
                positive(lo**2-(b+sign)+(lo+1)*b*y-zxi,True)
                T=Q(".662") if sign>0 else Q(".646")
                m=1+int(sign>0)/zxi
            else:
                T=Q(".493")
                m=1+1/z
            positive(T-time*(m+b*(H/zxi)**2/4))
            lower=b-r*int(sign<0)
            positive(lower-2*lower/(lower+1)-T-h+Q("1.72")-2/(h+2))
            positive(P-T-(r/(b*(lower+1)) if sign<0 else 0),True)
    positive(h-Q("1.72")+2/(h+2)-Q(".755")*h,True)
    positive(h-Q("1.72")+2/(h+2)-Q(".953")*h+Q("1.19"))

old=count
seven()
print("b>=7 additional polynomial checks",count-old)
# Check the strict endpoint gap by direct rational substitution.
g=1-Q("2.03")*Q(85,36)/(Q("7.927")*Q(".645"))-Q(".027")*Q(85,36)/Q("1.01")**2
print("Forward endpoint gap at y=1",g)
assert g==Q(12250369,187764645294)>0
assert count-old==34

# -----------------------------------------------------------------------------
# %% [06/14] C2 | Proposition 6.4 | Three-vertex reassignment
# Notebook cell 12
# Work over the rational function field in l and q. Check the 72 positive definite
# starting matrices and the endpoint lower bounds in the large, fixed and short
# rows. The reported pairs use units of 10^(-4).

"""Straight expansion of the three-by-three determinant over QQ[l,q]."""
from sympy.polys.fields import field
from sympy import Rational, QQ
from itertools import product
if not __debug__:raise RuntimeError("Enable assertions")
K,l,q=field("l,q",QQ)
A=K.ring.zero
def Q(a,b=1):
    if isinstance(a,(str,int)):a=K(QQ.convert(Rational(str(a))))
    return a/b
# Row fields are type, sign, D (zero for a varying D), iota, m, starting degree,
# beta parameter, rounded shift, variance parameter and chi.
def rows():
    for typ,s,d,b,r,u in [
        ('a',1,0,'.60','.265','.046'),('a',-1,0,'.55','.174','.046'),
        ('b',1,0,'.50','.245','.42'),('b',-1,0,'.675','.245','.42'),
        ('a',1,5,'.58','.317','.00235'),('a',-1,6,'.39','.203','.0022'),
        ('a',-1,7,'.46','.198','.0012'),('b',1,5,'.668','.278','.012544'),
        ('b',-1,6,'.59','.213','.009')]:
        for p,m in [(1,2)] + ([(1,3)] if not d and s<0 else []) + ([(0,2)] if typ=='a' and s==1 else []):
            n=d or (9 if m==3 else 6 if s==1 else (8 if typ=='a' else 7))
            c=Q(1) if typ=='a' else Q('.53') if s<0 else Q('.478') if d==5 else Q(1,2)
            yield typ,s,d,p,m,n,Q(b),Q(r),Q(u),c
    for d,c,b,r,u in [(3,0,'.34','.584','.008'),(4,'.90','.46','.4','.002'),(4,'.83','.34','.4','.0064'),(5,0,'.25','.245','.0064')]:
        yield 's',1 if d<5 else -1,d,int(d!=3),2,d,Q(b),Q(r),Q(u),Q(c)
# Compute the two q endpoints. Handle each piece of a split interval separately.
def inputs(row,x,piece):
    typ,s,D,p,m,n,b,r,u,c=row
    d=D or n+x
    if typ=='s':
        if d==3:return Q(96,31),Q(40,9)
        if d==4:return Q(500,191),6/(2-c)
        return Q(1),Q(27,10)
    if not p:return Q(5*d,7),Q(2*d+3,2)
    q0=Q(500,191) if s>0 else Q(1)
    q1=Q(d-3,2) if m==3 else Q(6*d,7)+1 if s>0 and typ=='a' else (d+2*s)/(2-c)
    if piece==1:q1=Q(12,5)
    if piece==2:q0=Q(12,5)
    return q0,q1
def pins(row,k):
    typ,s,D,p,m,n,b,r,u,c=row
    return [1,2] if k and typ!='s' and not D and s<0 and (typ=='b' or m==3) else [0]
# Use both delta_1 boundary values at each selected y or r. In the short rows h is
# V/V_star.
def par(row,x,q,k,z,h,piece):
    typ,s,D,p,m,n,b,r,u,c=row
    d=D or n+x
    v=1/K(d);W=q*v;e=-s/q;theta=1+e;rho=1/theta
    if typ=='s':
        V=h*u
        w=v*((d-1)%2)
        assert w == {3:Q(0),4:Q(1,4),5:Q(0)}[d]
        if d==3:
            b+=40*V
            a=[Q(1,8),Q(5,24)][k]
            y=(1-a)*W-rho
            delta=(2*z-1)*(1-a*W-rho/3)
        elif d==4:
            b+=(140 if c==Q('.9') else 60)*V
            y=[W-3*rho/4,c*W+1-rho][k]
            delta=[y+rho-2,c*W][z]
        else:
            b+=10*V
            y=[2*W/3+Q(3,16),8*W/9+Q(1,2)][k]-rho
            delta=Q(2*z-1,2)
    else:
        V=u if D else u*(d-1)*v**3
        if not D and typ=='b' and s>0:b+=Q(7,5)*v
        if not p:
            w=h*v if not D else Q(0)
            Z=[Q(5,7),W][k];y=Z-rho
            delta=d*w*Z+2*z-1
        else:
            if D:w=v*((d-1)%2)
            elif s<0 and m==2:w=h*v
            else:w=-(1-v)/3+(2+v)*h/3
            if not k:y=((m-1)*W+(1-s)*v-1)*rho
            elif s>0:y=(Q(5,7) if typ=='a' else c*W)+1-rho
            elif not piece:y=W+Q(1,2)-rho
            elif piece==1:y=c*W+Q(5,12)*rho
            else:y=c*W+1-rho
            delta=Q(2*z-1) if not D or s>0 else [w*d*W-1,w*d*c*W][z]
    return v,w,y,delta,b,V
# Form the six independent entries of H + t E_C and evaluate its determinant.
def direct(row,x,q,k,z,h,piece):
    typ,s,D,p,m,n,_,r,u,c=row
    v,w,y,d,b,V=par(row,x,q,k,z,h,piece)
    e=-s/q;theta=1+e;G=e**2/theta
    g2=e*y
    g=((G-g2+e*d)/2,g2,(G-g2-e*d)/2)
    side=(1-p,p,-1);cut=(1,0,-1) if p else (-Q(1,2),1,-Q(1,2))
    counts=((1-v+w)/v/2,1,(1-v-w)/v/2)
    def val(i,j):
        H=side[i]*side[j]+(g[i] if i==j else 0)-G*cut[i]*cut[j]/4
        J=v*counts[i]*counts[j];L=(counts[i] if i==j else 0)-J
        return H+b*L,r*L+J*V/((1/v-1)*r)
    a,b1,c1,d1,f,g=[val(i,j) for i,j in [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]]
    det=lambda a,b,c,d,f,g:a*b*c+2*d*f*g-a*d*d-b*f*f-c*g*g
    def P(t):
        return det(*(m0+t*m1 for m0,m1 in [a,b1,c1,d1,f,g]))
    # This four-point formula gives P(1)-P'(1) for every cubic P.
    return 4*v*(-P(-1)+6*P(0)+3*P(1)-2*P(2))/(6*G)
# Return the three leading principal minors of the matrix at t = 1.
def anch(row,x,q,k,z,h,piece):
    typ,s,D,p,m,n,_,r,u,c=row
    v,w,y,d,b,V=par(row,x,q,k,z,h,piece)
    e=-s/q;theta=1+e;G=e**2/theta
    g2=e*y
    g=((G-g2+e*d)/2,g2,(G-g2-e*d)/2)
    side=(1-p,p,-1);cut=(1,0,-1) if p else (-Q(1,2),1,-Q(1,2))
    counts=((1-v+w)/v/2,1,(1-v-w)/v/2)
    def val(i,j):
        H=side[i]*side[j]+(g[i] if i==j else 0)-G*cut[i]*cut[j]/4
        J=v*counts[i]*counts[j];L=(counts[i] if i==j else 0)-J
        return H+b*L,r*L+J*V/((1/v-1)*r)
    a,b1,c1,d1,f,g=[val(i,j) for i,j in [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]]
    det=lambda a,b,c,d,f,g:a*b*c+2*d*f*g-a*d*d-b*f*f-c*g*g
    AA=[m0+m1 for m0,m1 in [a,b1,c1,d1,f,g]]
    return [AA[0],AA[0]*AA[1]-AA[5]**2,det(*AA)]
def poly(y):
    y=K(y)
    assert y.denom.is_ground
    return y.numer.quo_ground(y.denom.LC)
def ps(a):
    assert a.degree(1)<=0
    return sum([A.ring.term_new(e,c) for e,c in a.items() if c>0],A.ring.zero)
def nonneg(a):
    return all(i>=0 for i in a.values())
def at(poly,x):
    return sum([A.ring.term_new((i,0),c)*x**j for (i,j),c in poly.items()],A.ring.zero)

# Take a positive part only after establishing a uniform sign for l >= 0.
def signplus(v):
    val=K(v)
    assert nonneg(val.denom) and val.denom.get((0,0),0)>0
    if nonneg(val.numer):return val
    assert nonneg(-val.numer) and nonneg(val.denom),val
    return K(0)
def rate(val):
    a,b=val.numer,val.denom
    assert nonneg(a) and nonneg(b) and a.degree(1)<=0 and b.degree(1)<=0 and a.degree(0)==b.degree(0) and b.get((0,0)) and a.get((0,0))
    return min(a.get(i,0)/c for i,c in b.items()),len(a),a.degree(0)
# Clear the denominators and check the bidegree of the resulting polynomial.
def calc(row,k,z,h,piece):
    typ,s,D,p,m,n,b,r,u,c=row
    x=0 if D else l;d=D or n+l
    q0,q1=inputs(row,x,piece)
    assert all(nonneg(poly(x)) and poly(x).get((0,0),0)>0 for x in [q0,q0-s,q1-q0])
    v,w,y,delta,b,V=par(row,x,q,k,z,Q(h,2),piece)
    R=poly(direct(row,x,q,k,z,Q(h,2),piece)*d**5*q**2*(q-s)**2)
    assert R.degree(1)<=6 and R.degree(0)<=5
    return R
def evaluate(row,k,h,piece):
    typ,s,D,p,m,n,b,r,u,c=row
    small=typ=='s';x=0 if D else l;d=D or n+l
    q0,q1=inputs(row,x,piece)
    mini=[]
    Rs=[calc(row,k,z,h,piece) for z in range(2)]
    for z,R in enumerate(Rs):
        # For the short rows replace the midpoint value by the middle Bernstein
        # coefficient.
        if small and h==1:
            R=2*R-(calc(row,k,z,0,piece)+calc(row,k,z,2,piece)).quo_ground(QQ(2))
        assert all(a<=0 for (i,j),a in R.items() if j==6)
        t=q0 if small and D==3 else Q([11,15,20][h],10) if small and D==5 else q1
        bounds=[]
        for i,P in enumerate((q0,q1)):
            val=K(at(R,poly(P)))/(d**5*P**2*(P-s)**2)
            if not D and p:
                v,w,y,delta,be,V=par(row,x,P,k,z,Q(h,2),piece)
                U=u*P*(P-s)*v**2
                X=(1-s/P)*y
                if s*(2*z-1)>0:val+=4*v*U*w/P
                if typ=='a' and s>0 and not k and i==1:
                    gap=K(Q(1,7)**2-X**2)
                    assert nonneg(gap.numer) and nonneg(gap.denom) and gap.denom.get((0,0),0)>0
                    val-=2*v*(1-be*w)*(Q(1,7)+X*delta)
            # At the two poles, combine residues over both signs where required
            # before applying the tangent error bounds.
            for a in (0,s):
                B=K(at(R,a))
                C=K(at(R.diff(1),a))+(2*s-4*a)*B
                if not D and p:
                    other=Rs[1-z];E=K(at(other,a));J=K(at(other.diff(1),a))+(2*s-4*a)*E
                    C+=signplus(J-C);B+=signplus(E-B)
                val-=(P-t)**2/d**5*(signplus(C)/((P-a)*(t-a)**2)+signplus(B)*(t+2*P-3*a)/((P-a)**2*(t-a)**3))
            bounds.append(val)
        mini.append(bounds)
    if not D and p:
        return [[a-signplus(a-b) for a,b in zip(*mini)]]
    if not small and not p:
        if h==0:assert mini[0]==mini[1]
        return mini[1:]
    return mini
def rational(y):
    # Compare numeric values in QQ, never order rational functions as expressions.
    f=K(y)
    assert f.numer.is_ground and f.denom.is_ground
    return f.numer.LC/f.denom.LC
# Check each starting matrix at the least allowed D and the original left
# endpoint.
def anchors():
    minors=[]
    for row in rows():
        grid=(0,1) if not row[2] and not row[3] else (0,)
        for k,z,h in product(range(2),range(2),grid):
            a=anch(row,0,inputs(row,0,0)[0],k,z,h,pins(row,k)[0])
            minors.append(tuple(rational(v) for v in a))
    assert len(minors)==72 and min(map(min,minors))>QQ(6,100)
    print('72 anchors, least leading minors',*(str(min(c)) for c in zip(*minors)),flush=True)
def main():
    anchors()
    # The expected pairs follow the row generator. The paper combines rows under
    # common headings by componentwise minima.
    bounds=iter([(489,425),(1031,334),(279,2647),(131,141),(1149,121),(967,8),(1265,2035),
                 (1330,273),(1519,877),(157,2309),(512,445),(1627,5),(2891,3919),
                 (47,1548),(2508,24),(1067,11),(40,70)])
    tally=[0]*3; tests=[0]*3;top=0
    for row in rows():
        typ,s,D,p,m,n,b,r,u,c=row
        cl=2 if typ=='s' else 1 if D else 0
        hrs=range(3) if cl==2 else (0,2) if not D and not p else [0]
        mins=[QQ(10**5),QQ(10**5)]
        for k in (0,1):
            for piece in pins(row,k):
                for h in hrs:
                    for pair in evaluate(row,k,h,piece):
                        for i,v in enumerate(pair):
                            a,size,deg=rate(v)
                            mins[i]=min(a,mins[i])
                            top=max(deg,top);tally[cl]+=size;tests[cl]+=1
        gaps=tuple(int(10000*v) for v in mins)
        assert gaps==next(bounds) and all(10000*v>m for v,m in zip(mins,gaps))
        print(row[:6],'minima',*gaps,flush=True)
    assert next(bounds,None) is None
    assert tally==[300,44,96] and tests==[38,44,96] and top==9
    print('terms',tally,'endpoint tests',tests,'top degree',top)
main()

# -----------------------------------------------------------------------------
# %% [07/14] C3 | Proposition 7.1 | Rank-one and trace tests
# Notebook cell 14
# Use the six vertices of the polygon in (p1,p4), including symmetric ones. First
# test the rank-one estimate with reduced counts. Then bound the restricted trace
# over the original count ranges. The two tests use different parameter sets.

"""Rank-one comparison and restricted trace, with exact rational vertices."""
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise RuntimeError('Enable assertions')
neg=Q(9,7);pos=Q('1.07');r=Q('.135')
def cases(U,lo,hi):
 for c,(p,q) in product([Q(lo),Q(hi)],[(0,0),(U,U),(0,1),(U-1,U),(1,0),(U,U-1)]):
    A=(Q(1)-c+p+q)/3
    assert isinstance(A,Q)
    yield c,A,A-p,A-q
# Here t denotes j. Iterate over its two endpoints and the four e intervals.
for t in [0,1]:
 for left,right,U,T,l,H in [
    ('-.382','0',Q('1.25'),'.164',Q(1,6),1),
    ('-.382','-.1',neg,'.164',Q(1,6),1),
    ('0','.37',pos,'.123',Q('.121'),Q('.5')),
    ('.37','.68',Q('1.029'),'.030',Q('.099'),Q('.5'))]:
    h=Q('1.088')-Q('.199')*t-Q('.17')
    assert 1-2*Q(T)*t/3>0
    w=Q('1.02')/(1-2*Q(T)*t/3)
    results=[]
    for e in map(Q,[left,right]):
        nums=[]
        for c,A,D,F in cases(U,l*t,H):
            c-=1/(1+e)
            a=h+1+e*c; b=h+1+e*A
            assert min(2*h+e*D,2*h+e*F,a)>0 and a*b>1
            val=(1+e)*(D*D/(2*h+e*D)+F*F/(2*h+e*F)+(b*c*c+2*c*A+a*A*A)/(a*b-1))
            assert isinstance(val,Q) and w*val<1
            nums.append(w*val)
        assert len(nums)==12
        results.append(max(nums))
    cut={'-.382':([889,976] if right=='0' else [883,944]),'0':[900,980],'.37':[937,992]}
    assert max(results)<Q(cut[left][t],1000)
    print('scalar',t,left,right,U,*(format(float(x),'.6f') for x in results))
# For the restricted trace, small selects 7 <= b <= 9. Use the tangent at E and
# optimize over reciprocal count endpoints.
for small in [True,False]:
 for L,R,U,lim,E in [('-.382','0',neg,1,'-.22'),('0','.68',pos,Q('.5'),'.68')]:
    h=Q('.89') if small else Q('.955')
    p,q,v= (Q(1,5),Q(1,2),Q(1,4)) if small else (Q(0),Q(1,3),Q(0))
    E=Q(E); vals=[]
    for e in map(Q,[L,R]):
        group=[]
        for c,A,D,F in cases(U,0,lim):
            a=h+e*c+(1+2*E-e)/(1+E)**2
            assert a>0
            den=[h+min(p*e*x,q*e*x) for x in (D,F)]
            assert min(den)>0
            X=sum(1/t0 for t0 in den)
            Y=[]
            for t in [v,1]:
                b=h+t*(1+e*A)
                assert a*b>t
                Y.append((a+b)/(a*b-t))
            group.append(r*(X+max(Y)-1/(h+Q('.04'))))
        assert len(group)==12 and all(isinstance(v0,Q) for v0 in group)
        vals.append(max(group))
    limit=(380,398) if small else (361,389)
    assert max(vals)<Q(limit[int(L=='0')],1000)
    print('trace',small,L,R,*(format(float(x),'.6f') for x in vals))

# -----------------------------------------------------------------------------
# %% [08/14] Section 7 | Bounds for distance layers
# Notebook cell 16
# Verify the backward recurrence constants, the square completion and the strict
# lower bound b*b_star > 0.27. The proof uses these bounds before Proposition 7.1.

from fractions import Fraction as F
if not __debug__:raise RuntimeError('Enable assertions')
# y_1=1, |h_2|=z<=1/(b*(b-1)); geometric decay gives sigma_2 <= 9/8.
assert 1+F(1,4*(4-2))==F(9,8)
for sign,S in [(1,F(1)),(-1,F(9,8))]:
    C=3*(1+S)/4
    assert F(3,2)<=C<=F(8,5)
    # Type I at the last level, then all regular backward steps.
    assert 1+F(100,387)<C
    assert 1+C/3<=C and (1+S)/2==2*C/3
    if sign==1:
        # (b^2-2)/(b (b-1)^2) <= 7/18 follows from
        # (b-4)(7b^2-4b-9)>=0 and b>=4.
        assert (7,-4-28,-9+16,36)==(7,-32,7,36)
        P=C*F(7,18)
        Q=F(6,4)
    else:
        P=C*(1+F(1,9))*F(100,387)
        Q=F(400,387)*(1+S)/2
    assert P<=F(7,12) and Q<=F(3,2)
# 1-7u^2/12-3u(1-u)/2 = 17/44+(11u-9)^2/132
assert F(17,44)+F(81,132)==1 and F(198,132)==F(3,2) and F(121,132)==F(3,2)-F(7,12)
assert F(87,100)**2/F(413,400)>F(73,100)
assert F(25,128*4**3)<F(4,1000)
assert F(17,44)*F(73,100)-F(4,1000)>F(27,100)
print('Backward layer bounds passed.')

# -----------------------------------------------------------------------------
# %% [09/14] C4 | Proposition 7.2 | Depth one
# Notebook cell 18
# For each sign and b = 4, 5, 6, use the lower endpoint for omega_1. Print the
# competing bounds and the exact gap. Check that the separating constant lies
# strictly between the bounds.

"""Optional arithmetic check of six rational endpoint substitutions. No subdivisions."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('Enable assertions')
for s,nums in [(-1,[571,376,265]),(1,[604,393,275])]:
 for b,i in enumerate(nums,4):
    a=b+s;l=b-1;h=a+1;n=a*l;D=l*(2*b-s-2)-Q(3,2)
    ret=1-Q(1,b+1 if s<0 else (b*b+1)//2)
    o=Q(i,10**4);N=b+s*o;Y=(N-a/N)/l;Z=s*(1-Y);T=o/Z
    assert o*Y < Z
    d=max(Q(0),((a/N)**2+a)/Y**2-h)
    assert b!=4 or h+d<Q(n,2)
    m=(h+n+d)/(12*ret)
    L=((b-Q('.13') if s<0 else N)*(l+T)**2-n+s-h*T*(1+max(Q(1),Y))-d/8)/D
    U=Q(8,15*b)-l*o/9 if s<0 else Q(13-b,100)+o/2
    P=(1+Y**2)*(Y+U)
    if s<0:
        assert Q(8,15*b)*(b+1-Q(1,b))-Q(l,9)>0
        assert Q(b*(2*b+1),l*l+Q('.3'))<Q(2*n,b)
        r=1/((l*l+Q('.3'))*Z)
        C=min(n*j*(r-j)-b*r*r/4 for j in (1,Q('1.01')))
    else:C=Q(99,400)/Z
    R=min(4,L,b*Q(1,2)+(1+1/max(Q(1),Y))/2,(U/Z)**2/P,C/P)
    print('b,s', b,s, 'm and D-bound, U-bound, K-bound',*[f'{float(v):.7f}' for v in (m,L,(U/Z)**2/P,C/P)])
    print('gap',R-m)
    assert m<R
    sep=([14,22,31] if s<0 else [215,30,387])[b-4]
    assert m<Q(sep,100 if sep>=100 else 10)<R

# -----------------------------------------------------------------------------
# %% [10/14] C4 | Proposition 7.2 | Larger depths
# Notebook cell 20
# Use rational interval bounds for d0 >= 2. Treat the exceptional case b = 5, s =
# -1, d0 >= 3 separately.

from fractions import Fraction as F
from math import ceil

def Q(x):
    return F(str(x))

# Closed rational intervals. The strict comparison separates the two intervals.
class I:
    def __init__(self,x,y=None):
        self.l,self.u=(x.l,x.u) if isinstance(x,I) else (Q(x),Q(x if y is None else y))
        assert self.l <= self.u
    def __neg__(self):
        return I(-self.u,-self.l)
    def __add__(self,y):
        return I(self.l+I(y).l,self.u+I(y).u)
    __radd__=__add__
    def __sub__(self,y):
        return self+(-I(y))
    def __rsub__(self,y):
        return I(y)+(-self)
    def __mul__(self,y):
        y=I(y)
        t=[i*j for i in (self.l,self.u) for j in (y.l,y.u)]
        return I(min(t),max(t))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y)
        assert y.l>0
        return self*I(1/y.u,1/y.l)
    def __rtruediv__(self,y):
        return I(y)/self
    def __pow__(self,n):
        assert n>=1 and self.l>=0
        return I(self.l**n,self.u**n)
    def __lt__(self,y):
        return self.u<I(y).l
    def pos(self):
        return I(max(0,self.l),max(0,self.u))

LO={-1:['.0571','.0376','.0265'],1:['.0604','.0393','.0275']}

def check(s,b):
    a=b+s
    k=b-1
    lower=Q(LO[s][b-4])
    ell=b+1 if s==-1 else (b*b+1)//2
    D=k*(2*b-s-2)-Q('1.5')
    gain=F(ell,ell-1)
    g=1+1/(k*k+Q('.3'))
    def K(u):
        return a*k*u*(g-1-u)-b*(g-1)**2/4
    def U(x):
        return F(8,15*b)-k*x/9 if s==-1 else F(13-b,100)+x/2
    assert (b-1/g)*(b-k/g)<b
    z=I(F(1,b*b+2),F(1,b*k))
    y=1-s*z
    w=I(0,lower+Q('.0001'))
    yc=1-F(max(s,0),b*(k-1))
    if s==1 and b==5:
        gain=F(1) # infinity throughout
    M=gain*max(1,F(a,b))/(12*b*b*k*yc)
    bound=(1+y**2)*(y+U(w))*M
    assert D*M<Q('.27')/b and M<(z**2).l and (k-1)*M<z.l
    assert bound<U(w)**2
    assert bound<(min(K(z.l),K(z.u)) if s==-1 else Q('.99')*z/4)
    assert Q('.45')/(8*b**4)<Q('.01')*z.l
    if s==1 and b==5:
        assert bound<F(1,400)
    print('d0>1, s=%+i b=%i verified'% (s,b))

# Use the breakpoint 1/441 to check both pieces of the exceptional estimate.
def exceptional():
    w=F(1,105)
    m=F(1,441)
    # g2 has 0 <= 5-lambda <= w.  Each positive factor decreases with 5-lambda.
    g=Q('1.0615')
    assert (5-1/g)*(5-4/g)<5
    assert 1/(g+w/4)+F(1,4)>Q('1.18')
    assert Q('.54')-Q('1.25')*w/12>Q('.535')
    # First piece has derivative below 1/12. Second piece is increasing.
    assert 2*Q('1.18')*Q('.535')*(Q('.0115')+Q('.535')*m)<F(1,12)
    assert Q('1.18')*(Q('.0115')+Q('.535')*m)**2>m/12
    print('exception b=5 s=-1 d0>=3 verified')


for s in (-1,1):
    for b in (4,5,6):
        check(s,b)
exceptional()

# -----------------------------------------------------------------------------
# %% [11/14] C4 | Proposition 7.2 | Spectral and leaf bounds
# Notebook cell 22
# Check the six brackets for omega_1 and the outer endpoints for lambda, then both
# leaf estimates for b = 5.

from fractions import Fraction as R
for s, lower, outer in [(-1,[571,376,265],[38729,48989,59160]),
                        (1,[604,393,275],[41240,51000,60840])]:
    for b, lo, end in zip((4,5,6),lower,outer):
        def residual(t):
            v=b+s*t
            return t*(v*v-(b+s)+v+1)-1
        assert residual(R(lo,10000))<0<residual(R(lo+1,10000))
        t=s*(R(end,10000)-b)-(R(1,8*b**4) if s>0 else 0)
        assert 0<t<1 and 2*b*t+s*t*t>1
        g=1+1/((b-1)**2+R(3,10))
        assert (b-1/g)*(b-(b-1)/g)<b
# Check the two signs of the leaf estimates for b = 5.
v=R('5.10')
assert (1+R(6,25))/4<R(1,2)
assert (v-6/v)/4-R('.08')-(v-5)/2>R('.85')
assert R('.0393')*(6*R('.85')-1)>R('.15')
assert R('.8')/(85*R('1.075'))-R(1,5000)>R('.0085')
assert (1+1/R('16.3'))*(1-7*R('.0085'))<1
print("Six endpoint pairs and both leaf estimates verified.")

# -----------------------------------------------------------------------------
# %% [12/14] C4 | Proposition 7.2 | Scalar elimination
# Notebook cell 24
# Construct the clipped simplices in the original coordinates at both endpoints of
# lambda. Compare the exact full-matrix value to the scalar bound at every vertex.
# Verify the six strict limits from the proof.

"""Independent exact check of the short double-star argument (standard library).

Generate the vertices at both lambda endpoints in primal coordinates.
Check every scalar bound also by exact elimination of the full matrix.
"""
import sys
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

ENDS = {-1: ("3.8729", "4.8989", "5.916"), 1: ("4.124", "5.10", "6.084")}
LIMIT = {-1: (860, 897, 978), 1: (985, 983, 873)}
PERM = {4: (1, 6, 3, 5, 2, 4), 5: (1, 8, 7, 3, 6, 2, 4, 5),
        6: (5, 9, 10, 1, 2, 4, 3, 6, 7, 8)}


# Retain feasible vertices and add the intersections of all crossing edges with
# the cut.
def clip(vertices, slack, positive):
    """Intersect one simplex with slack >= 0, away from its old vertices."""
    values = [slack(x) for x in vertices]
    assert all(values)
    good = [i for i, y in enumerate(values) if y > 0]
    assert good == list(positive)
    out = [vertices[i] for i in good]
    for i in good:
        for k, v in enumerate(values):
            if v > 0:
                continue
            t = values[i] / (values[i] - v)
            assert 0 < t < 1
            y = tuple((1-t)*a + t*b for a, b in zip(vertices[i], vertices[k]))
            assert slack(y) == 0
            out.append(y)
    assert len(set(out)) == len(out)
    return out


def plus(b, L):
    # u = (t, alpha, beta, r). Use a single jump after position i.
    n, m, c = b-1, F(b, b-1), F(3, 4)
    axes = []
    for i in range(2*n):
        if i:
            cost = (c-F(1, n))*i if i <= n else c*(2*n-i)
            jump = (c-L/(b*n)) / cost
            assert jump > 0
        else:
            jump = F(0)
        low = (L - min(i, n)*jump)/n
        u = (low+jump,)*i + (low,)*(2*n-i)
        r = L-sum(u[n:])
        assert r == (0 if not i else (n*c-L/b)/(n*c-1) if i <= n else 1-L/(b*n*c))
        assert 0 <= r <= 1 and u[0] >= L/n
        assert c*(1-r)+L/b >= u[n] and (c*(1-r)+L/b == u[n]) == bool(i)
        axes.append((*u, r))
    final = clip(axes, lambda u: u[0]-2*m+m*m*u[-1], range(1, b))
    for u in final:
        assert sum(u[:n]) == sum(u[n:]) == L
        assert all(x >= y for x, y in zip(u, u[1:-1]))
        assert 0 <= u[-1] <= 1 and u[n] <= L/b+c*(1-u[-1])
        assert u[0] >= 2*m-m*m*u[-1]
    assert len(final) == b*n
    return final


def minus(b, j, L):
    # u = (A, zeta, beta, r).  Axes are F, the b jumps and G.
    n, m, c = b-1, F(b+1, b), L/(b+1)
    H = (2+j+m*m)*c-2*m-j
    budget = n*H if j else H
    assert budget > 0
    axes = []
    for i in range(b+2):
        if 1 <= i <= b:
            cost = (m+(2*(b-2)+n*m*m)*i/(b+1) if j
                    else n-(n-m*m)*i/(b+1))
            jump = budget / cost
            assert jump > 0
        else:
            jump = F(0)
        r = (L-i*jump)/(b+1)
        zeta = r+jump
        T = 2*m-m*m*r
        G = budget/(n-j) if i == b+1 else F(0)
        A = (T+1-2*r if j else zeta)+G
        u = (A,) + (zeta,)*min(i,b) + (r,)*(b+1-min(i,b))
        assert sum(u[1:]) == L and 0 < r < 1
        assert L-T-(n-j)*A-j*(1+m*jump) == (0 if i else budget)
        if j and 1 <= i <= b:
            assert (A-r)*(i-m) > 0
        axes.append(u)
    final = clip(axes, lambda u: u[0]-u[-1], range(2, b+2)) if j else axes
    assert len(set(final)) == len(final) == (3*b if j else b+2)
    for u in final:
        A, zeta, r = u[0], u[1], u[-1]
        T = 2*m-m*m*r
        assert sum(u[1:]) == L and 0 < r < 1 and A >= r
        assert all(x >= y for x, y in zip(u[1:], u[2:]))
        assert A >= (T+1-2*r if j else zeta)
        assert T+(n-j)*A+j*(1+m*(zeta-r)) <= L
    return final


# Check every pivot while computing the complete rational inverse.
def inverse(diagonal, edges):
    """Full symmetric matrix, no tree recursion. Test pivots in index order."""
    size = len(diagonal)
    a = [[F(0)]*(size*2) for _ in range(size)]
    for i, d in enumerate(diagonal):
        a[i][i] = d
        a[i][i+size] = F(1)
    for i, k in edges:
        assert not a[i][k]
        a[i][k] = a[k][i] = F(-1)
    for i in range(size):
        pivot = a[i][i]
        assert pivot > 0
        a[i] = [x/pivot for x in a[i]]
        for k in range(size):
            if k != i and a[k][i]:
                a[k] = [x-a[k][i]*y for x, y in zip(a[k], a[i])]
    return [row[size:] for row in a]


# Compute the scalar upper bound and the original matrix quantity on one vertex.
def check(s, b, j, L, u):
    n, a, h = b-1, b+s, b+s+1
    n0, n1 = n*a, h*(b-2)+1
    tangent = (L-a*(2*b-L)/b**2)/n
    if s < 0:
        w = F(8, 15*b)+n*(L-b)/9
        common = (n0*tangent-1)/h
        m = F(b+1, b)
        T = 2*m-m*m*u[-1]
        centers = (L-T-u[0]+j*(u[1]-1+(5*T-3)/(2*n0-3)), F(0))
        leaves = (u[0], *u[2:-1])
        eta = F(0)
    else:
        w = F(13-b, 100)+(L-b)/2
        mu = tangent+(F(1, 20) if b == 5 else F(1, 2*n0))/n1
        common = (b-2)*mu
        ix = PERM[b]
        assert sorted(ix) == list(range(1, 2*n+1))
        reserve = int(ix.index(2*n) == b-3)
        assert ix.index(2*n) <= b-3
        values = (*u[1:-1], mu)
        order = [values[i-1] for i in ix]
        centers = (sum(order[:b-3]), order[b-3])
        leaves = order[b-2:]
        eta = F(1, n1-1)
    assert w > 0 and len(leaves) == b
    S = w*(1-eta/2)*(F(1,h)+F(1,h-1))/2
    R = L+S-common
    D = [L-v for v in centers]
    diagonal = [*D, *(R-v for v in leaves), *([R]*(h-b))]
    edges = [(0, 1)]
    V = [F(0), F(0)]
    W = F(0)
    for i, weight in enumerate(leaves):
        center = int(i >= (3+s)//2)
        p = 1/(R-weight)
        assert p > 0
        if s > 0 and i in (0, 2):
            z = 1/(R-p)
            assert z > 0
            f, g, t = z, z*z*(1+p*p), p+z*(1+p*p)
            mid = b+2+i//2
            edges.extend([(center, mid), (mid, i+2)])
        else:
            f, g, t = p, p*p, p
            edges.append((center, i+2))
        D[center] -= f
        V[center] += g
        W += t
    d = D[0]*D[1]-1
    assert min(D) > 0 and d > 0
    P = W+(D[0]*V[1]+D[1]*V[0])/d
    X = inverse(diagonal, edges)
    N = range(2, h+2)
    assert P == sum(X[i][i] for i in N)
    score = exact = (S*P)**2
    if s > 0:
        o = 1-reserve
        Q = D[o]/d
        Z = W+V[o]/D[o]
        assert Q == X[reserve][reserve]
        assert Q*(P-Z) == sum(X[i][reserve]**2 for i in N)
        score += w*w/n1*((Q-P/h)**2+2*Q*Z/h)
        B = [F(-1 if i == reserve else 0) for i in range(2)] + [F(1,h)]*h
        extra = sum(x*x*B[i]*B[k] for i,row in enumerate(X) for k,x in enumerate(row))
        assert extra >= 0
        exact += w*w/n1*extra
    assert 0 < exact <= score < F(LIMIT[s][b-4], 1000)
    return score, exact


# Loop over sign, b, j when applicable, both endpoints and all vertices.
def main():
    for s in (-1, 1):
        total = 0
        for b in (4, 5, 6):
            rows = {}
            for j in range(2 if s < 0 else 1):
                for L in (F(b), F(ENDS[s][b-4])):
                    for u in (minus(b, j, L) if s < 0 else plus(b, L)):
                        assert (j, L, u) not in rows
                        rows[j, L, u] = check(s, b, j, L, u)
            total += len(rows)
            (j, L, _), (bound, _) = max(rows.items(), key=lambda pair: pair[1][0])
            exact = max(v[1] for v in rows.values())
            upper = -(bound.numerator*(-1000000)//bound.denominator)
            assert bound < F(upper, 1000000) < F(LIMIT[s][b-4], 1000)
            print(f"s={s:+} b={b} vertices={len(rows)} upper={upper}/1000000 "
                  f"< {LIMIT[s][b-4]}/1000 at j={j} lambda={L}")
        assert total == (132 if s < 0 else 124)
        print(f"s={s:+} total={total}")


main()

# -----------------------------------------------------------------------------
# %% [13/14] C4 | Supplementary calculation | Vertex construction
# Notebook cell 26
# Reconstruct the same vertices in consecutive differences. Verify the cut signs
# and the vertex counts. Store diagonal data by (s,b,lambda) in groups for the
# next block.

from fractions import Fraction as Q
from itertools import product

# Construct simplex tips and cut the crossing edges using the two slacks F and G.
def slices(s, b, j, L):
    k = b - 1
    m = 1 + Q(1, b - (s+1)//2)
    dim = 2*k-1 if s == 1 else b+1

    def data(x):
        if s == 1:
            # Chain t, alpha_1,...,alpha_{k-1}, beta_1,...,beta_k.
            heights = [sum(x[i:]) for i in range(2*k)]
            base = (L-sum(heights[:k]))/k
            chain = tuple(base+z for z in heights)
            t, q = chain[0], chain[k]
            r = L-sum(chain[k:])
            F = L/b+Q(3, 4)*(1-r)-q
            G = t-2*m+m*m*r
            return F, G, r, (L, *chain[1:])
        W, *gaps = x
        # Chain zeta, beta_1,...,beta_k, r.
        heights = [sum(gaps[i:]) for i in range(b)]
        r = (L-sum(heights))/(b+1)
        z, *betas = (r+v for v in heights)
        T = 2*m-m*m*r
        A = W+(T+1-2*r if j else z)
        F = L-T-(b-j-1)*A-j*(1+m*(z-r))
        G = A-r if j else Q(1)  # j=0 already gives A >= z >= r.
        return F, G, r, (L, A, z, *betas)

    zero = (Q(0),)*dim
    F0 = data(zero)[0]
    assert F0 > 0
    rays = [zero]
    for i in range(dim):
        unit = tuple(Q(i == u) for u in range(dim))
        cost = F0-data(unit)[0]
        assert cost > 0
        tip = tuple(F0*t/cost for t in unit)
        assert data(tip)[0] == 0
        rays.append(tip)
    for x in rays:
        assert 0 <= data(x)[2] <= 1
    plus = [i for i, x in enumerate(rays) if data(x)[1] > 0]
    minus = [i for i, x in enumerate(rays) if data(x)[1] < 0]
    assert len(plus)+len(minus) == len(rays)
    if s == 1:
        assert plus == list(range(1, k+1))
    else:
        assert minus == ([0, 2] if j else [])
    vertices = [rays[i] for i in plus]
    for i, l in product(plus, minus):
        x, y = rays[i], rays[l]
        a, c = data(x)[1], -data(y)[1]
        z = tuple((c*u+a*v)/(a+c) for u, v in zip(x, y))
        assert data(z)[1] == 0
        vertices.append(z)
    out = []
    for x in vertices:
        F, G, r, pt = data(x)
        assert min(*x, F, G, r, 1-r) >= 0
        out.append(pt)
    assert len(set(out)) == len(out) == (k*b if s == 1 else 3*b if j else b+2)
    return out


# Recover the loads, common weight and reserve center for each vertex.
def matrix_data(s, b, j, x):
    L = x[0]
    a = b+s
    D = a+1
    n0 = a*(b-1)
    n1 = D*(b-2)+1
    q = (L-a*(2*b-L)/b**2)/(b-1)
    if s == 1:
        w = Q(13-b, 100)+(L-b)/2
        mu = q+(Q(1, 20) if b == 5 else Q(1, 2*n0))/n1
        # Indices from the manuscript are one-based.
        ix = {4: [1, 6, 3, 5, 2, 4],
              5: [1, 8, 7, 3, 6, 2, 4, 5],
              6: [5, 9, 10, 1, 2, 4, 3, 6, 7, 8]}[b]
        assert sorted(ix) == list(range(1, 2*b-1))
        ct = ix[:b-3]
        assert len({i < b-1 for i in ct if i != 2*b-2}) <= 1
        v = [(*x, mu)[i] for i in ix]
        loads = [sum(v[:b-3]), *v[b-3:], Q(0), Q(0)]
        center = int(ix.index(2*b-2) == b-3)
        assert ix.index(2*b-2) <= b-3
        mean = (b-2)*mu
    else:
        w = Q(8, 15*b)+(b-1)*(L-b)/9
        A, zeta, *be = x[1:]
        r = L-zeta-sum(be)
        m = Q(b+1, b)
        T = 2*m-m*m*r
        top = L-T-A+j*(zeta-1+(5*T-3)/(2*n0-3))
        loads = [top, Q(0), A, *be]
        mean = (n0*q-1)/D
        center = None
    assert w > 0 and len(loads) == D+2
    for i in range(2, D+2):
        loads[i] += mean
    return tuple(loads), w, center


groups={}
points={}
for s in (-1,1):
    for b in (4,5,6):
        end=Q((['3.8729','4.8989','5.916'] if s<0 else ['4.124','5.10','6.084'])[b-4])
        for j in range(1+(s<0)):
            pts={}
            for L in (Q(b),end):
                for x in slices(s,b,j,L):
                    row=matrix_data(s,b,j,x)
                    pts[x]=row
                    groups.setdefault((s,b,L),[]).append(row)
            points[s,b,j]=pts
counts=[len(p) for p in points.values()]
assert counts==[12,24,14,30,16,36,24,40,60]
print("Vertices by (sign, b, j):",{k:len(v) for k,v in points.items()})

# -----------------------------------------------------------------------------
# %% [14/14] C4 | Supplementary calculation | Group means
# Notebook cell 28
# Use the 12 group means from the grouped data. Check the matrix comparison first.
# Evaluate each remaining vertex directly. The bound 49/50 applies to this second
# test alone. Verify coverage before printing the final success message.

from math import isqrt

def tree(s,b):
    h=b+1+s
    parent=[None,0,0]+[1]*(b-1)
    if s==1:
        parent[2],parent[4]=h,h+1
        parent[3]=0
        parent.extend([0,1])
    order=[*range(2,h+2),1]
    return parent,order

def dominates(d,diag_R,gamma,parent,order):
    # M - gamma R has constant edge entry -(1-gamma).
    a=[x-gamma*y for x,y in zip(d,diag_R)]
    edge2=(1-gamma)**2
    for i in order:
        if a[i]<=0:
            return False
        a[parent[i]]-=edge2/a[i]
    return a[0]>0

# Differentiate the pivot recurrence to evaluate both traces, including the
# variance contribution when present.
def moment(d,parent,order,sigma,B,var):
    p=list(d)
    u=[0,0]+[sigma]*(len(p)-2)
    v=list(B)
    z=[0]*len(p)
    tr=extra=0
    for i in order+[0]:
        assert p[i]>0
        inv=1/p[i]
        tr+=u[i]*inv
        if var:
            extra+=(v[i]*inv)**2+2*z[i]*inv
        if i:
            j=parent[i]
            p[j]-=inv
            sq=inv**2
            u[j]+=u[i]*sq
            if var:
                v[j]+=v[i]*sq
                z[j]+=(z[i]+v[i]**2*inv)*sq
    return tr**2+var*extra

# Compare to the mean via a rational gamma. If a pivot test fails, evaluate the
# original matrix directly.
def compare(s,b,L,rows):
    # All rows share the tree, w, E_C and the variance bound.
    h=b+1+s
    parent,order=tree(s,b)
    w,=set(row[1] for row in rows)
    assert w>0
    n1=h*(b-2)+1
    eta=Q(1,n1-1) if s==1 else Q(0)
    sigma=(1-eta/2)*w*(Q(1,h)+Q(1,h-1))/2
    B=[0,0]+[Q(1,h)]*h
    if s==1:
        centers={row[2] for row in rows}
        center,=centers
        B[center]=-1
    var=w*w/n1 if s==1 else 0
    diag=[tuple(L-a+(sigma if i>=2 else 0) for i,a in enumerate(load))
          for load,_,_ in rows]
    diag_R=tuple(sum(column)/len(diag) for column in zip(*diag))
    def full(d):
        return moment(d,parent,order,sigma,B,var)
    bound=Q(49,50)
    phi_R=full(diag_R)
    assert 0<phi_R<bound
    gamma=Q(1+isqrt((10**6*phi_R)//bound),1000)
    assert 0<gamma<1 and phi_R<gamma*gamma*bound
    direct=[full(d) for d in diag if not dominates(d,diag_R,gamma,parent,order)]
    assert all(0<y<bound for y in direct)
    return len(diag)-len(direct),len(direct),max([phi_R/gamma**2]+direct)

total=direct=0
for (s,b,L),rows in sorted(groups.items()):
    n,m,upper=compare(s,b,L,rows)
    assert n+m==len(rows)
    total+=n
    direct+=m
    print(f"s={s:+d}, b={b}, lambda={float(L):.4f}   dominated {n:2d}   direct {m:2d}   bound {float(upper):.9f}")
assert len(groups)==12 and total+direct==256
print("Dominated:",total,"Direct:",direct,"Means:",len(groups))
assert (total,direct)==(168,88)
print("All checks passed.")
