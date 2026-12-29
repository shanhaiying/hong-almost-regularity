"""Independent domain generator for the direct C2 check, internal round 71.
The domains use physical y, delta, beta and V. Only independent_record
converts the result to the scaled coordinates of the primary program.
"""
from collections import Counter
from dataclasses import dataclass
from math import isqrt, comb, prod
from itertools import product
from fractions import Fraction
from functools import cache
import argparse
import sympy as sp

Q = sp.Rational
X, T, C, J, W = sp.symbols('X T C J W')
ONE = sp.Integer(1)


@dataclass(frozen=True)
class Domain:
    group: str
    name: str
    sign: int
    iota: int
    u: sp.Expr
    beta: sp.Expr
    phi: sp.Expr
    V: sp.Expr
    rphi: sp.Expr
    w: sp.Expr
    left: sp.Expr
    right: sp.Expr
    y: sp.Expr
    delta: sp.Expr

    def scale(self):
        return self.left + T*(self.right-self.left)

    def at(self, expr):
        v = self.scale()
        if self.group.startswith('D'):
            v = self.u/v
        return sp.sympify(expr).subs(W, v)

    @cache
    def entries(self):
        """Return sign, switch, u, W, w, beta, phi, V, rphi, y, delta."""
        return tuple(self.at(x) for x in (
            self.sign, self.iota, self.u, W, self.w, self.beta, self.phi,
            self.V, self.rphi, self.y, self.delta))


def require(ok, *context):
    if not ok:
        raise ValueError(context)


def nonnegative(expr):
    # Endpoints suffice for the affine bounds in X.
    p = sp.Poly(sp.sympify(expr), X, domain=sp.QQ)
    require(p.degree() <= 1, 'not affine', expr)
    return min(p.eval(0), p.eval(1)) >= 0


def smaller(a, b):
    if nonnegative(b-a):
        return a
    require(nonnegative(a-b), 'crossing', a, b)
    return b


def ceil_root(phi):
    x = sp.sympify(phi).subs(J, 1) * 10**6
    j = isqrt(int(sp.floor(x)))
    return Q(j + (1 if j*j < x else 0), 1000)


def point(group, name, s, mode, u, budget, w, bounds, y, delta):
    lo, hi = bounds
    require(nonnegative(hi-lo) and sp.expand(hi-lo) != 0, 'empty W interval', group, bounds)
    require(nonnegative(lo-s*u) and sp.expand(lo-s*u)!=0,
            'h0 may be nonpositive', group, bounds)
    for c in (0,1):
        for eps in (-1,1):
            # Positive outer counts for both endpoints of the count interval.
            scale = sp.sympify(1-u+eps*w).subs(C,c)
            require(min(scale.subs(X,x) for x in (0,1))>0,'counts',group,name)
    beta, phi, V = budget
    return Domain(group, name, s, mode, u, beta, phi, V, ceil_root(phi),
                  w, lo, hi, y, delta)


def budget_large(role, sign, u):
    # V_D=(D-1)/D^3
    if role == 'b':
        beta, phi, scale = '.675', '.06', '.42'
    else:
        beta, phi = ('.60', '.06') if sign > 0 else ('.55', '.03')
        scale = '.046'
    gain = (Q(1,2)+7*u/5) if role=='b' and sign==1 else Q(beta)
    return gain, Q(phi), Q(scale)*(1-u)*u*u


def budget_mid(role, sign, d):
    # Columns d=5,6, indexed by the edge orientation.
    data = {
        ('a', 1): (('.58', '.100', '.00235'), ('.60', '.094', '.0012')),
        ('a',-1): (('.39', '.041', '.0022'), ('.46', '.039', '.0012')),
        ('b', 1): (('.668', '.077', '.012544'),),
        ('b',-1): (('.59', '.045', '.009'),),
    }
    return tuple(map(Q, data[role,sign][d-5]))


def ordinary(role, s, d=None):
    """priority-ordinary and d>=5 short-drop. None denotes the infinite tail."""
    tail = d is None
    D = (7 + int(role=='a' and s<0) - int(role=='b' and s>0)) if tail else d + int(s < 0)
    u = X/D if tail else Q(1,D)
    group = ('tail' if tail else str(d)) + role + ('+' if s > 0 else '-')
    budget = budget_large(role,s,u) if tail else budget_mid(role,s,d)
    cap = ONE if role == 'a' else Q('.53')
    if tail and role=='b' and s>0:cap=Q(1,2)
    if s > 0 and d == 6 and role == 'a':
        cap = Q('.93')
    if role == 'b' and not tail:
        if s < 0:
            cap = Q('.53')
        elif d == 5:
            cap = Q('.478')
    rho = Q(2,3) if s > 0 else ONE
    h = W-s*u
    inv = W/h
    Wmin = u/(Q('.382') if s > 0 else ONE)
    Wmax = (1+2*s*u)/(2-cap)       # 2h <= 1+cap W
    cut = rho/cap                   # z* changes formula here
    corner = (1+rho)/2+s*u          # 2h = 1+rho
    parity = (D-1) % 2

    # Both faces run over the full interval of W.
    if nonnegative(Wmax-cut) and sp.expand(Wmax-cut) != 0:
        require(role == 'a', group, 'unexpected iota zero')
        require(nonnegative(cut-Wmin), group, 'W lower')
        faces = [('zHi', (cut,Wmax), cap*W)]
        faces.append(('zLo', (cut,Wmax),rho))
        for face, bounds, z in faces:
            ell=2*C-1 if (tail or parity) else 0
            yield point(group, f'0/{face}', s, 0, u, budget,ell*u,bounds,z-inv,1+ell*z)
    else:
        require(nonnegative(cut-Wmax), group, 'ambiguous switch')

    end = smaller(Wmax,corner)
    if s>0:
        Z = rho if role=='a' else cap*W
        product_bound = (Z*h).subs(W,end).expand()
        require(all(i>=0 for i in sp.Poly(product_bound,X).all_coeffs()),'product monotonicity')
        M = product_bound.subs(X,1)
        require(M>Q(3,10),'product maximum',group,M)
        top=Z*(1-u/M)
    else:
        top=Q('0.6')*W
    if not tail:
        w=parity*u
        for index,Y in enumerate(((W+(1-s)*u-1)*inv,top)):
            for j,e in enumerate((parity*(cap-Q(1,2))*W-1,parity*cap*W)):
                yield point(group, f'1/{index}/d{j}',s,1,u,budget,w,(Wmin,end),Y,e)
        return
    if s>0:
        w=(C-1)*(1-u)/3+C*Q(3,8)
        Y=top
        for e in [-ONE,ONE]:
            yield point(group,f'1/lower/{e}',s,1,u,budget,w,(Wmin,end),(W-1)*inv,e)
            yield point(group,f'1/upper/{e}',s,1,u,budget,w,(Wmin,end),Y,e)
        return
    for m in (2,3):
        U=u if m==2 else X/9
        dom=budget_large(role,s,U)
        right=(1-m*U)/(m-cap)
        count=U*C if m==2 else (C-1)*(1-U)/3+C*Q(3,8)
        Y=((m-1)*W+(Q(7,4) if m==2 else 2)*U-1)*W/(W+U)
        for e in [-ONE,ONE]:yield point(group,f'1/{m}/lower/{e}',s,1,U,dom,count,(U,right),Y,e)
        blend=(W-U)/(right-U)
        if m==2 and role=='a':
            Y=3*W/5
        else:
            Y=cap*W+(blend*U+(1-blend)*5*W/12)/(W+U)
        for e in [-ONE,ONE]:yield point(group,f'1/{m}/slope/{e}',s,1,U,dom,count,(U,right),Y,e)


def check_low_scalars():
    """Exact comparisons for the short graph ranges. No determinant is used."""
    e, m = sp.symbols('e m', positive=True)
    # For sigma=+1 and forward failing, lambda-b < -1/g, g<=2b.
    require(4-Q(91,24) == Q(5,24) and 1/Q(8) < Q(5,24), 'D3 defect')
    require(1-1/Q(10) == Q('.90') and (2+Q('.83'))**2 > 8, 'D4 defect')
    require((4+Q(1,3))**2 > Q(75,4), 'D5 defect')
    require(3*Q('.382')-Q('.382')**2 > 1, 'epsilon cutoff')
    # D3: m/epsilon + 1/(1-epsilon) >= (1+sqrt(m))^2.
    l = sp.symbols('l', positive=True)
    require(sp.cancel((l**2/e+1/(1-e)-(1+l)**2)*e*(1-e)
                      -(l*(1-e)-e)**2) == 0, 'minimum A')
    require(4*Q(1,8) > (Q(9,5)-1-Q(1,8))**2, 'lower A')
    require(sp.cancel((e*(3+4/(1-e))-(12*e-1))*(1-e)
                      -(1-3*e)**2) == 0, 'tangent')
    # D5: change the moved term when the maximum exceeds 1/2.
    require((3+sp.sqrt(29))/2>4+Q(1,9) and 1/(8+Q('.21'))>Q(1,9), 'D5 start')
    a = Q(10,27)
    p = Q(3,16)
    rho = 1/(1+e)
    require(sp.expand((1+e/2)**2-(1+e))==e**2/4, 'private test')
    require((Q(1,9)+Q(1,2))/3>p, 'moved maximum')
    require(1/((1+a)*(2+a)) < Q(1,2)-p, 'moved minimum')
    require(3*Q(1,3)/(1+Q(1,3)) + rho.subs(e,a) < Q(3,2), 'mean')
    require(Q(2,9)+Q(2,3)>Q(3,4), 'small maximum')
    require(sp.cancel((1+m)/e-1-(m/e+rho)-(1/e-1-rho)) == 0, 'D5 delta')
    require((1/e-1-rho).subs(e,Q(1,2))==Q(1,3), 'imbalance')
    y = (1-m)/5-e*rho+e*p
    require(sp.cancel(sp.diff(y,e)-p+rho**2)==0 and p<Q(1,4), 'decrease')
    require(y.subs({e:a,m:Q(1,9)})<0, 'left sign')
    require(sp.cancel(e*(rho-Q(1,2))-e*(1-e)/(2+2*e))==0 and
            (1-Q(1,3))/5>Q(1,8), 'right sign')


def low():
    """Relax epsilon independently before interpolating the remaining corners."""
    # D, b, group, defect limits, beta at V=0, slope, phi at V=0, Vmax
    records = (
        (3, 4, 'D3', Q(1,2*4), 4-Q(91,24), '.34', 40, '.34', '.008'),
        (4, 5, 'D4L', Q(1,10), ONE, '.34', 60, '.16', '.0064'),
        (4, 5, 'D4<', Q(1,2*5), ONE, '.46', 140, '.16', '.002'),
        (4, 5, 'D4>', 1-Q('.83'), ONE, '.34', 60, '.16', '.0064'),
        (5, 4, 'D5', Q(1,9), Q(1,3), '.25', 10, '.06', '.0064'),
    )
    for D, b, group, lo, hi, base, slope, phi0, vmax in records:
        s = b-D
        u = Q(1,D)
        d1 = D+2*s
        j1 = (D-1)%2
        p = int(D>3)
        bot = (1+lo)/d1
        top = (4-lo)/12 if D==3 else Q('.382') if s>0 else ONE
        for endpoint in (0,1):
            a,h = [v.subs(C,endpoint) for v in (bot,top)]
            require(0 < a < h and 1-s*h > 0, 'epsilon bounds', group)
        require(min(1-u+j1*u,1-u-j1*u)>0,'counts',group)
        V = Q(vmax)*J
        beta = Q(base)+slope*V
        phi = Q(phi0)
        rho = 1/(1-s*u/W)
        if D==3:
            for m in [lo,hi]:
                z = (1-m)*W
                A = m*D*W+rho
                yield Domain(group,'r'+str(m),s,p,u,beta,phi,V,ceil_root(phi),
                             j1*u,bot,top,z-rho,1-A/3)
        elif D==4:
            z = (1-lo)*W
            k = (lo*D*W+rho)/(d1-s-1) if group=='D4L' else ONE
            y = z-rho+k
            for index,delta in enumerate([y+rho-2,z]):
                yield Domain(group,f'k0/d{index}',s,p,u,beta,phi,V,ceil_root(phi),
                             j1*u,bot,top,y,delta)
        else:
            for i,(m,k) in enumerate([(hi,Q(3,16)),(lo,Q(1,2))]):
                z = (1-m)*W
                for j,delta in enumerate([-Q(1,2),Q(1,2)]):
                    yield Domain(group,f'k{i}/d{j}',s,p,u,beta,phi,V,ceil_root(phi),
                                 j1*u,bot,top,z-rho+p*k,delta)

def domains():
    for d in (None,5,6):
        for role in ('a','b'):
            for s in (1,-1):
                if role=='b' and d==6:continue
                yield from ordinary(role,s,d)
    yield from low()


def coeffs(e):
    p = sp.Poly(sp.cancel(sp.sympify(e).subs(J,X)), X,T,C, domain=sp.QQ)
    return tuple((pos,str(v)) for pos,v in sorted(p.terms()) if v)


def independent_record(row):
    # Match the published *interface* only after generating actual y, delta,
    # beta and V. A common interval variable for X and J is safe because
    # each row involves at most one of them.
    s,p,u,R,w,beta,phi,V,rt,y,delta = row.entries()
    require(not (any(z.has(X) for z in row.entries()) and
                 any(z.has(J) for z in row.entries())), 'X,J conflict')
    # For the D<=5 branches compare BOTH the raw W polynomials and the
    # reciprocal substitution B=D*epsilon. T has two separate meanings.
    g = row.group
    extra = ()
    if g.startswith('D'):
        R = T
        y,delta = [f.subs(W,T) for f in (row.y,row.delta)]
        extra = (row.scale()/u,)
        require(sp.cancel(row.at(W)*extra[0]-1)==0, 'bad reciprocal',g)
    h = R-s*u
    label = g[-2:] if g.startswith('tail') else 'N'+g[1] if g[0]=='D' else g[1]
    return label,tuple(coeffs(e) for e in (
        p,s,u,w,R,h*y,h*delta,beta*R*h,phi,rt,V/((1-u)*u*u),*extra))
