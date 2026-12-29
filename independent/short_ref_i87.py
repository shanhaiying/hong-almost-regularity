"""Independent short-range matrix checks retained from reference_i80.py."""
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path
import runpy

import sympy as sp

Q = sp.Rational
X, W, Z = axes = sp.symbols("X W Z")
# W denotes the local unit coordinate except before the short substitution.
zero = sp.Poly(0, *axes, domain=sp.QQ)
one = zero + 1
x = sp.Poly(X, *axes, domain=sp.QQ)


def check(claim, *context):
    if not claim:
        raise ValueError(context)


def encode(poly):
    return tuple(sorted((idx, str(q)) for idx, q in poly.terms() if q))


def decode(data):
    return sp.Poly.from_dict({pos: Q(c) for pos,c in data}, *axes, domain=sp.QQ)


def at(poly, point):
    return poly.eval(dict(zip(axes, point)))


def positive_scale(poly, tail):
    """Multiaffine factors are positive, allowing X=0 only on the tail."""
    check(not poly.is_zero and max(poly.degree_list()) <= 1, 'factor', poly)
    for point in product((0, 1), repeat=3):
        q = at(poly, point)
        check(q > 0 or (tail and not point[0] and q == 0), 'factor', point, q)


def short_inputs(row, mod):
    """Recreate the small-degree ranges and all budget and face constants."""
    group = row.group
    j, c, w = (mod[name] for name in ('J', 'C', 'W'))
    # D, sign, defect endpoints, beta0, beta slope, phi, Vmax, shift.
    table = {
        'D3': (3,1,'1/8','5/24','.34',40,'.34','.008','.584'),
        'D4L': (4,1,'.10','1','.34',60,'.16','.0064','.400'),
        'D4<': (4,1,'.10','1','.46',140,'.16','.002','.400'),
        'D4>': (4,1,'.17','1','.34',60,'.16','.0064','.400'),
        'D5': (5,-1,'1/9','1/3','.25',10,'.06','.0064','.245'),
    }
    D,s,lo,hi,b,slope,phi,v,a = map(Q, table[group])
    rho = w/(w-s/D)
    if D == 3:
        r = lo if row.name=='r1/8' else hi
        y = (1-r)*w-rho
        delta = 1-r*w-rho/3
    elif D == 4:
        y = w-3*rho/4 if group=='D4L' else (1-lo)*w+1-rho
        delta = (y+rho-2 if row.name.endswith('d0') else (1-lo)*w)
    else:
        left = row.name.startswith('k0/')
        y = (Q(2,3)*w+Q(3,16) if left else Q(8,9)*w+Q(1,2))-rho
        delta = -Q(1,2) if row.name.endswith('d0') else Q(1,2)
    upper = Q(31,96) if D==3 else Q('.382') if D==4 else Q(1)
    lower = {3:Q(9,40), 4:(1+lo)/6, 5:Q(10,27)}[int(D)]
    actual = (row.sign, row.iota, row.u, row.w, row.left, row.right,
              row.beta, row.phi, row.V, row.rphi, row.y, row.delta)
    target = (s, int(D!=3), 1/D, int(D==4)/D, lower, upper,
              b+slope*v*j, phi, v*j, a, y, delta)
    for i,(left,right) in enumerate(zip(actual,target)):
        check(sp.cancel(left-right)==0, group, row.name, 'short data', i)


def determinant(M):
    """Six permutation terms. Rows and columns use the original graph order."""
    return sum((M[0][j]*(M[1][(j+1)%3]*M[2][(j+2)%3]
                        -M[1][(j+2)%3]*M[2][(j+1)%3]) for j in range(3)), zero)


def pencil(mode, s, u, w, B, Y, d, budget, shift, tau):
    """A = u*B*H and S = u*B*Sigma, built from edges and row sums."""
    l = ((one-u+w)*Q(1,2), u, (one-u-w)*Q(1,2))
    Bsum = u**3
    middle = -s*u**2*Y
    skew = -s*u**2*d
    row_sums = ((Bsum-middle+skew)*Q(1,2), middle,
                (Bsum-middle-skew)*Q(1,2))
    cut = (1,0,-1) if mode else (-Q(1,2),1,-Q(1,2))
    A = [[zero for _ in l] for _ in l]
    S = [[zero for _ in l] for _ in l]
    for i in range(3):
        for j in range(i):
            off = -budget*l[i]*l[j] - Bsum*cut[i]*cut[j]*Q(1,4)
            if (j,i)==(mode,2):
                off -= u*B
            A[i][j] = A[j][i] = off
            S[i][j] = S[j][i] = B*(tau-shift)*l[i]*l[j]
    for i in range(3):
        A[i][i] = row_sums[i]-sum(A[i],zero)
        S[i][i] = B*tau*l[i]-sum(S[i],zero)
    check(sum(l,zero)==one, 'scaled counts')
    return A,S


def polynomial(A,S,u):
    # Jacobi's formula as a column replacement identity is valid even if
    # S is singular. No division of a rational function by det(S) occurs.
    detA = determinant(A)
    detS = determinant(S)
    mixed = zero
    for j in range(3):
        M = [[(A if c==j else S)[i][c] for c in range(3)] for i in range(3)]
        mixed += determinant(M)
    P = (4*(detA-mixed-2*detS)).exquo(u**4)
    return P


def lower(P, W0, h, tail, sub):
    check(not P.is_zero, 'zero polynomial')
    for f in (W0,h):
        check(f.total_degree()>0,'constant factor')
        while True:
            q,rem = P.div(f)
            if not rem.is_zero:
                break
            check(P==q*f, 'exact cancellation')
            P = q
    if sub is not None:
        n = P.degree(W)
        # Homogenize each monomial before setting W = 1/(D*epsilon).
        powers = [sub**j for j in range(n+1)]
        P = sum((sp.Poly.from_dict({(i,0,k):a},*axes,domain=sp.QQ)*powers[n-j]
                 for (i,j,k),a in P.terms()),zero)
    if tail:
        P=P.exquo(x**min(i for (i,j,k),a in P.terms() if a))
    return P


def prove(P,tail):
    """Subtract one basis element at a time. Axes are in reverse order."""
    degrees = P.degree_list()
    data = P.as_dict()
    for axis in (2,1,0):
        n = degrees[axis]
        fibres = defaultdict(dict)
        for pos,c in data.items():
            fibres[pos[:axis]+pos[axis+1:]][pos[axis]]=c
        data = {}
        for base,col in fibres.items():
            row = [col.get(i,sp.S.Zero) for i in range(n+1)]
            for j in range(n+1):
                c = row[j]
                if not c:
                    continue
                data[base[:axis]+(j,)+base[axis:]]=c
                m = min(2,n-j)
                for h in range(m+1):
                    row[j+h] -= c*(-1)**h*comb(m,h)
            check(not any(row),'nonzero remainder')
    check(min(data.values())>=0,'negative entry')
    for pt in product(*((0,n) for n in degrees)):
        if not tail or pt[0]==degrees[0]:
            check(data.get(pt,0)>0,'zero at corner',pt)
    size = (degrees[0]+1)*(degrees[1]+1)*(degrees[2]+1)
    return sp.Poly.from_dict(data,*axes,domain=sp.QQ),size


def common_bound(row, raw, s, u, w, R, Y, d, Jb, rt, tau, v0):
    """Validate the lost sign explicitly. Only the selected bound is certified.

    The unscaled difference is
      D(delta)-D(-delta)=delta*((1-beta*w)*theta*y + e*w*psi*V/V_D).
    Our scaled pencil has p(1)-p'(1) multiplied by 4*psi**3/u,
    so the multiplier on D is 4*psi**2*u. Here d=h*delta, Y=h*y.
    """
    h = R-s*u
    B = R*h
    delta = row.delta
    check(d == h*delta,'scaled direction')
    opposite = polynomial(*pencil(1,s,u,w,B,Y,-d,Jb,rt,tau),u)
    beta = Jb.exquo(B)
    factor = 4*B**2*u
    principal = (factor.exquo(R))*(one-beta*w)*Y*delta
    error = -factor*s*u*w*h*v0*delta
    check(raw-opposite == principal+error, 'odd term',row.group,row.name)
    if row.group=='D5':
        # W is the physical reciprocal variable before substitution.
        # A convex quadratic at the lower face and a positive quadratic
        # with negative discriminant at the upper face fix the sign of y.
        check(w.is_zero and error.is_zero and abs(delta)==Q(1,2),'D5 contrast')
        a,b,c = (Y.coeff_monomial(W**i) for i in [2,1,0])
        check(Y.as_expr()==a*W**2+b*W+c and a>0,'D5 quadratic')
        if delta>0:
            check(row.name=='k0/d1','D5 lower')
            check(max(a*t*t+b*t+c for t in (row.u/row.right,row.u/row.left)) < 0,
                  'D5 lower sign')
        else:
            check(row.name=='k1/d0' and b*b<4*a*c,'D5 upper sign')
        return raw
    raise ValueError('Expected a D=5 comparison')


def certify():
    mod=runpy.run_path(str(Path(__file__).with_name('domains_i71.py')))
    rows=[r for r in mod['domains']() if r.group.startswith('D') and
          (r.group!='D5' or r.name in ('k0/d1','k1/d0'))]
    mod['check_low_scalars']()
    results = {}
    boxes = Counter()
    equality = Counter()
    contrasts = Counter()
    omitted = Counter()
    negative = Counter()
    for row in rows:
        g,record = key = mod['independent_record'](row)
        tail = row.group.startswith('tail')
        short = row.group.startswith('D')
        if short:
            short_inputs(row,mod)
        boxes[g, record[:6]+record[7:]] += 1
        p,s,u,w,R,Y,d,Jb,phi,rt,v0,*extra = map(decode,record)
        check(p==one*row.iota and s==one*row.sign,'switch')
        check(len(extra)==int(short),'substitution')
        check(rt==one*row.rphi and phi==one*row.phi and row.rphi>0,'shift')
        check((1000*row.rphi).is_integer and
              (row.rphi-Q(1,1000))**2<row.phi<=row.rphi**2,'ceiling')
        if row.phi==row.rphi**2:
            equality[g]+=1
        sub = extra[0] if short else None
        h = R-s*u
        B = R*h
        tau = (v0*u**3).exquo(rt)
        for factor in (u,one-u+w,one-u-w,one-u):
            positive_scale(factor,tail)
        if short:
            check(R==sp.Poly(W,*axes,domain=sp.QQ),'short dummy W')
            positive_scale(sub,False)
            positive_scale(one-s*u*sub,False)
            check(at(tau,(0,0,0))==0,'zero variance')
        else:
            positive_scale(R,tail)
            positive_scale(h,tail)
        check(not v0.is_zero and min(v0.coeffs())>=0,'variance')
        A,S = pencil(row.iota,s,u,w,B,Y,d,Jb,rt,tau)
        raw = polynomial(A,S,u)
        if row.group=='D5':
            raw = common_bound(row,raw,s,u,w,R,Y,d,Jb,rt,tau,v0)
            contrasts[g]+=1
        check(key not in results,'duplicate face',g,row.name)
        bound,size = prove(lower(raw,R,h,tail,sub),tail)
        results[key] = {'raw':encode(raw),'lower':encode(bound),
                        'size':size}
    check(len(rows)==len(results)==10 and len(boxes)==7,'cardinality')
    check(equality==Counter({'N4':6}) and contrasts==Counter({'N5':2}),'boundary')
    check(sum(r['size'] for r in results.values())==171,'positions')
    return results
