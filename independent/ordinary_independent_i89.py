"""Independent finite C1 verification, round 89. Python 3.9+, no -O.

Adapted from ordinary_independent_i67.py. Generate all original 82 rows
before grouping. On each resulting interval enumerate the old radical
bounds, then compute every k-dependent expression at the common L.
Take the worst value separately for each bound. In particular, the old
three-term J correction, not the endpoint shortcut, defines z0.
Cross-check the endpoint formulas against these enumerations afterwards.

run() returns (d,a,b,D,u,v) -> (t0,trace,score,derivative,w0). No primary
verifier is imported or read. Trace uses the split neighbor bound and
quadratic interpolation at -1, 0, 1. All minima have rational enclosures.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


if not __debug__:
    raise RuntimeError("Run without -O. Assertions are part of this verifier.")


def root(x, up=False):
    """Adjacent four-place bounds, checked by exact squaring."""
    step = Q(1, 10000)
    x = Q(x)
    low = isqrt((10000**2 * x.numerator) // x.denominator) * step
    assert 0 <= low and low**2 <= x < (low + step)**2
    if up and low**2 < x:
        return low + step
    return low


def targets(d, a, b, D, k):
    # beta >= gain + slope*V. The variance ceiling is constant.
    i = d + 1 - D
    slope = 0
    if D == b and d >= 6:
        assert k >= 1 and i in (0, 1)
        # At i=1, (5D+14)/(10D) decreases with D. For D>=8 the
        # unchanged analytic lower bound .675 suffices.
        gain = Q(5*D + 14, 10*D) if i else Q(27, 40)
        assert gain == (Q(1, 2) + Q(7, 5*D) if i else Q(".675"))
        assert d < 8 or gain <= Q(".675")
        phi, cap = Q(3, 50), Q(21*(D-1), 50*D**3)
    elif d >= 7 or (i and d==6):
        assert D == a
        if i:
            gain, phi, factor = ".60", ".07", ".046"
        else:
            gain, phi, factor = ".55", ".03", ".046"
        cap = Q(factor) * (D - 1) / D**3
    elif d >= 5:
        gain, phi, cap = {
            (5, 1, False): (".668", ".077", Q(".112")**2),
            (5, 0, False): (".59", ".045", ".009"),
            (5, 1, True): (".58", ".10", ".00235"),
            (5, 0, True): (".39", ".041", ".0022"),
            (6, 0, True): (".46", ".039", ".0012"),
        }[d, i, D == a]
    elif D == 3:
        gain, phi, cap, slope = ".34", ".34", ".008", 40
    elif D == 4 and k:
        gain, phi, cap, slope = ".34", ".16", ".0064", 60
    elif D == 4:
        gain, phi, cap, slope = ".46", ".16", ".002", 140
    else:
        assert (a, b) == (5, 4)
        gain, phi, cap, slope = ".25", ".06", ".0064", 10
    return Q(gain), Q(phi), Q(cap), slope


def envelopes(d, a, b, D, ks):
    """Enumerate old expressions over one interval of positive k.

    At fixed L, the max term in the abbreviated contrast increases by
    at most two per step. Hence z0 increases by at least 1-2/L > 0.
    The slopes of cp and cq are 2-1/L and -1/L. Both density endpoints
    increase with k, while H is nonincreasing. The function
    k + int(ell > k) can stay fixed for one step but cannot decrease.
    """
    s = a - b
    lower, upper = [], []
    for k in ks:
        t, j = k + (s < 0), k + (s > 0)
        assert 1 <= k < b and j == t + s
        lo = (b - t + root((b - t)**2 + 4*a*t)) / 2
        hi = (b - j + root((b - j)**2 + 4*a*j, True)) / 2
        assert d <= lo < hi <= d+1
        assert lo**2 - (b - t)*lo <= a*t and hi**2 - (b - j)*hi >= a*j
        lower.append(lo)
        upper.append(hi)
    L, U = min(lower), max(upper)
    assert (L, U) == ((lower[0], upper[-1]) if s > 0 else (lower[-1], upper[0]))
    zs, ps, qs, mins, maxs, dens, hs = [], [], [], [], [], [], []
    for k in ks:
        J = Q(k*(b-k-1), k+1)
        # a*x-J*x/(1-x) <= a-3m for x=j/a and m=min(J,a/4).
        # Difference: (a-4m)(1-x)+(J-m)x/(1-x)+m(1-2x)^2/(1-x).
        m = min(J, Q(a, 4))
        bound = max(k+s, a-3*m)
        assert 0 <= 4*m <= a and m <= J
        assert bound == max(k+s, Q(a, 4), a-3*J) and 0 < bound <= a
        t = k + (s < 0)
        zs.append((L*(L + 2*k - t) - bound)/L)
        ps.append(L + 2*k - (b+k)/L)
        qs.append(L - 2 - (a+k)/L + 2*a/L**2)
        mins.append(Q(k, a+k))
        maxs.append(Q(k+1, a+k+1))
        dens.append(mins[-1] if D == a else 1 - maxs[-1])
        hs.append(L + max(0, b-k-2))
        # For k<=b-2, (k+1)(3J-b+k)=(2k-1)(b-k)-3k >= 0.
        # Use b-k>=2 for k>=2 and b-1>=3 for k=1.
        if k < b-1:
            assert 3*J >= b-k
        else:
            assert J == 0
        assert bound == max(k+s+(k==b-1), Q(a, 4))
    u, v = ks[0], ks[-1]
    z0, cp, cq = min(zs), min(ps), min(qs)
    pmin, pmax = min(mins), max(maxs)
    density, H = min(dens), min(hs)
    assert all(x < y for x, y in zip(zs, zs[1:]))
    assert z0 == L+u-(s<0)-max(u+s+(u==b-1), Q(a,4))/L
    assert cp == ps[0] and cq == qs[-1] and cp > cq > 0 and z0 > 0
    assert pmin == mins[0] and pmax == maxs[-1]
    assert density == (Q(u, a+u) if D == a else Q(a, a+v+1))
    assert H == hs[-1] and H >= L
    return L, U, z0, cp, cq, pmin, pmax, density, H


def verify(d, a, b, D, k, khi):
    assert 0 <= k <= khi < b and (k > 0 or khi == 0)
    ks = range(k, khi+1)
    s, i, h = a - b, d + 1 - D, D - 1
    N = (D + 2 * (2*i - 1)) + (D + (2*i - 1)) - 2
    assert N == 2*d - 3 + 4*i
    chi, R = 1 + (D == b), b - (D == a)
    budgets = []  # (pi0, Delta0, Theta)
    if k:
        L, U, z0, cp, cq, pmin, pmax, density, H = envelopes(d, a, b, D, ks)
        err = 1/(2*L**2*z0**2)
        # The range of the squared normalized entries is at most span.
        # At s>0 bound the two row types separately and maximize over pi.
        # At s<0 the case wS>1 satisfies a*(wS^2-1)<=1-wP^2,
        # by wP >= a/nu and wS-1=(1-wP)/(nu+y). Then q<=ap cancels the gain.
        scale = 1/(2*L**2)
        span = (1 + 1/z0)**2 - 1
        if s > 0:
            assert (1+1/(L*z0))**2 <= 1+span/L
            average = max(p*(1+span)+(1-p)*(1+span/L) for p in (pmin,pmax))
        else:
            assert L > a and pmin >= Q(1, a+1)
            average = Q(1)
        e0 = scale*span
        assert e0 == err*(2*z0+1) and e0 >= err*(z0+1)
        cp, cq = cp-e0, cq-e0
        assert cp > cq > 0
        kap = 1 + Q(1,4)/z0 + err
        budgets.append((density, 0, average/min(4*L**2, 2*H**2)))
        C, F = 0, 0
    else:
        # Exact rational window. Certify the endpoint signs of u(g+u)-s
        # on the branch u > -1, and the shift u+.125 (u/b)^2 < s/g.
        radius = Q(".21")
        assert radius*(b+1-radius) > 1
        assert Q(".125")/b**2 < Q(1, 2*b)
        L = b + Q(s, (2*b if s > 0 else b+1) + s*radius)
        U = b + Q(s, (b+1 if s > 0 else 2*b))
        assert max(Q(15,4), d) <= L < U <= d+1
        for g in (b+1, 2*b):
            left, right = s/(g+s*radius), Q(s,g)
            assert -radius < left < right < radius
            assert left*(g+left) < s < right*(g+right)
            assert L <= b+left and b+right <= U
        if b >= 7:
            assert max(abs(U-b), abs(L-b)) < Q(1,b)
            if s > 0:
                assert L-b > Q(".49")/b
            else:
                assert U <= b-Q(1,2*b)
        z0 = Q(d)
        H = L + 1
        cq = L * (1 - 2/H - a/H**2)
        assert cq > 0
        e0 = Q(".125")/(b*H**2)
        kap = 1 + Q(a, b*(a+1)**2) + e0/b
        eta = Q(".125") * (1 + Q(s == 1, b))**2
        K, v = (U+1)**2*(U+b-1)/2, Q(9,20)*b
        C = (2*v*(b*(a+3)) + a*v**2)/K
        F = (2*v + b)/K
        for x in (0, b-1):
            rho = a + 1 + Q(a*x, b)
            assert 3*rho > 2*Q(a, b)*(H+x)
            budgets.append((1/rho, a*(2*v*x - v*v)/(K*rho), eta/(H+x)**2))

    gain, phi, cap, slope = targets(d, a, b, D, k)
    assert all(targets(d, a, b, D, j) == (gain, phi, cap, slope) for j in ks)
    beta = gain
    z = z0 + (1-i)*(1 - (chi-1)/L)
    assert k or z == a
    # One coordinate minus the mean is at most (D-1)/D times the span.
    # In the residual the same functional has Euclidean norm sqrt(h/D).
    # The SD of the original list costs only half the span.
    span_N = 1/L**(2-chi) if k else Q(0)
    sd = span_N/2
    tau = sd/z
    w = root(cap) - tau
    assert w > 0 and z > 0
    c0 = 1 + (i + (1-i)*(chi-1)/L)/z + root(D, True)*w
    varrho = D * (z*w)**2 / c0
    om = chi/(L+1)
    alpha = max(0, 2*N + 2 - 3*(L+1))
    costs = [(chi/varrho, 0), (L/(L-1), 0),
             ((R-1)/cq, 2*om/cq)]
    for ell in range(b - s if D == a else 1):
        if D == a:
            # Enumerate both sides of the possible jump at ell = k.
            least = min(j + (ell > j) for j in ks)
            assert least == k + (ell > k)
            cred = z0 + i + least - ell - (b-s-ell)/L - e0
            den = cq + max(cred, 0)**2/U
        else:
            assert D == b and k > 0 and ell == 0
            den = cp
        costs.append(((N*R - (k != 0) - (R-1)*ell)/den, om*alpha/den))

    cut = []
    margin = Q(1, 100)
    for (density, delta, th), (cst, coef) in product(budgets, costs):
        # Multiply P-M-.01 and Q+N' by the positive density scale th.
        assert th > 0 and density/th-cst > margin
        cut.append((kap*om - delta + th*coef)/(density - th*(cst+margin)))
    T = max(cut)
    assert T > 0
    score = min((density + (delta - kap*om)/T)/th - (cst + coef/T)
                for (density, delta, th), (cst, coef) in product(budgets, costs))
    if k==0:
        assert T > C
        for density,delta,th in budgets:
            assert T*density + delta - kap*om > F*(U+b)**2*th
    diff = 1 - 2/(L+1)**2 - T/D
    assert score == margin and diff > 0

    def trace(x):
        y = tau + x*w
        fixed = Q(D-1, D)*span_N/z
        assert fixed == Q(2*h, D)*tau
        loss = T * ((1-x*x)*L/D + fixed + root(h, True)*x*w)
        return L * (1-2/(L+1)) - loss - h*(beta + slope*y**2)

    const = trace(0)
    lin = (trace(1) - trace(-1))/2
    quad = (trace(1) + trace(-1))/2 - const
    assert quad > 0
    gap = trace(-lin/(2*quad))
    assert gap > Q(".006")

    omega = U/D - 1/(U+1)
    pivot = max(omega/2, beta)
    vg = phi - pivot*(omega-pivot)/(D-2)
    assert vg > 0 and vg**2 > phi*cap/h
    return T, gap, score, diff, w


def legacy_rows():
    """Original domain, before any grouping."""
    rows = set()
    for d in range(3, 8):
        for a, b in ((d, d+1), (d+1, d)):
            if b < 4:
                continue
            for k in range(1 if d == 3 else b):
                for D in ((a, b) if d >= 5 and k else (a,)):
                    rows.add((d, a, b, D, k))
    assert len(rows) == 82
    assert [sum(r[0] == j for r in rows) for j in range(3, 8)] == [1, 9, 20, 24, 28]
    for i, count in enumerate((13, 11)):
        selected = [r for r in rows if r[0] >= 6 and r[2] == r[3] and r[0]+1-r[3] == i]
        assert len(selected) == count
    assert Q(1, 2) + Q(7, 5*8) == Q(".675")
    return rows


def intervals():
    # Classify each old row, keeping (d,a,b,D) fixed. Each bucket must
    # be contiguous, disjoint from all others, and all old rows covered.
    original = legacy_rows()
    buckets = {}
    for d, a, b, D, j in sorted(original):
        if j == 0:
            label = 'zero'
        elif D == a:
            label = 'first' if j == 1 else 'rest'
        elif d == 7:
            label = 'all'
        elif j > 3:
            label = 'last'
        elif d == 5 and j == 1:
            label = 'first'
        else:
            label = 'middle'
        buckets.setdefault((d, a, b, D, label), []).append(j)
    groups, seen = [], set()
    for (d, a, b, D, _), ids in buckets.items():
        u, v = min(ids), max(ids)
        assert ids == list(range(u, v+1))
        piece = {(d, a, b, D, j) for j in range(u, v+1)}
        assert seen.isdisjoint(piece)
        seen.update(piece)
        groups.append((d, a, b, D, u, v))
    assert seen == original and len(groups) == 37
    assert sum(g[4] == 0 for g in groups) == 9
    assert sum(g[4] > 0 and g[1] == g[3] for g in groups) == 16
    assert sum(g[4] > 0 and g[2] == g[3] for g in groups) == 12
    return sorted(groups)


def run():
    rows = {g: verify(*g) for g in intervals()}
    print("Verified 37 disjoint intervals (9+16+12) covering all 82 original rows.")
    print("Keys (d,a,b,D,u,v). Per-k evaluation at common L and U.")
    print("All P-M > 1/100, all T > 0, every minimum score equals 1/100.")
    for j, name in enumerate(("trace", "score", "derivative", "w0"), 1):
        arg = min(rows, key=lambda x: rows[x][j])
        value = rows[arg][j]
        digits = 15
        floor = int(value * 10**digits)
        bounds = f"[0.{floor:015d}, 0.{floor+1:015d}]"
        assert Q(floor, 10**digits) <= value < Q(floor+1, 10**digits) <= 1
        print(f"Minimum {name} in {bounds} at {arg}.")
    return rows


if __name__ == "__main__":
    run()
