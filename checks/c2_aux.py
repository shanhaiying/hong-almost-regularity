"""C2. Scalar checks for the three-vertex exchange."""
import sympy as sp
from sympy.polys.rings import ring

QQ = sp.QQ

def require_three(ok, *where):
    if not ok:
        raise ValueError(*where)

def q(value):
    require_three(isinstance(value, (str, int)), "not a rational literal", value)
    return QQ.convert(sp.Rational(value))

def reduction_identities():
    """Rational identities preceding the matrix test.  The row-sum hypotheses
    and the graph-theoretic existence of the reassignments are inputs."""
    u, W, f, zeta, r, j, k, diff, p = sp.symbols("u W f zeta r j k diff p")
    z, N, t0 = zeta*W, 1/u, u/W
    for eps in (1, -1):
        h, lam = N+eps*f, N+eps*zeta
        e, T, H = -eps*t0, 1-eps*t0, W-eps*u
        R0, mu = 1/T, lam*u
        # Exterior counts: A,C receive a total lambda-T+p*(1+e*k).
        # Their difference is p+eps*j-r+e*diff.
        gB = R0+p*(1+e*k)-p-mu
        gAC = 2*lam-(lam-T+p*(1+e*k))-(2-p)-mu*(N-1)
        gdiff = -(p+eps*j-r+e*diff)+p-mu*r
        total = (f-zeta)/t0-1
        alpha = (total+k)/h
        mean = j/t0+z*r-(1+eps*j-r)*alpha
        Q = 1+(eps*(f-1)-1)*u
        kmin = ((f-1)*W-z+u*R0)/Q
        gap = (z+kmin-R0-(W+(1-eps)*u-1)*R0)*Q*H
        lower = ((f-2)*W**2*(T-u+u*zeta*T) if eps == 1
                 else (f-2)*W*H+f*u*H*(W-z)+f*W*u*u)
        for name, identity in {
            "A sum": T+(h-1)+e*total-lam,
            "A capacity": u*(h-1-total)-(1+z-f*H),
            "B average": R0+(h-eps-1)*(1+e*kmin)-lam,
            "Y lower": gap-lower,
            "gB": gB-e*(z-R0+p*k),
            "gamma": gAC+gB-e**2/T,
            "gA-gC": gdiff-e*(j/t0+z*r-diff),
            "alpha": h*(alpha+z)-(f*mu/t0-1+k),
            "mean D": mean-((alpha+z)*(r+j*N/f)-alpha+j*(1-k)/f),
        }.items():
            require_three(sp.cancel(identity) == 0, name, eps)

def scalar_three():
    """Scalar bounds. Decimals are terminating rationals."""
    require_three(8*(7+q(".14"))**2 < 9*7**2, "wide degree sum")
    require_three(3*q(".382")-q(".382")**2 > 1, "R-T<1")
    require_three((5+q(".478"))**2 > 30 and 7*(1-2*q(".53"))+q(".53")**2 < 0
            and 6*(1-2*q(".53"))+q(".53")**2 < 0, "b quotient")
    require_three(q(".14")*9 < q(".1")*7*q("1.86"), "wide z>-.1")
    # Positive cap, the negative broken-line comparison and its two corners.
    require_three((1+QQ(1,3))*QQ(2,3)==QQ(8,9) and QQ(1,6)-QQ(9,8)==-QQ(23,24),"b+ upper")
    require_three(q("1.47")/(1-QQ(2,7))<q("2.06"),"b- upper")
    require_three(QQ(5,12)+q("3.12")/7<1 and q(".53")/q("1.47")+q("2.06")/7<1,"b- plane")
    require_three(QQ(1,12)-q(".9")/9+q("1.7")/81==QQ(7,1620) and q(".9")>q("3.4")/9,"m=3")
    require_three(QQ(12,45)<QQ(1,3) and (1-QQ(3,9))/2==QQ(1,3),"m=3 breakpoint")
    require_three(QQ(1,2)+QQ(7,5*7)==q(".70") and QQ(1,2)+QQ(7,5*8)<q(".68"), "b+ tail")
    # Paired nonforward moments at b=7. The remaining bounds improve with b.
    tn,z,xi=q(".43"),q("6.85"),q("7.86")
    require_three(49>4*7+7+6/tn and QQ(6,7)-q("2.05")/(tn*xi)>q(".25")>q(".24")>QQ(5,21),"N count")
    require_three(7*(1+1/xi)/(2*z)<q(".576") and 1/z+q("2.65")/(2*z*xi)<q(".25"),"N radius")
    require_three(tn*(1+1/z+7/(16*z*z*xi*xi))<q(".493") and q(".493")+1/(49*xi)<q(".496"),"N trace")
    k,p=q(".61"),q(".496")
    diff=q(".018")-p*(1-(k+p)/6)/30
    require_three(6/(8+QQ(1,7))-QQ(6,49)>k and diff>0 and diff**2>q(".018")*(q(".576")/7)**2/6,"N variance")
    # For f>=3 the ordinary case at D=a, sign +, is maximal at D=7.
    d = sp.Symbol("d")
    gap = sp.Poly(80*(d+7)*(2*(d+7)+5)-133*(d+8)*(d+10), d)
    require_three(min(gap.all_coeffs()) >= 0 and QQ(80,133)<QQ(2,3), "large f")
    require_three(QQ(1, 5)+QQ(1, 7)<QQ(3,8) and QQ(3,8)<1-QQ(3,7), "odd f")
    # A nonzero j requires f>=3, so use the strict upper bound 80/133.
    require_three(QQ(80,133)+QQ(1,3)<1, "ordinary centers")
    # The even alternating sum uses the extra lower bound kappa on all four terms.
    require_three(1>=q(".53")-QQ(1,2) and QQ(1,2)==1-QQ(1,2),"six: common lower bound")
    for iota in (0,1):
        for D in (5,6,7):
            for sig in (-1,1):
                count = D + 2*sig - 1 + iota
                require_three((2*iota-1)*(count%2)==iota-((D-1)%2),"alternation")
    # The new two-case peak bound follows by convexity in the text.
    require_three(QQ(1,2)+QQ(1,20)==q(".55") and 2<(QQ(3,2)-QQ(45,600))**2, "small peak")
    require_three(QQ(8,5)-1==q(".6") and QQ(1,2)+QQ(1,45)<q(".6"), "large peak")
    require_three(q(".012544") == q(".112")**2, "N=5 variance")
    require_three(2+sp.sqrt(8)<sp.Rational("4.83") and
                  QQ(75,4)<QQ(13,3)**2, "D4 and D5")
    require_three(18<(QQ(15,4)+QQ(1,2))**2 and QQ(15,4)**2<QQ(128,9),
                  "degree two: steep and final exchange")
    require_three(QQ(98,3)<QQ(35,6)**2,"minimum degree four")
    require_three(q(".46")>q(".34") and 140>60 and q(".002")<q(".0064"),"D4 lower")
    require_three(QQ(1,9)<1/(8+q(".21")) and 29>(2*QQ(37,9)-3)**2,"D5 defect")
    require_three((QQ(1,9)+QQ(1,2))/3==QQ(11,54)>QQ(3,16),"D5 maximum")
    require_three(QQ(1,2)-QQ(27**2,37*64)>QQ(3,16) and
                  QQ(3,4)+QQ(3,4)==QQ(3,2),"D5 minimum")
    require_three(QQ(2,9)+QQ(2,3)>QQ(3,4) and 2-1-QQ(2,3)==QQ(1,3),"D5 imbalance")
    require_three(QQ(8,45)-QQ(10,37)+QQ(5,72)<0<QQ(2,15)-QQ(1,8),"D5 signs")

reduction_identities()
scalar_three()
print("C2a  Row sums and scalar bounds verified.")
