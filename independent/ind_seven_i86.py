"""Round 86. Independent rational checks for the seven-degree selection lemma.
Use b=7+t and certify the continuous tail by nonnegative polynomial coefficients.
No manuscript, other checker or precomputed data is read.
"""
import sympy as sp
from math import comb
Q = sp.Rational
t, y = sp.symbols("t y")
b = 7+t
H = b-1
nchecks = 0


def test(expr, key, equality=False, show=False):
    global nchecks
    nchecks += 1
    n,d = sp.fraction(sp.cancel(expr))
    if d.subs(t,0)<0:
        n,d = -n,-d
    for name,p,weak in (("numerator",n,equality),("denominator",d,False)):
        a = sp.Poly(p,t,domain=sp.QQ)
        if min(a.all_coeffs())<0 or (not weak and a.nth(0)<=0):
            raise ArithmeticError(key, name, a)
    if show:
        gap = sp.cancel(expr).subs(t,0)
        print(key, "b7",gap,"approx",f"{float(gap):.11g}")


def compact(poly, deg, tag):
    # Direct binomial expansion of (1+x)^deg P(x/(1+x)).
    p = sp.Poly(poly,y,domain=sp.QQ)
    if p.degree()!=deg:
        raise ArithmeticError(tag,p.degree())
    a = [sum(comb(deg-i,j-i)*p.nth(i) for i in range(j+1)) for j in range(deg+1)]
    print(tag,*a)
    test(min(a)-Q(".00006"),tag)


def spectral():
    # F. b*omega_b <= 7/(7+sqrt(48)) < .504.
    test(48-(7/Q(".504")-7)**2,"omega")
    e0 = 49/(41*b**2)
    test(Q(".073")-Q(".504")/b-e0**2/12,"lambda F")
    test(Q(".51")-Q(".504")-b*e0**2/12,"lambda F scaled")
    test(Q(".015")-Q(7,85)*Q(7,41)-e0**2/12,"F mean")
    for s in (-1,1):
        a = b+s
        nu = b if s==1 else b-Q(".072")
        test(nu-a/nu-Q(41,7),"z_star",equality=True)
        test(a+1+a*(b-1)/b-Q(85,7),"density",equality=True)
        test(Q(49,36)-b*(a+1)/(a*(b-1)),"density f",equality=True)
        for z in (0,1):
            test(nu**2-a+(nu+1)*b*z-(b/7)**2*(41+Q("55.3")*z),
                 "psi",equality=True)
    test(Q(".33")-(1+Q(7,41))**2+(1+Q(1,41))**2,"norm gap")
    test(Q("1.08")-(1+Q(1,41))**2-Q(".33")*Q(7,85),"norm n")
    test(Q(".16")-Q(".33")*e0**2/12,"r0 retained")
    # N.
    test(Q(".14")-1/(b+Q(".79")),"N lower")
    test(Q(".13")-1/(7+Q(".79")),"N b7 negative lower")
    test(Q("6.930")-7+Q(1,14),"N b7 negative upper")
    test(Q(".025")-(b-1)/b**3-1/(8*b**2*(b+Q(".86"))**2),"N mean")
    test(Q(1,6)-(1+1/b)**2/8,"N norm")


def score():
    h = Q(".27")+Q(".74")*y**2
    f = 1+Q(49,36)*y
    psi = 41+Q("55.3")*y
    ts = Q(".645")
    d = Q("2.03")/(Q("7.927")*ts)
    compact(h*h*(1-d*f)-Q(".027")*f,5,"F score")
    compact(Q(".00022")*psi**2-h*(h+1)-y*(1-y)-Q(".001"),4,"F second moment")
    for z in (0,1):
        test(b-Q(".072")+b*z-Q("1.95")*b*h.subs(y,z),"F xi/h")
        # Taking sqrt(7)<8/3 and extracting the factor (7/b)^2.
        test(Q(".05")*psi.subs(y,z)-1-Q(8,3)*h.subs(y,z),"F c0")
    test(Q(".001")-49/(12*41*b**3),"F displacement")
    test(2*(b+Q(".86"))-Q("1.95")*b,"N xi/h")
    test(2*Q("1.05")*Q("1.95")**2*b-4*b**2/(b-Q("3.3")),"credit")
    test(b*b-4*b-7-6/Q(".43"),"N count slack",show=True)
    test(Q(6,7)-Q("2.05")/((b+Q(".86"))*Q(".43"))-Q(".25"),"N score lhs",show=True)
    test(Q(".24")-2*Q("1.25")*4/(6*b),"N score rhs")
    test(Q(".15")-1/(b+Q(".86")),"N z")
    test(Q(".25")-(1+b/(4*(b+Q(".86"))))/(b-Q(".15")),"N c0")
    test(Q(".576")-b*(1+1/(b+Q(".86")))/(2*(b-Q(".15"))),"N rms slack",show=True)


def trace():
    e0 = 49/(41*b**2)
    for s in (-1,1):
        m = 1+e0*int(s>0)
        w = Q("1.01")*e0
        test(Q(".662")-Q(".016")*int(s<0)-Q(".645")*(m+b*w*w/4),
             "F product "+str(s),show=True)
    m = 1+1/(b-Q(".15"))
    w = 1/(2*(b-Q(".15"))*(b+Q(".86")))
    test(Q(".493")-Q(".43")*(m+b*w*w/4),"N product",show=True)
    test(Q(".016")-Q(".073")/(b*(b+Q(".927"))),"F excess")
    test(Q(".003")-Q(".14")/(b*(b+Q(".86"))),"N excess")
    base = H-Q("1.72")+2/(H+2)
    test(base-Q(".755")*H,"beta constant",equality=True,show=True)
    test(base-Q(".953")*H+Q("1.19"),"beta varying",show=True)
    for tag,p,k,delta,V in [
        ("F",Q(".662"),Q(".67"),Q(".073"),Q(".00022")*(7/b)**4),
        ("N",Q(".496"),Q(".61"),Q(1,7),(Q(".576")/b)**2)
    ]:
        test(Q(".42")*H/b**3-V,tag+" ordinary cap")
        test(H*(1/(b+1+delta)-delta/b)-k,tag+" K")
        test(H-k-2*p,tag+" increasing quadratic")
        A = p*(1-(k+p)/H)/(H*(H-1))
        test(-A.diff(t),tag+" joint monotone A")
        test(-(V/H).diff(t),tag+" joint monotone V")
        z = Q(".018")-A
        test(z,tag+" before squaring")
        test(z**2-Q(".018")*V/H,tag+" squared slack",show=True)


def uses():
    test((3*b)**2-8*(b+Q(".14"))**2,"priority degree")
    test(Q(".10")-Q(".14")*(1+2/b)/(2-Q(".14")),"priority z")
    test(Q(".755")-Q(1,2)-Q("1.4")/b,"priority b+")
    # Four vertices. theta>=1.68 would force a contradiction at j=0 or 1.
    theta = Q("1.68")
    for j in (0,1):
        test((1+j)/theta+(b-1-j)*(theta-1/theta+j*(1-1/theta))-b-Q(".073"),
             "positive e cap")
    test(2-Q("1.19")*theta,"beta hinge",show=True)
    test(Q(".07")-Q(".073")*(b-1)/(Q("1.073")*b),"rho positive")
    test(Q(2,7)-Q(".073")*(b+1)/(Q("1.073")*b),"rho negative")
    test(Q(".07")-Q(".51")*Q(".099"),"rho hinge+")
    test(Q(2,7)-2*Q(".099"),"rho hinge-")
    v = Q(".00022")*(7/b)**4
    diff = 1-Q(".073")/b-1/(b+Q(".927"))-Q(".825")
    test(diff,"connectivity")
    test(diff**2-H*v,"connectivity squared",show=True)
    test(Q(".135")**2-Q(".018"),"shift variance")
    test(2-2*Q(".68")-Q(".68")**2,"monotone shift")
    test(2-1/H-Q(11,6),"lower increment",equality=True)
    test(Q(".135")-Q(".00022")*7**4*6**4/(11**2*b*H),"shift V",show=True)


if __name__=="__main__":
    spectral()
    score()
    trace()
    uses()
    print("Passed rational sign checks",nchecks)

