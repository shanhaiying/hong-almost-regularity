"""C1. Grouped contrast and projected row estimates for the selection of a vertex."""
from fractions import Fraction as F
from math import isqrt


def down(x, p=4):
    return F(x * 10**p // 1, 10**p)


def root(x, up=False, p=4):
    a = isqrt(x * 10**(2*p) // 1)
    return F(a + int(up and a*a < x * 10**(2*p)), 10**p)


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


def check(d, s, k, chi, khi):
    tag = (d, s, k, chi, khi)
    a, b = d + int(s > 0), d + int(s < 0)
    D = a if chi == 1 else b
    i, h = d+1-D, D-1
    N = 2*d-3+4*i
    C = slope_loss = 0

    def require(ok, *details):
        if not ok:
            raise ArithmeticError(tag, *details)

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
    if k:
        budgets=[(density/pressure, kap*omega/pressure)]
    else:
        budgets=[]
        for x in (0,b-1):
            pi=F(b,b*(a+1)+a*x)
            f=(L+1+x)**2/eta
            budgets.append((pi*f,(kap*omega-a*(2*v*x-v*v)*pi/K)*f))
    margin=F(1,100)
    require(all(P>m0+margin for P,Q in budgets for m0,n0 in terms),"slope")
    T=max((Q+n0)/(P-m0-margin) for P,Q in budgets for m0,n0 in terms)
    require(T>0)
    require(all((P-m0)*T > Q+n0 for P,Q in budgets for m0,n0 in terms),"score")
    require(T > 0 and m*T > v2 and 1-2/(L+1)**2-T/D > 0,"der",T)
    gap = A-(m+p)*T-(q*T+u)**2/(4*(m*T-v2))
    require(gap > F('.006'), "gap", T,gap)
    if not k:
        G = min(P-Q/T for P,Q in budgets)
        require(T>C and G*T>slope_loss,"internal correction",T-C,G*T-slope_loss)
    return T,gap,min(P-m0-(Q+n0)/T for P,Q in budgets for m0,n0 in terms)

def intervals():
    for d in range(3,8):
        for s in (-1,1):
            b=d+int(s<0)
            if b<4:continue
            yield d,s,0,1,0
            if d==3:continue
            yield d,s,1,1,1
            yield d,s,2,1,b-1
            if d>=5:
                cuts={5:[1,2,4,b],6:[1,4,b],7:[1,b]}[d]
                for l,r in zip(cuts,cuts[1:]):
                    yield d,s,l,2,r-1

def run():
    expected={(d,s,k,chi) for d in range(3,8) for s in (1,-1)
              if d+int(s<0)>=4
              for k in range(d+int(s<0) if d>=4 else 1)
              for chi in range(1,2+int(k>0 and d>=5))}
    if len(expected)!=82:raise ArithmeticError("coverage")
    keys=list(intervals())
    expanded=[(d,s,k,c) for d,s,u,c,v in keys for k in range(u,v+1)]
    if len(keys)!=37 or len(expanded)!=len(expected) or set(expanded)!=expected:
        raise ArithmeticError("interval partition")
    results={tag:check(*tag) for tag in keys}
    print("Exact intervals:",len(results),"covering",len(expected),"tuples")
    for idx,name in ((1,"trace"),(2,"score")):
        worst=min(results,key=lambda t:results[t][idx])
        gap=results[worst][idx]
        print("Minimum",name,"gap",worst,down(gap,9))
        if (idx==2 and gap!=F('.01')) or gap<=F('.006'):raise ArithmeticError(worst,name,gap)
    print("PASS")

if __name__=="__main__":
    run()


# Rational checks for the second-weight and column bounds.
def scalar_bounds():
    Q=F
    a=Q(43,35)
    assert 6*a*a-9*a+2<0 and 3*a/(3*a+2)>Q(11,17)
    assert 1+Q(66,289)<a
    assert 1/(Q(15,8)-Q(4,3))+Q(4,3)>3+Q(1,8)
    # Both rounding directions use the final constants from the ordinary proposition.
    v=Q('.06')
    assert (1+Q(".063")/2)*Q(6,5)<Q(5,4)
    assert Q('1.25')*(1+v/4)<2*(1-v)
    assert (1-4*v)*(1+v/4)<1-v
    assert Q(16,27)<Q('.78')**2
    # b>=4, g>=3, b-1>=g: for g>=4, g/4 >= 1.
    assert Q(3,4)*2==Q(3,2)>3-2
    v=Q(1,20)
    assert Q(1,4)/(4+Q(3,2))<v
    assert 1/(1-v*v)-Q(1,4)<Q('.76')
    assert Q('.76')*Q('1.25')**2/(2*(1-v))==Q(5,8)
    assert Q(1)/Q('.94')<Q(16,15)
    assert 1+Q('.06')/(2*Q('.78'))<Q(16,15)
    # Rounding on P, after factoring out the common prefactor.
    # At both bounds subtract A*t*(1-t)+B*(1+C*t)^2 from (1+t/k)^2.
    for h,f,x,omega,k,gap in [
        (2,5,Q(1),Q(1),6,Q(73,9888)),
        (3,2,Q(5,6),Q(4,5),7,Q(4959,230000))]:
        A=f/(h*h*x*omega**2)
        B=8/(15*x)
        C=1/(h*omega)
        a,b,c=A-B*C*C+Q(1,k*k),Q(2,k)-A-2*B*C,1-B
        assert a>0 and c-b*b/(4*a)==gap>0
    print('Rounding on P: quadratic gaps 73/9888 and 4959/230000 verified.')
    print('Second-weight and three-class rounding estimates passed.')
scalar_bounds()
