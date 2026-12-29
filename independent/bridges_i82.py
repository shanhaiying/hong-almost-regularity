"""Exact local checks for distant-root bridge counts and the old/new f4 tests.
Run python -B research/verification/bridges_i82.py. No project imports.
Graph inputs and the Hall argument are proved in the accompanying text.
"""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Assertions required")

def price(b,s,x):
    return (x-(b+s)/x)/(b-1)

def weight(b,s,x):
    return (Q(8,15*b)+(b-1)*(x-b)/9 if s<0 else
            Q(13-b,100)+(x-b)/2)

# Separation, distance and bridge losses.
for b in (4,5,6):
    l=b-1
    assert l*l//(b+1)==b-3
    assert 4*(l-1)<b*l
    for s in (-1,1):
        n=(b+s)*l
        cap=b+1 if s<0 else (b*b+1)//2
        D=l*(2*b-s-2)-Q(3,2)
        assert D>=l*(b-s)
        for inv in ([Q(1,cap),Q(0)] if b==5 else [Q(1,cap)]):
            c=1-2*inv+D-l*(b-s)
            assert c>0 and c-l*(b-3)-1>=b-3
        assert n-(2 if s==1 else 1)==(b+1+s)*(b-2)+int(s==1)
    print("b",b,"distance/bridge losses and new slots checked")

# b=5, shallow, both signs. The interval ends include directed rounding.
for s,lo,hi in ((-1,Q("4.8989"),Q("4.9626")),(1,Q("5.0393"),Q("5.10"))):
    width=weight(5,s,hi if s<0 else lo)
    u0,u1=price(5,s,lo)-width,price(5,s,hi)+width
    assert Q(".86")<u0 and u1<Q("1.13")
    assert min(abs(lo-5),abs(hi-5))>Q(".0369")
    print("bridge s",s,"u bounded by",float(u0),float(u1))
assert Q(".0369")*((1+Q("4.8989"))*Q(".86")-1)>Q(".14")

# s=-1, scalar bounds at the two shallow endpoints and the deep upper end.
gaps=[]
for b,lo,L in [(4,"3.8729",".0571"),(5,"4.8989",".0376"),(6,"5.916",".0265")]:
    lo,L=Q(lo),Q(L)
    l=b-1
    n=l*l
    G=1+1/(n+Q(".3"))
    assert (b-1/G)*(b-l/G)-b==(1-1/G)*(l/(n+Q("1.3"))-Q(".3"))<0
    assert Q(1,b*l)<1-1/G and Q(1,b*b+2)>(G-1)/2
    assert Q(8,15)*(1+Q(b-1,b*b))>Q(l,9)
    for x in (lo,b-L+Q(1,8*b**4),Q(b)):
        a=price(b,-1,x)
        W=weight(b,-1,x) if x<b else Q(5,4*b*b)
        assert W>0 and 1<a<G
        gap=n*(a-1)*(G-a)-b*(G-1)**2/4-W*W
        assert gap>Q(".00038")
        gaps.append((gap,b,x))
print("negative forbidden tests",len(gaps),"minimum (margin,b,lambda)",min(gaps))

# s=-1 b=5 at depth >=2. Old tangent check and new local row check.
U=Q(".01")
r=Q("7.54983")
T=Q("1.0738")
assert r*r<57 and 8/(15-r)>T
assert 8*(3-5/r)/(15-r)**2*(1-Q(1,300))>Q(".33")
assert (Q(".0238")+Q(".62")*U)**2/Q("1.0771")>U/12
assert Q(".62")*U<Q(".0238")
assert Q(1,27)**2>Q(1,1200) and Q(1,8*5**4)==Q(".0002")
assert (1+Q(4,25))/4==Q(".29") and Q("1.05")==price(5,-1,Q(5))
assert 4-(5-2/T)*(5-4/T)==Q(619,28826161)>0
assert Q(".29")*U<Q(".0236") and 5-T<4
d=T-Q("1.05")+Q(".29")*U
row=d*d/Q("1.08")+(d-Q(".0002"))**2/4-U/12
assert row==Q(37,16000000)>0
print("special fourth rational product gap",4-(5-2/T)*(5-4/T))
print("special fourth Cauchy gap at u=.01",row)

# Preferred single-square revision. 0 < x=mu_* <= min(omega/12,1/1200).
X=Q(1,1200)
d=Q(".0238")
c=Q("3.4")
assert Q(".29")-Q(1,25*12)-c/12==Q(1,300)>0
assert d>c*X
gap=(d+c*X)**2*(1/T+Q(1,4))-X
assert gap==Q(88594969,19328400000000)>0
assert (d+c*X)**2*Q("1.18")>X and 1/T+Q(1,4)>Q("1.18")
print("single-square Cauchy gap at x=1/1200",gap)

# s=+1: all multiplicities in Hall and finite bridge cutoff.
for b in (4,5,6):
    n=b*b-1
    cap=(b*b+1)//2
    assert 2*(cap-1)<=n
    allowance=Q(1,20) if b==5 else Q(1,2*n)
    assert allowance*n>=Q(1,2)
    for M in range(1,b+1):
        q=n-M-(b-M)*(b-1)-1
        assert q==(b-2)*(M+1)
        assert q-M*(b+1-M)==(M-1)*(M-2)+b-4>=0
        assert M*(b+1-M)>=2
assert 2*Q(".05")**2 < 4*(Q(1,27)-Q(".0004"))**2
assert 2*Q(".05")**2 < (Q("1.98")/27)**2
print("all 15 Hall multiplicities and the b=5 deep exception passed")
