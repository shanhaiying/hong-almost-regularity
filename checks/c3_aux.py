"""C3. Scalar checks for the four-vertex exchange."""
from fractions import Fraction as Q
from itertools import combinations, product

class box_Rejection(Exception):
    pass

def box_require(ok, detail):
    if not ok:
        raise box_Rejection(detail)

def tail_quadratic(a,b,c,start):
    # a*(start+n)^2+b*(start+n)+c, n>=0.
    return min(a,2*a*start+b,a*start*start+b*start+c) > 0

def radial_constants():
    b,l=7,6
    box_require(1-Q(1,b)-Q(1,l)>0, 'first z')
    box_require(Q(2,b)+Q(1,b**2)+Q(2*(b+2),b*l)<(1-Q(1,b*l))**2, 'Delta')
    box_require(Q(b*b+b+2,12*b*b)<Q('.1') and b<l*l, 'first mu')
    box_require(4*b+3<12*b, 'large xi')
    box_require(tail_quadratic(1,-5,-2,7) and tail_quadratic(4,-18,-9,7),
                'concavity endpoints')
    J=(1+Q(1,b))/(12*(1-Q(1,b*(l-1))))
    box_require(J/l<Q('.1') and J*(1+Q(2,b*b))<1,'deep mu')
    # The two subtracted coefficients decrease with b>=4 for each sign.
    for s,lower in [(1,Q(1)),(-1,Q(15,16))]:
        k=4+s
        box_require(lower-Q("1.6")*(3*k-s)/36>=Q(3,8), "X^2")
        box_require(2*lower-Q("3.2")*(k+1)/12>=Q(".4"), "XY")
    aa=Q(3,8)-Q(".27")*Q(17,16)**2
    cc=Q(15,16)-Q(".27")*Q(21,16)**2
    cross=Q(".4")-2*Q(".27")*Q(17*21,16**2)
    box_require(aa>0 and 4*aa*cc>cross**2,"positive binary form")
    box_require(Q(".125")*25/(16*4**3)<Q(".004"),"energy loss")
    box_require(Q(".27")-Q(".004")>Q(".26")>2*Q(".1"),"B>2bM")
    box_require(Q(7,6)**2*Q('.1')*(Q(7,6)+Q('.42')/b)<Q('.42')**2, 'D_c')
    return {'bB_lower':Q('.26')}

def price_constants():
    """Assuming priority and the forward donor estimates."""
    b,T = 7,Q('1.68')
    box_require(1/Q('.618')-Q('.618')>1, 'drop endpoint')
    box_require(2*Q('.68')>1,'common neighbors')
    chi=Q(1,2)
    for j in [0,1]:
        # The lower bound minus b increases with T and b for T>=1.68.
        per = T-1/T+j*(1-1/T)
        box_require(per>1 and (1+j)/T+(b-1-j)*per>b+Q('.073'), 'rise endpoint')
    box_require((b-Q('.073'))/(b+1)>Q('.42'), 'positive v_i')
    box_require(Q('.42')*(b+1)/b==Q('.48'), 'center norm')
    box_require(2*Q('.48')**2<Q('.68')**2, 'block range')
    # The two smallest entries differ by at most one.
    # Each term of the loss decreases: (b-1)/b^4 decreases for b>=7.
    rest = 1-Q('.073')/b-1/(b+1-Q('.073'))-Q('.825')
    box_require(rest>0 and rest**2>(b-1)*Q('.00022') and Q('.825')>Q('.662'),
            'trace obstruction')

    return dict(chi_upper=chi, trace_square_slack=rest**2-(b-1)*Q(".00022"))

def box_bounds():
    box_require(Q(".073")*8/(7*Q("1.073")) < Q(".078"), "negative d0")
    box_require(Q(".073")/Q("1.073") < Q(".07"), "positive d0")
    # H=b-1. Both gaps attain the minimum at H=6.
    box_require(1+Q('.073')+Q('.646')<Q('1.72') and 1+Q('.662')<Q('1.72'),'uniform price')
    for slope,intercept in ((Q('.755'),Q(0)), (Q('.953'),Q('1.19'))):
        # Multiply the gap by H+2 and shift H=6+x. Check each coefficient.
        a=1-slope
        b=intercept-Q('1.72')
        box_require(min(a,14*a+b,48*a+8*b+2)>=0,'uniform floor')
    box_require(Q('1.19')*Q('1.68')<2 and Q('.953')-2*Q('.099')==Q('.755'),'kink')
    box_require(Q('.98')**2<1-Q(1,49) and 1/Q('1.98')+Q(7,12*41**2)<Q('.51'),'weight ratio')
    for cap,excess in ((Q(9,7),Q(2)),(Q('1.07'),Q('.51'))):
        box_require(excess*Q('.099')<=cap-1,'joint cap')
    return dict(variance="0.018", beta="max(.755,.953-2 chi)")


def layouts(b):
    """All sizes up to the interchange of positions 1 and 4, for either sign."""
    ans=set()
    m,r=divmod(b-1,3)
    l,w=divmod(b+1,3)
    for a,c in product(combinations(range(3),r),combinations(range(3),w)):
        if r*w and not set(a).intersection(c): continue
        i,j,k=[b-m-l-int(q in a)-int(q in c)-int(q==1) for q in range(3)]
        box_require(i+j+k==b-1 and j>=1 and min(i,k)>=2, "layout")
        ans.add((min(i,k),j,max(i,k)))
    box_require(len(ans)==(3 if b%3==0 else 2),'count of size triples')
    return sorted(ans)

G1={'radial':radial_constants(),'prices':price_constants(),'bounds':box_bounds()}
for b in range(7,13):
    ref=(2,1,2)
    for sizes in layouts(b):assert all(a>=r for a,r in zip(sizes,ref))
    assert layouts(b+3)==[tuple(x+1 for x in row) for row in layouts(b)]
    print('C3a  b =', b, ', admissible group-count triples (k_1, k_3, k_4):', layouts(b))
