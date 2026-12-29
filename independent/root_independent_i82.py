"""Round 82. Standalone rational arithmetic for the distant-root estimates.

Inputs are the constants in the proof. This script uses no other checker,
no generated data, no numerics, and no files. Run python -B root_independent_i82.py.
"""
from fractions import Fraction as F
from collections import Counter

checks = Counter()
gaps = {}


def require(tag, condition, *details):
    if not condition:
        raise ValueError(tag, *details)
    checks[tag] += 1


def less(tag, lhs, rhs):
    require(tag, lhs < rhs, b, s, lhs, rhs)
    delta = F(rhs - lhs)
    if tag not in gaps or delta < gaps[tag][0]:
        gaps[tag] = (delta, b, s)


def phi(t):
    return (t-a/t)/l


def omega_res(t):
    return t*((b+s*t)**2-a+(b+s*t+1))-1


def w(t):
    if s == 1:
        return F(13-b,100)+(t-b)/2
    return F(8,15*b)+l*(t-b)/9


def degree_scale(deep):
    if b==5 and deep:
        return F(0)
    threshold=b+1 if s==-1 else (b*b+1)//2
    if s==1:
        require('integer ceiling',2*(threshold-1)<b*b<=2*threshold)
    return F(1,threshold)


def check_count(deep):
    inv=degree_scale(deep)
    require('bridge threshold',inv>=0 and inv<=F(1,4))
    P=1-inv
    # Replace b_*/mu_*' by its strict lower bound D, then take n_-=1.
    loss=1-2*inv+D-l*(b-s)
    require('positive count slope',loss>0)
    require('integer J',loss-l*(b-3)-1>=b-3)
    less('saving',4*(l-1)*upper_z,1)
    return P


def upstream():
    require('D',D>=l*(b-s))
    less('omega1 bracket left',omega_res(L),0)
    less('omega1 bracket right',0,omega_res(L+F(1,10000)))
    less('omega1 tail',L+F(1,10000),F(1,b*b))
    # omega_b solves t*(2b+s*t)=1. Verify its strict cap.
    t=F(13,100)
    less('omega_b cap',1,t*(2*b+s*t))
    less('phi derivative',(1+F(a)/(V*V))/l,F(45,100))
    # E <= (8z/7)^2/8 and z<=1/(b*l).
    less('a0-y',F(45,100)*F(8,49)*upper_z,F(1,100))
    less('2 delta < y',F(2,100)*upper_z,1-upper_z)
    # Global lower bound on b*b_* used at greater depth (trial81 L1749-55).
    base=F(1) if s==1 else F(15,16)
    require('nu/b',V/b>=base)
    require('quadratic coefficients',
            base-F(8*(a*l-s),5*b*l*l)>=F(3,8)
            and 2*base-F(16*(a+1),5*b*l)>=F(2,5))
    xx=F(3,8)-F(27,100)*F(17,16)**2
    xy=F(2,5)-F(27,100)*2*F(17*21,16**2)
    yy=F(15,16)-F(27,100)*F(21,16)**2
    require('quadratic strict',xx>0 and 4*xx*yy>xy**2)
    require('linear normalization',(b+t)/b<=F(17,16) and (b+1+t)/b<=F(21,16))
    require('Delta bound',(a+1)*(1-upper_z)**2>=a)
    less('b budget tail',F(26,100),F(27,100)-F(25,128*b**3))
    require('b budget omega',F(26,100)>t)


def shallow():
    P=check_count(False)
    n0=b+s*L
    Y=phi(n0)
    Z=s*(1-Y)
    H=max(0,(F(a)/n0)**2+a-(a+1)*Y**2)/Y**2
    if s==-1:
        require('negative H',H==0 and Y>1)
    less('Z lower',0,Z)
    less('Z upper',Z,F(1,b*b))
    C=(a*b+1+H)/(12*P)
    less('high gamma',(a+1+F(a*l,2)+H)/8,P*C)
    less('C count',C,4)
    less('C variance',C,(V+2)/2)
    # The two partial derivatives of the b_* lower bound on nu>=V, xi>=1.
    less('nu derivative',0,3*V**2-(a+1))
    less('xi derivative',0,2*V**2-2*(a+1))
    base=V**3-(a*l-s)-(a+1)*(2+V-b)-H/8
    less('budget shallow',D*C,base)
    WL=w(n0)
    less('WL',0,WL)
    mu=C*Z**2
    bound=(1+Y**2)*mu*(Y+WL)
    less('variance shallow',bound,WL**2)
    if s==1:
        # Log derivative of z*(1+y^2)*(y+WL), with y=1-z, is positive.
        less('positive slope',1+1/(Y+WL),1/Z)
        less('positive shallow',4*bound,F(99,100)*Z)
        # Upper cap on lambda from omega_b and E <= 1/(8b^4).
        cap=F({4:'4.124',5:'5.10',6:'6.084'}[b])-F(1,8*b**4)
        less('positive lambda',b*b+1,cap**2)
        lam_left=n0
        lam_right=cap+F(1,8*b**4)
        Wcap=WL
    else:
        less('negative slope',F(l,9),F(8,15)*(1+F(a,b*b)))
        lower=F({4:'3.8729',5:'4.8989',6:'5.916'}[b])
        less('negative lambda',lower**2,b*b-1)
        less('w negative domain',0,w(b-F(13,100)))
        lam_left=lower
        lam_right=n0+F(1,8*b**4)
        less('negative lambda cap',lam_right,b)
        Wcap=w(lam_right)
    if b==5:
        less('bridge lower',F(86,100),phi(lam_left)-Wcap)
        less('bridge upper',phi(lam_right)+Wcap,F(113,100))
        less('bridge defect',F(369,10000),min(abs(lam_left-b),abs(lam_right-b)))
        less('bridge sum',F(14,100),F(369,10000)*((1+F('4.8989'))*F('.86')-1))
    print('depth=1',b,s,'P',P,'C',C,'Z',Z,'W_L',WL,
          'gap',min(WL**2,F(99,400)*Z if s==1 else WL**2)-bound)


def deep():
    P=check_count(True)
    yc=1-F(max(0,s),b*(l-1))
    zl=F(1,b*b+2)
    amax=max(F(1),F(a,b))
    cap=b+F(1,b*l-1)
    require('z deep',cap*l+(cap+1)/(1-upper_z)<=b*b+2)
    require('type I',F(1,8*b*b)<=F(1,12*b))
    # Type II uses xi>=1, or xi>2 in the high-gamma interval.
    require('type II',b<=1+l and F(12*b,8)<=2*(2+l))
    M=amax/(12*b*b*l*yc*P)
    less('deep z2',M,zl**2)
    less('budget deep',D*M,F(26,100*b))
    Y=1+upper_z if s==-1 else 1-zl
    W=F(5,4*b*b)
    bound=(1+Y**2)*M*(Y+W)
    less('variance deep',bound,W**2)
    less('positive deep',4*W**2,F(99,100)*zl)
    require('equivalent',25*(b*b+2)<F(396,100)*b**4)
    less('deep w',W,w(F(b) if s==1 else b-F(1,b*b)))
    print('depth>=2',b,s,'P',P,'M',M,'Ycap',Y,'W',W,'gap',W**2-bound)


if __name__=='__main__':
    for b in (4,5,6):
        for s in (-1,1):
            a,l=b+s,b-1
            D=l*(2*b-s-2)-F(3,2)
            upper_z=F(1,b*l)
            L=F({-1:(571,376,265),1:(604,393,275)}[s][b-4],10000)
            V=b+L if s==1 else b-F(13,100)
            upstream()
            shallow()
            deep()
    for tag in ('budget shallow','budget deep','variance shallow',
                'positive shallow','variance deep','positive deep'):
        gap,b0,s0=gaps[tag]
        print('minimum gap',tag,'b',b0,'s',s0,gap)
    print('PASS:',sum(checks.values()),'rational checks,',len(checks),'categories, 12 depth/sign cases.')
