"""Independent four-row verification. Pass the path to the primary 19-point program."""
if not __debug__: raise RuntimeError("Enable assertions")
from fractions import Fraction as Q

def c(e):
    return (2-abs(e))**2/(36*(1+e))

def inverse(B):
    a=[row+[Q(i==j) for j in range(4)] for i,row in enumerate(B)]
    piv=[]
    for i in range(4):
        d=a[i][i]
        assert d>0
        piv.append(d)
        a[i]=[w/d for w in a[i]]
        for j in range(4):
            if j!=i:a[j]=[y-a[j][i]*z for y,z in zip(a[j],a[i])]
    return [a[i][i+4] for i in range(4)],piv

def test(e,chi,beta,p,q):
    theta=1+e
    m=(1-chi+p+q)/3
    a=[m-p,chi,m,m-q]
    u=[a[i]-Q(i==1) for i in range(4)]
    f=[0,1,-1,0]
    k=[2,1,1,2]
    B=[[Q(f[i]*f[j])-u[i]*u[j]+e*(a[i]*int(i==j)-a[i]*a[j])
        for j in range(4)] for i in range(4)]
    assert all(sum(t)==0 for t in B)
    rho=S+beta
    Gmat=[[rho*int(i==j)+B[i][j]/k[i] for j in range(4)] for i in range(4)]
    inv,piv=inverse(Gmat)
    L=S*(inv[1]+sum(max(inv[i],1/rho) for i in (0,2,3))-1/rho)
    N=theta*sum(z*z/ki for z,ki in zip(a,k))-2*chi+1/theta
    assert chi<=1/theta
    score=L*(1+c(e))+c(e)*N*L*L/(4*S)
    loss=sum(max(Q(0),1/rho-inv[i]) for i in (0,2,3))
    return (score,L,loss,N,c(e),min(piv))

def cases():
    for e in [F,Q(0),E]:
        M,U=(Q(1),Q(9,7)) if e<=0 else (Q(1,2),Q('1.07'))
        for x in (Q(0),Q('.099'),M):
            a=Q('.755')
            if x==M:
                yield e,x,a,Q(0),U
            else:
                cost = Q('.953') if not x else a
                for p,r in [(Q(0),Q(1)),(U-1,U)]:
                    if x or not p:yield e,x,cost,p,r
            if x!=Q('.099'):
                yield e,x,a,U,U
            if e==F and not x:
                yield e,x,a,Q(0),Q(0)
for S in [Q(27,200)]:
    V=Q('.00022')
    E,F=Q('.68'),Q('-.382')
    assert S*S>Q('.018')
    assert Q('1.19')*(1+E)<2
    assert Q('.953')-Q('.099')*2==Q('.755')
    assert Q('6')*Q('.047')+Q(1,4)-Q('1.72')+Q('1.19')>0
    assert 1/(1+E)>Q(1,2)
    assert V*7**3*6**3/11**2 < S
    for sign in (-1,1):
        u=Q(1,7-sign)
        assert u*(2-u)/(1+sign*u) >= Q(11,42)
    scores={v:test(*v) for v in cases()}
    assert len(scores)==19
    assert all(0<r[0]<Q('.996') for r in scores.values())
    for e in (F,Q(0),E):
        part=[(k,r) for k,r in scores.items() if k[0]==e]
        best,data=max(part,key=lambda t:t[1][0])
        print(S,len(scores),e,len(part),best,data[0],float(data[0]),
              min(d[-1] for k,d in part))

import sys,runpy
from pathlib import Path
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('four_main_i74.py')
reference=runpy.run_path(str(path))['rows']()
against={(e,chi,beta,p,q):values for (s,j,e,chi,p,q,beta),values in reference.items()}
assert len(against)==len(reference)==19
assert against=={k:v[:5] for k,v in scores.items()}
print('Compared 19 parameter sets and 95 rational outputs.')
