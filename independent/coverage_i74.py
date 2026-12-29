from fractions import Fraction as F
from itertools import permutations
import runpy
sig=F(27,200)
unit=[0,1,0,0]
slots=[2,1,1,2]
I=tuple(range(4))
def principal(S,indices):
    z=F()
    for P in permutations(indices):
        term=(-1)**sum(r>s for i,r in enumerate(P) for s in P[i+1:])
        for i,j in zip(indices,P):
            term*=S[i][j]
        z+=term
    return z

def independent(e,x,y,t,beta):
    th=1+e
    rho=sig+beta
    m=(1-x+y+t)/3
    a=[m-y,x,m,m-t]
    f=[0,1,-1,0]
    B=[[f[i]*f[j]-(a[i]-unit[i])*(a[j]-unit[j])+
        e*a[i]*((i==j)-a[j]) for j in I] for i in I]
    assert all(sum(row)==0 for row in B)
    S=[[B[i][j]+rho*slots[i]*(i==j) for j in I] for i in I]
    leading=[principal(S,I[:j]) for j in (1,2,3,4)]
    assert min(leading)>0
    D=[slots[j]*principal(S,tuple(i for i in I if i!=j))/leading[-1] for j in I]
    loss=sum(max(F(),1/rho-D[i]) for i in (0,2,3))
    L=sig*(sum(D)-1/rho+loss)
    N=th*sum(v*v/k for v,k in zip(a,slots))-2*x+1/th
    C=(2-abs(e))**2/(36*th)
    score=L+C*L*(1+N*L/(4*sig))
    assert N>=0 and 0<score<F(249,250) and th*x<=1
    return (score,L,loss,N,C),leading

data={}
for e in [F(-191,500),F(),F(17,25)]:
    M,U=(F(1,2),F(107,100)) if e>0 else (F(1),F(9,7))
    for y,t in [(F(),F()),(U,U),(F(),F(1)),(U-1,U),(F(),U)]:
        if not t:
            nodes=[(F(),F(151,200))] if e<0 else []
        elif y==t:
            nodes=[(F(),F(151,200)),(M,F(151,200))]
        elif t==1 or y>0:
            nodes=[(F(99,1000),F(151,200))]
            if not y:nodes.append((F(),F(953,1000)))
        else:
            nodes=[(M,F(151,200))]
        for x,b in nodes:
            r,lead=independent(e,x,y,t,b)
            assert r==independent(e,x,t,y,b)[0]
            if y!=t:
                lead+=independent(e,x,t,y,b)[1]
            data[e,x,y,t,b]=(r,lead)
    block=[k for k in data if k[0]==e]
    assert len(block)==6+(e<0)
    peak=max(block,key=lambda k:data[k][0][0])
    print(e,peak,data[peak][0][0],float(data[peak][0][0]),
          min(min(data[k][1]) for k in block))
assert len(data)==19
import sys
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
for path in sys.argv[1:] or [str(Path(__file__).with_name("four_main_i74.py"))]:
    ref=runpy.run_path(path)['rows']()
    assert len(ref)==19
    assert {k[2:]:v for k,v in ref.items()}=={k:v[0] for k,v in data.items()}
    print(path, '19 inputs and 95 outputs match exactly')
