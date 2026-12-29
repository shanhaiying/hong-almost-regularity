"""C3. Four-vertex comparison at 19 endpoints. Decimals in the output are for display."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
indices = range(4)

def test(s,e,chi,p,u,beta):
    counts=(2,1,2)
    sig=Q(".135")
    # G^{-1}=diag(counts)-counts*counts^T/(1+sum counts).
    k=(counts[0],1,counts[1],counts[2])
    rho=beta+sig
    th=1+e
    m=(1-chi+p+u)/3
    a=[m-p,chi,m,m-u]
    l=[0,1,-1,0]
    h=[x-Q(i==1)/th for i,x in enumerate(a)]
    assert sum(a)==1
    B0=[[l[i]*l[j]+(e*h[i] if i==j else 0)-th*h[i]*h[j]
         for j in indices] for i in indices]
    assert all(sum(row)==0 for row in B0)
    ids=(0,2,3)
    I=range(3)
    Ginv=[[Q(counts[i])*(Q(i==j)-Q(counts[j],sum(k))) for j in I] for i in I]
    A=[[B0[ids[i]][ids[j]]+rho*Ginv[i][j] for j in I]
        +[Q(i==j) for j in I] for i in I]
    for i in I:
        assert A[i][i]>0
        A[i]=[x/A[i][i] for x in A[i]]
        for j in I:
            if j!=i:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    Jinv=[[sum(Ginv[i][j]*A[j][t+3] for j in I) for t in I] for i in I]
    trace=sum(Jinv[i][i] for i in I)
    loss=sum(max(Q(0),sum(Jinv[i][j]*B0[ids[j]][ids[i]] for j in I))
                 /(rho*counts[i]) for i in I)
    L=sig*(trace+loss)
    N=th*sum(h[i]**2/k[i] for i in indices)
    gamma=((2-abs(e))/6)**2/th
    assert h[1]<=0
    score=(1+gamma)*L+gamma*N*L**2/(4*sig)
    return L,score,loss,N,gamma


def rows():
    out={}
    for s in [-1,1]:
        neg=s==-1
        E=(Q('-.382'),Q(0)) if neg else (Q('.68'),)
        M=Q(1) if neg else Q(1,2)
        U=Q(9,7) if neg else Q('1.07')
        floor=Q('.755')
        O=Q(0)
        for e in E:
            pts=[(x,floor,U,U) for x in (O,M)]
            pts.append((M,floor,O,U))
            pts.append((O,Q('.953'),O,Q(1)))
            x=Q('.099')
            pts.extend([(x,floor,O,Q(1)),(x,floor,U-1,U)])
            if e==Q('-.382'):pts.append((O,floor,O,O))
            for i,(chi,beta,p,u) in enumerate(pts):
                L,score,loss,N,gamma=test(s,e,chi,p,u,beta)
                assert 0<score<Q('.996')
                out[s,i,e,chi,p,u,beta]=(score,L,loss,N,gamma)
    assert len(out)==19
    return out

if __name__=='__main__':
    sig=Q('.135')
    assert sig**2>Q('.018')
    assert sig-Q('.00022')*7**4*6**4/(11**2*7*6)==Q(81,275000)
    assert 2-2*Q('.68')-Q('.68')**2>0
    assert 1/Q('1.68') > Q(1,2) and 2*Q('1.68')**2 < 9
    assert Q('.073')/Q('1.073') < Q('.07')
    # H>=6: H-1.72+2/(H+2)>=max(.755H,.953H-1.19).
    for slope,gap in ((Q('.755'),Q('0')),(Q('.953'),Q('1.19'))):
        assert 6-Q('1.72')+Q(1,4)>=6*slope-gap
        assert 1-slope>Q(2,64)
    assert Q('1.19')*Q('1.68')<2
    assert Q('.953')-2*Q('.099')==Q('.755')
    # rho1/chi <= (b-1)*|lambda-b| < .51.
    assert Q('.98')**2<1-Q(1,49)
    assert 1/Q('1.98')+Q(7,12*41**2)<Q('.51')
    assert Q('.51')*Q('.099')<Q('.07') and 2*Q('.099')<Q(2,7)
    # q<=1-.79/b<=1-.67/(b-1); all functions below attain
    # their required bounds at the first allowed argument.
    assert Q(7)/Q('8.073')-Q('.073')>Q('.79') and Q('.79')*6/7>Q('.67')
    diff=Q('.018')-Q('.662')*(1-Q('1.332')/6)/30
    assert diff>0 and diff**2>Q('.018')*Q('.00022')/6
    assert Q('.073')*(1-2/Q('7.927')**2)>Q('.016')
    assert 1+Q('.078')<Q(8,7)
    # From the C2 bound: z<(d+1)(d+3)/(d(2d+5)) for d>=7.
    # 80*d*(2*d+5)-133*(d+1)*(d+3)=(d-7)*(27*d+57)
    assert (160-133,400-532,-399)==(27,57-7*27,-7*57)
    assert Q(80,133)<Q(2,3)
    for d,x in enumerate(map(Q,('.83','.86','.88')),4):
        assert (d+x)*x>d
    data=rows()
    for e in (Q('-.382'),Q(0),Q('.68')):
        subset={k:v for k,v in data.items() if k[2]==e}
        assert len(subset)==6+(e<0)
        peak=max(subset,key=lambda k:subset[k][0])
        print(e,'peak',subset[peak][0],float(subset[peak][0]),peak)
    print(len(data),'passed')
    print("C3 and auxiliary scalar comparisons passed")
