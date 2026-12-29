"""Independent check of the twenty-six ordinary faces.
Run python -B reference_i89.py.
certify() uses the physical unscaled H and Sigma, rational interpolation,
and polynomial division. No primary verifier participates in this computation.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from collections import Counter
import sympy as sp

if not __debug__:
    raise RuntimeError('Use python without -O')

x,t=sp.symbols('x t')
def qq(a):
    return sp.Rational(a.numerator,a.denominator)

@dataclass(frozen=True)
class Face:
    role: str
    sign: int
    d: int     # d=0 means the infinite family
    m: int
    switch: int
    side: int  # 0 lower, 1 upper

    @property
    def N(self):
        if self.d:
            return self.d+int(self.sign<0)
        if self.m==3:
            return 9
        return 6+(2 if self.role=='a' else 1)*int(self.sign<0)

    def key(self):
        suffix=('+' if self.sign>0 else '-') if not self.d else ''
        return self.role+suffix,self.N,self.sign,self.switch,self.m,self.side

    def supply(self,D):
        # Table of the supply proposition, *absolute* variance on fixed degrees.
        if self.d:
            tables={
                (5,'a',1):('.58','.100','.00235'),
                (5,'a',-1):('.39','.041','.0022'),
                (6,'a',-1):('.46','.039','.0012'),
                (5,'b',1):('.668','.077','.012544'),
                (5,'b',-1):('.59','.045','.009')}
            return tuple(map(Q,tables[self.d,self.role,self.sign]))
        VD=(D-1)/D**3
        if self.role=='a':
            return ((Q(3,5),Q(7,100)) if self.sign>0 else
                    (Q(11,20),Q(3,100)))+(Q(23,500)*VD,)
        beta=Q(1,2)+7/(5*D) if self.sign==1 else Q(27,40)
        return beta,Q(3,50),Q(21,50)*VD

    def geometry(self,xi):
        s=self.sign
        D=Q(self.N)/xi
        u=1/D
        # Select omega_D limits directly from the graph constraints.
        cap=Q(1)
        if self.role=='b':
            cap=Q(53,100) if s<0 else Q(239,500) if self.d else Q(1,2)
        lo=u/Q('.382') if s==1 else u
        hi=(1+2*s*u)/(2-cap)
        if self.m==3:
            assert D>=9 and s==-1 and not self.d
            hi=(1-3*u)/2
        if not self.switch:
            assert self.role=='a' and s==1
            lo=Q(2,3)
            hi=1+3/(2*D)
            count=0 if D==5 and self.d else 1
        else:
            if s==1:
                hi=min(hi,Q(5,6)+u)
            if self.d:
                count=(self.N-1)%2
            elif s<0 and self.m==2:
                count=0
            else:
                count=-(D-1)/3
        k=((D-1+count)/2,Q(1),(D-1-count)/2)
        assert min(k)>=1 and sum(k)==D and 0<lo<hi and lo>s*u
        return D,k,lo,hi,cap

    def assignments(self,geom,W):
        D,k,L,M,chi=geom
        s=self.sign
        e=-s/(D*W)
        theta=1+e
        inv=1/theta
        if not self.switch:
            z=chi*W if self.side else Q(2,3)
            return z-inv,1+(k[0]-k[2])*z,False
        small_negative=bool(self.d and s<0)
        if small_negative:
            delta=-1+(k[0]-k[2])*(chi-Q(1,2))*W
        else:
            delta=(-1 if self.side else 1)
        if not self.side:
            X=(self.m-1)*W+(1-s)/D-max(Q(1),M)
            assert -1<=X<=0
            y=X*inv
        elif s>0:
            ceiling=Q(2,3) if self.role=='a' else chi*M
            high=M if self.d else Q(1) if self.role=='a' else Q(8,9)
            assert high>=M
            if self.role=='b':
                # Separate the linear term *before* relaxing 1/M.
                y=(chi*(M-1/D)-1/(D*high))*inv
            else:
                y=(ceiling-(1+ceiling)/(D*high))*inv
        elif self.m==3:
            y=(D+5)*inv/(2*D)
        elif self.role=='a' or self.d:
            y=3*W/5
        else:
            # This is the revised uniform_i89 upper face in ordinary units.
            y=chi*W+inv*(5*(M-W)/(12*(M-L))+103/(50*D))
            assert M>=Q(1,1)/Q('2.058')
        assert (y>0)==bool(self.side)
        return y,delta,not small_negative

def faces():
    # Index by the threshold d, then partition by the switch and count regime.
    for role in ('a','b'):
        for sign in (1,-1):
            for d in ([5,6,0] if role=='a' and sign<0 else [5,0]):
                for side in (0,1):
                    yield Face(role,sign,d,2,1,side)
                    if sign>0 and role=='a':
                        yield Face(role,sign,d,2,0,side)
                    if sign<0 and d==0:
                        yield Face(role,sign,d,3,1,side)

def physical(face,geom,W):
    """Use the actual three coordinates, not the degree-scaled pencil."""
    D,k,L,M,chi=geom
    beta,phi,V=face.supply(D)
    b=isqrt((10**6*phi).__floor__())
    shift=Q(b+(b*b<10**6*phi),1000)
    assert (shift-Q('.001'))**2<phi<=shift**2
    e=-face.sign/(D*W)
    theta=1+e
    Gamma=theta+1/theta-2
    y,delta,adjust=face.assignments(geom,W)
    row2=e*y
    row1=(Gamma-row2+e*delta)/2
    g=[row1,row2,Gamma-row1-row2]
    cut=[1,0,-1] if face.switch else [Q(-1,2),1,Q(-1,2)]
    edge=face.switch
    tau=V/((D-1)*shift)
    H=[[Q(0) for j in range(3)] for i in range(3)]
    Sigma=[[Q(0) for j in range(3)] for i in range(3)]
    # Off-diagonal entries by adjacency. Diagonal entries by row sums.
    for i in range(3):
        for j in range(i):
            dot=k[i]*k[j]/D
            H[i][j]=H[j][i]=-int(i==2 and j==edge)-beta*dot-Gamma*cut[i]*cut[j]/4
            Sigma[i][j]=Sigma[j][i]=(tau-shift)*dot
    for j in range(3):
        H[j][j]=g[j]-sum(H[j])
        Sigma[j][j]=tau*k[j]-sum(Sigma[j])
    # Jacobi at t=1, using cofactors without matrix inversion.
    A=[[H[i][j]+Sigma[i][j] for j in range(3)] for i in range(3)]
    minors=[]
    for i in range(3):
        i0,i1=(i+1)%3,(i+2)%3
        row=[]
        for j in range(3):
            j0,j1=(j+1)%3,(j+2)%3
            row.append(A[i0][j0]*A[i1][j1]-A[i0][j1]*A[i1][j0])
        minors.append(row)
    p=sum(A[0][i]*minors[0][i] for i in range(3))
    dp=sum(Sigma[i][j]*minors[i][j] for i in range(3) for j in range(3))
    assert A[0][0]>0 and minors[2][2]>0 and p>dp
    value=(p-dp)/Gamma
    h=theta*W
    if adjust:
        # u*abs(w)*h*V/V_D = abs(k1-k3)*h*D*V/(D-1)
        value-=abs(k[0]-k[2])*h*D*V/(D-1)
    assert value>0
    return 4*(theta*W**2)**2*value/D


def interpolate(values,offset):
    """Ascending monomials at equally spaced nodes covering (0,1] or [0,1]."""
    n=len(values)
    if n==1:
        return list(values)
    step=Q(1,n-1+offset)
    diff=list(values)
    out=[Q(0)]*n
    poly=[Q(1)]
    for i in range(n):
        for k,v in enumerate(poly):
            out[k]+=diff[0]*v
        if len(diff)==1:
            break
        xx=(i+offset)*step
        poly=[a-xx*b for a,b in zip([Q()]+poly,poly+[Q()])]
        diff=[(b-a)/((i+1)*step) for a,b in zip(diff,diff[1:])]
    return out

def divide(p,den):
    p=list(p)
    q=[Q(0)]*(len(p)-len(den)+1)
    for i in reversed(range(len(q))):
        c=p[i+len(den)-1]/den[-1]
        q[i]=c
        for j,a in enumerate(den):
            p[i+j]-=c*a
    return q,p[:len(den)-1]

def sample(face,xi):
    geom=face.geometry(xi)
    D,k,L,M,_=geom
    s=face.sign
    hL=L-s/D
    hM=M-s/D
    gap=M-L
    p=interpolate([physical(face,geom,L+gap*i/6) for i in range(7)],0)
    f,rem=divide(p,[L if face.switch else hL,gap])
    assert rem==[0]
    q,r=divide(f,[L*hL,(L+hL)*gap,gap**2])
    # At either pole it is enough to evaluate the linear remainder r.
    checks=(f[0],sum(f),(sum(f)-M*hM*(q[2]+q[3]))*gap**3,
            s*(r[0]*gap-L*r[1])*gap**4,
            -s*(r[0]*gap-hL*r[1])*gap**4,-q[3]*gap**2)
    assert min(checks)>=0 and min(checks[:3]+checks[5:])>0
    return p,f,checks

def recover(rows):
    a={}
    for j,column in enumerate(zip(*rows)):
        for i,c in enumerate(interpolate(column,1)):
            if c:
                a[i,j]=c
    return a

def affine(face):
    def at(xi):
        D,_,L,M,_=face.geometry(xi)
        return L,L-face.sign/D,M,M-face.sign/D,M-L
    v1=at(Q(1))
    v2=at(Q(1,2)) if not face.d else v1
    out=[]
    for p1,p2 in zip(v1,v2):
        a,b=2*p2-p1,2*(p1-p2)
        assert a>=0 and a+b>0
        out.append(qq(a)+qq(b)*x)
    return out

def symbolic(a):
    return sp.Poly.from_dict({k:qq(v) for k,v in a.items()},(x,t),domain=sp.QQ)

def signs(row,factors,strict):
    p=sp.Poly.from_list([qq(a) for a in row[::-1]],x,domain=sp.QQ)
    if p.is_zero:
        assert not strict
        return 0
    for factor in list(factors)+[x]:
        factor=sp.Poly(factor,x,domain=sp.QQ)
        if factor.degree()==0:
            continue
        while True:
            q,r=p.div(factor)
            if not r.is_zero:
                break
            p=q
    # Triangular elimination in x^j(1-x)^min(2,n-j).
    n=p.degree()
    coeff=p.all_coeffs()[::-1]
    for j in range(n+1):
        a=coeff[j]
        d=min(2,n-j)
        assert a>=0 and (d>0 or a>0),(p,coeff)
        if d>=1:
            coeff[j+1]+=d*a
        if d==2:
            coeff[j+2]-=a
    return n+1

def solve(face):
    n=1 if face.d else 23
    rows=[sample(face,Q(i,n)) for i in range(1,n+1)]
    p,f,checks=zip(*rows)
    P,F=map(recover,(p,f))
    # u^4 P has x-degree <=21. Interpolation at 23 nonzero x values
    # identifies P uniquely once its degree <=17 has been checked.
    assert max(i for i,j in P)<=17 and max(i for i,j in F)<=17
    L,hL,M,hM,gap=affine(face)
    div=sp.Poly((L if face.switch else hL)+gap*t,x,t,domain=sp.QQ)
    assert symbolic(F)*div==symbolic(P)
    # The six checks are polynomials of x-degree <=17+5.
    pos=[(L,hL),(M,hM),(M,hM,gap),(gap,),(gap,),(gap,)]
    sizes=tuple(signs(interpolate(col,1),pos[j],j not in (3,4))
                for j,col in enumerate(zip(*checks)))
    return {'P':P,'F':F,'sizes':sizes}

def certify():
    """Return { (group,N,sign,iota,m,side): {'P':dict,'F':dict,'sizes':tuple} }.
    Sparse coefficient dictionaries map (x power,t power) to Fraction.
    Group is 'a' or 'b' with +/- appended only on degree tails.
    Side 0 and 1 mean lower and upper, or z=2/3 and z=chi*W.
    """
    out={}
    for face in faces():
        key=face.key()
        assert key not in out
        try:
            out[key]=solve(face)
        except Exception as exc:
            raise RuntimeError('Face %r failed' % (key,)) from exc
    assert len(out)==26
    return out

def show(out):
    totals=Counter()
    for key,row in sorted(out.items()):
        kind=('z' if not key[3] else 'tail' if len(key[0])>1 else 'fixed')
        sizes=row['sizes']
        print('%s %s  %s  %s' % (kind,key,sizes,(sum(sizes[:3]),sum(sizes[3:]))))
        totals[kind,0]+=1
        totals[kind,1]+=sum(sizes[:3])
        totals[kind,2]+=sum(sizes[3:])
    for kind in ('tail','fixed','z'):
        print(kind,tuple(totals[kind,j] for j in range(3)))
    counts=tuple(sum(v for (k,j),v in totals.items() if j==i) for i in range(3))
    print('all',counts)
    assert counts==(26,352,154)

if __name__=='__main__':
    show(certify())
    print('PASS')

