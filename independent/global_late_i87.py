"""Round 87, Section 7 independent audit.
Use Python -B with SymPy. No imports from the manuscript's certificate package.
Full matrices, linear intersections and all unreduced special f4 vertices.
"""
from itertools import combinations
from sympy import Matrix, Rational as Q, diag, symbols, zeros, linear_eq_to_matrix

if not __debug__:
    raise RuntimeError('Run without -O')

def pd_inverse(A):
    assert A == A.T
    for n in range(1,A.rows+1):
        assert A[:n,:n].det(method='domain-ge') > 0
    return A.inv(method='GE')

def four():
    e0=Q('-.382')
    sig=Q('.135')
    r=Q('.099')
    k=[2,1,1,2]
    edge=Matrix([0,1,-1,0])
    out={}
    for e in [e0,Q(0),Q('.68')]:
        U,M=(Q(9,7),Q(1)) if e<=0 else (Q('1.07'),Q(1,2))
        pts=[(Q(0),U,U),(M,U,U),(M,Q(0),U),(Q(0),Q(0),Q(1)),
             (r,Q(0),Q(1)),(r,U-1,U)]
        if e==e0:
            pts.append((Q(0),Q(0),Q(0)))
        for chi,p,z in pts:
            rho=(Q('.953') if (chi,p,z)==(0,0,1) else Q('.755'))+sig
            th=1+e
            t=(1-chi+p+z)/3
            a=Matrix([t-p,chi,t,t-z])
            b=Matrix([0,1,0,0])
            h=a-b/th
            B=edge*edge.T-(a-b)*(a-b).T+e*(diag(*a)-a*a.T)
            X=pd_inverse(B+rho*diag(*k))
            D=[X[i,i]*k[i] for i in range(4)]
            L=sig*(D[1]+2/rho+sum(max(0,D[i]-1/rho) for i in [0,2,3]))
            N=th*sum(h[i]**2/k[i] for i in range(4))
            gam=(2-abs(e))**2/(36*th)
            score=(1+gam)*L+gam*N*L**2/(4*sig)
            assert 0<score<Q('.996')
            out[e,chi,p,z]=score
    assert len(out)==19
    peak=max(out,key=out.get)
    print('C3',len(out),'max',float(out[peak]),'at',peak)

def vertices(eqs,slack,unknown):
    # Every vertex has a basis of active inequalities modulo the row equations.
    # Try every such basis, including infeasible choices and singular systems.
    A,c=linear_eq_to_matrix(list(eqs)+slack,unknown)
    m,d=len(eqs),len(unknown)
    found=set()
    for ids in combinations(range(m,A.rows),d-m):
        rows=list(range(m))+list(ids)
        T=A[rows,:]
        if T.det(method='domain-ge')==0:
            continue
        v=T.inv(method='GE')*c[rows,:]
        z=A*v-c
        assert z[:m,:]==zeros(m,1)
        if min(z[m:])>=0:
            found.add(tuple(v))
    return found

def downward(b,j,l):
    # Neither precomputed intercepts nor formulas for axis vertices are used.
    p=b-j
    m=Q(b+1,b)
    r,A,F=symbols('r A F')
    B=symbols('B:'+str(p))
    e,Z=symbols('e Z') if j else (Q(0),Q(0))
    unknown=(r,A,F)+B+((e,Z) if j else ())
    eqs=(l-(2*m-m*m*r+(p-1)*A+2*e+j+m*Z+F),
         l-((1+j)*r+sum(B)+e+Z))
    v=(A,)+B+(r,)
    slack=[x-y for x,y in zip(v,v[1:])]+[F]+([e,Z] if j else [])
    pts=vertices(eqs,slack,unknown)
    assert len(pts)==b+2+j
    for pt in sorted(pts):
        rr,aa,ff=pt[:3]
        ee,zz=pt[-2:] if j else (0,0)
        prices=list(pt[3:3+p])
        prices[0]+=ee
        T=2*m-m*m*rr
        load=l-T-aa+j*(rr+zz-1+(5*T-3)/(2*(b-1)**2-3))
        yield load,aa,sorted(prices),pt

def upward(b,l):
    k=b-1
    t,r=symbols('t r')
    al=symbols('a:'+str(k-1))
    be=symbols('b:'+str(k))
    v=(t,)+al+be+(r,)
    eqs=(l-t-sum(al),l-r-sum(be))
    slack=[x-y for x,y in zip(v,v[1:])]
    if b<6:
        m=Q(b,k)
        H=Q(b+1,b)
        slack[-1:]=[t-2*m+m*m*r,l/b+H**2/(1+H)*(1-r)-be[0]]
    pts=vertices(eqs,slack,v)
    assert len(pts)==(k*(k+1) if b<6 else 2*k)
    yield from sorted(pts)

def star(s,b,l,j,alt):
    h=b+1+s
    n=h*(b-2)+1
    a=(l-Q(b+s)*(2*b-l)/b**2)/(b-1)
    if s<0:
        w=Q('.05') if alt else Q(8,15*b)+Q(b-1,9)*(l-b)
        avg=(b-2)*a+(a-1)/b
        for load,A,f,raw in downward(b,j,l):
            if not j:
                f.pop(3 if alt else -1)
            loads=[load,0]+[avg+u for u in [A]+f]
            parents=[0,0]+[1]*(b-1)
            yield raw,loads,parents,w,None
    else:
        w=Q(13-b,100)+(l-b)/2
        avg=a+(Q(1,20) if b==5 else Q(1,2*(b*b-1)))/n
        for pt in upward(b,l):
            chi=(None,)+pt[1:-1]+(avg,)
            loads=[chi[1]+sum(chi[b+3:]),chi[b+2]]
            leaves=[chi[3],chi[b+1],chi[2]]+list(chi[4:b+1])
            loads.extend(u+(b-2)*avg for u in leaves+[0,0])
            if b==6:
                for i in (0,1,3,5,6,7):
                    loads[i]+=Q('.097')*(pt[0]+Q('1.28')**2*pt[-1]-Q('2.56'))
            parents=[0,b+2,0,b+3]+[1]*(b-3)+[0,1]
            yield pt,loads,parents,w,int(b==4)

def check_star(b,s):
    out={}
    ordinary=(Q(b),Q(('4.124','5.10','6.084')[b-4] if s>0 else
                     ('3.8729','4.8989','5.916')[b-4]))
    modes=[(0,False)] if s>0 else [(0,False),(1,False)]
    if b==5 and s<0:
        modes.append((0,True))
    for j,alt in modes:
        for l in ((Q('4.95'),Q(5)) if alt else ordinary):
            for pt,loads,parents,w,center in star(s,b,l,j,alt):
                h=b+1+s
                assert w>0 and len(parents)+1==len(loads)==h+2
                H=diag(*[l-u for u in loads])
                for i,parent in enumerate(parents,1):
                    assert i!=parent
                    H[i,parent]=H[parent,i]=-1
                rho=w*(1/Q(h)+1/Q(h-1))/2
                X=pd_inverse(H+rho*diag(0,0,*([1]*h)))
                z=X[2:,2:].trace()
                m=X[center,center] if s>0 else 0
                phi=(rho*z)**2+w*w*((z/h)**2+m*m)/(h*(b-2)+1)
                assert 0<phi<Q('.98')
                out[j,alt,l,pt]=phi
    n=sum(not key[1] for key in out)
    assert n==((26,30,34) if s<0 else (24,40,20))[b-4]
    for alt in {key[1] for key in out}:
        keys=[k for k in out if k[1]==alt]
        peak=max(keys,key=out.get)
        print('C4',s,b,'special' if alt else 'ordinary',len(keys),
              'max',float(out[peak]),'at j,lambda',peak[0],peak[2])
    return len(out)

if __name__=='__main__':
    four()
    assert sum(check_star(b,s) for b in (4,5,6) for s in (-1,1))==188
    print('PASS (all comparisons exact, displayed decimals for readability)')
