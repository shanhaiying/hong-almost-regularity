"""C4. Axis intercepts, crossing points, tree elimination and traces."""
from fractions import Fraction as Q
from collections import namedtuple
from functools import cache

if not __debug__:
    raise RuntimeError("Do not use -O")
Point = namedtuple("Point", "lam t r al be ga")
UL = tuple(map(Q, ("4.124", "5.10", "6.084")))
LL = tuple(map(Q, ("3.8729", "4.8989", "5.916")))

def points(b, lam):
    k = b - 1
    m = Q(b, k)
    H = Q(b + 1, b)
    c = H * H / (1 + H)
    a = c - Q(1, k)
    L, U = c - lam / (b * k), 2 * m - lam / k
    assert a > 0 and L > 0 and m*m / c < U/L < m*m / a
    cols = [(j, c, m*m) for j in range(1, k)]
    cols.extend([("F", 1, 0), ("G", 0, -1)])
    for i in range(1, k + 1):
        d = m*m - Q(1, k) + Q(1, i)
        for j, p, z in cols:
            det = p*d - a*z
            assert det > 0
            S, Y = (p*U - z*L)/det, (d*L - a*U)/det
            assert S > 0 and Y > 0
            D = Y if isinstance(j, int) else Q(0)
            r = S + D
            q = (lam - S) / k
            t = q + S/i
            alpha = (t,) * (i-1) + (q,) * (k-i)
            beta = ((q,)*j + (q - D/(k-j),)*(k-j)) if D else (q,)*k
            assert lam == t + sum(alpha) == r + sum(beta)
            assert lam / b + c*(1-r) - q == (Y if j == "F" else 0)
            assert t + m*m*r - 2*m == (Y if j == "G" else 0)
            values = (t,) + alpha + beta + (r,)
            assert values == tuple(sorted(values, reverse=True))
            yield Point(lam, t, r, alpha, beta, ())


@cache
def negative_slack(b,j,lam):
    p=b-j
    m=Q(b+1,b)
    R=lam/(b+1)
    c=(p-1-m*m)/(b+1)
    # f = F + sum_k (p-1-k*c) gap_k + (2-c)e + (m-c)Z.
    f=(2+j+m*m)*R-2*m-j
    assert f>0 and p-1>max(0,p*c) and min(2,m)>c
    return m,R,c,f

def negative_axis(b,j,i,lam):
    # Eliminate r. Only one gap, F, Z or e is active.
    p=b-j
    m,R,c,f=negative_slack(b,j,lam)
    F=e=Z=Q(0)
    if i==0:
        r=A=R
        F=f
        k=0
    elif i<=p+1:
        k=i-1
        gap=f/(p-1-k*c)
        assert gap>0
        r=R-k*gap/(b+1)
        A=r+gap
    else:
        assert j==1 and i in (p+2,p+3)
        k=0
        x=f/((m if i==p+2 else 2)-c)
        r=A=R-x/(b+1)
        if i==p+2:Z=x
        else:e=x
    T=2*m-m*m*r
    B=(A,)*k+(r,)*(p-k)
    return Point(lam,T,r,(A,F,e),(B[0]+e,)+B[1:],(r+Z,) if j else ())

def positive_axis(b,i,lam):
    k=b-1
    # Gap index follows the elimination order 2,3,...,2k,1.
    t=1+(i+1)%(2*k)
    if t<=k:
        v=lam/b
        u=v*(1+Q(1,t))
    else:
        u=lam/k
        v=u*(1-Q(1,2*k+1-t))
    assert u>v>=0
    L=(u,)*t+(v,)*(2*k+1-t)
    return Point(lam,L[0],L[-1],L[1:k],L[k:-1],())

def vertices(b,j,sign=1,special=False):
    assert not special or (sign,b,j)==(-1,5,0)
    low,high=(Q(b),UL[b-4]) if sign>0 else (Q("4.95") if special else LL[b-4],Q(b))
    if sign>0 and b<6:
        for lam in (low,high):
            yield from points(b,lam)
        return
    n=2*(b-1) if sign>0 else b+2+j
    for i in ([2] if special else range(n)):
        for lam in (low,high):
            yield positive_axis(b,i,lam) if sign>0 else negative_axis(b,j,i,lam)

@cache
def bounds(b,lam,sign):
    # Values shared by every axis at a spectral endpoint.
    a=(lam-(b+sign)*(2*b-lam)/b**2)/(b-1)
    if sign<0:
        w=Q(8,15*b)+Q(b-1,9)*(lam-b)
        return lam-(b-2)*a-(a-1)/b,w
    w=Q(13-b,100)+(lam-b)/2
    n1=(b+2)*(b-2)+1
    mu=a+(Q(1,20) if b==5 else Q(1,2*(b*b-1)))/n1
    return (lam-(b-2)*mu,mu),w

def positive(b,j,v):
    lam,t,r,al,be,ga=v
    assert j==0 and not ga
    (cap,mu),w=bounds(b,lam,1)
    chi=al+be+(mu,)
    center=(chi[0]+sum(chi[b+2:]),chi[b+1])
    non=(chi[2],chi[b],chi[1])+chi[3:b]+(0,0)
    diag=[lam-z for z in center]+[cap-z for z in non]
    edges=[(0,1),(0,b+2),(b+2,2),(0,3),(1,b+3),(b+3,4)]
    edges.extend((1,k) for k in range(5,b+2))
    if b==6:
        slack=Q('.097')*(t+Q('1.28')**2*r-Q('2.56'))
        for i in (0,1,3,5,6,7):
            diag[i]-=slack
    return diag,edges,w

def test(b,diag,edges,w,sign=1):
    """Eliminate all noncenters at once by a Schur complement.
    For each side, accumulate the reciprocal trace, the load on its
    center, and the squared norm of the branch inverse applied to
    the incidence vector. Every branch is a vertex or a 2-vertex path.
    """
    h=b+1+sign
    assert len(diag)==h+2 and len(edges)==h+1 and w>0
    rho=w*Q(2*h-1,2*h*(h-1))
    y=[x+rho if i>=2 else x for i,x in enumerate(diag)]
    S=y[:2]; U=[Q(0),Q(0)]; V=[Q(0),Q(0)]
    pending={i:j for i,j in edges if i>=2}
    assert (0,1) in edges
    for i,j in edges:
        if i>=2 or j<2:continue
        if j in pending:
            k=pending.pop(j)
            det=y[j]*y[k]-1
            assert y[j]>0 and det>0
            load=y[k]/det
            tr=(y[j]+y[k])/det
            sq=(y[k]**2+1)/det**2
        else:
            assert y[j]>0
            load=tr=1/y[j]
            sq=tr**2
        S[i]-=load; U[i]+=tr; V[i]+=sq
    assert not pending
    det=S[0]*S[1]-1
    assert S[0]>0 and S[1]>0 and det>0
    d=(S[1]/det,S[0]/det)
    z=sum(U)+sum(x*y for x,y in zip(d,V))
    m=d[int(b==4)] if sign>0 else Q(0)
    return (rho*z)**2+w*w/(h*(b-2)+1)*((z/h)**2+m*m)


def negative(b,j,v,alt):
    lam,t,r,al,be,ga=v
    A=al[0]
    z=ga[0] if j else Q(0)
    cap,w=bounds(b,lam,-1)
    if alt:
        assert (b,j)==(5,0) and be[0]>be[1]
        w=Q(".05")
    left=t+A
    if j:left-=z-1+(5*t-3)/(2*(b-1)**2-3)
    leaves=[A]+list(reversed(be))
    if not j:
        leaves.pop(-2 if alt else -1)
    diag=[left,lam]+[cap-y for y in leaves]
    return diag,[(0,1),(0,2)]+[(1,k) for k in range(3,b+2)],w

def matrices(sign,b,j):
    rows={}
    for alt in ([False,True] if (sign,b,j)==(-1,5,0) else [False]):
        for v in vertices(b,j,sign,alt):
            lam,t,r,A,B,G=v
            raw=(lam,t,r)+A+B+G
            assert all(isinstance(x,Q) for x in raw)
            data=negative(b,j,v,alt) if sign<0 else positive(b,j,v)
            assert data[-1]>0
            tag=(b,j,raw,alt)
            assert tag not in rows
            rows[tag]=data
    return rows

def check_block(sign,b,j):
    """Unreduced computations, requested only by the independent audit."""
    return {tag:test(b,*data,sign) for tag,data in matrices(sign,b,j).items()}

def reduced(sign,b):
    # One-based positions in each ordinary (j, lambda) block, in generator order.
    # Each tuple describes a target, one retained witness or a weighted pair.
    # In a negative block the first three axes are F, A-B1, B1-B2.
    if sign<0:
        rules=[((0,3),(0,2))]
        if b==4:
            rules.append(((0,1),(1,1)))
        else:
            rules.extend([((1,1),(0,1)),((1,2),(0,2))])
            if b==5:
                rules.append(((0,7),(1,6)))
            else:
                rules.append(((0,8),(0,1),Q(1,6),(1,7)))
    elif b==6:
        # The t-alpha_1 gap is last in the positive axis implementation.
        rules=[((0,10),(0,1),Q(1,2),(0,8))]
    else:
        # The first and last uncut X vertices lie above the last F crossing.
        rules=[((0,b),(0,b*(b-1)-1)),((0,b*(b-1)),(0,b*(b-1)-1))]
    block={}
    for j in range(2 if sign<0 else 1):
        block.update(matrices(sign,b,j))
    covered={}
    for lam in (Q(b),(UL if sign>0 else LL)[b-4]):
        buckets={}
        for k in block:
            if k[2][0]==lam and not k[3]:
                buckets.setdefault(k[1],[]).append(k)
        def pos(index):
            j,i=index
            return buckets[j][i-1]
        for key,first,*second in rules:
            k,u=pos(key),pos(first)
            t,v=(second[0],pos(second[1])) if second else (Q(1),u)
            a,e,w=block[k]
            assert block[u][1:]==block[v][1:]==(e,w) and 0<=t<=1
            d=block[u][0] if t==1 else [t*x+(1-t)*y for x,y in zip(block[u][0],block[v][0])]
            assert len(a)==len(d) and all(x>=y for x,y in zip(a,d))
            assert k not in covered
            covered[k]=(u,t,v)
    kept={k:v for k,v in block.items() if k not in covered}
    assert all(u in kept and v in kept for u,t,v in covered.values())
    return kept,covered

if __name__=='__main__':
    for s in [-1,1]:
        rows={}
        omitted={}
        for b in (4,5,6):
            kept,covered=reduced(s,b)
            for tag,data in kept.items():
                val=test(b,*data,s)
                assert 0<val<Q('.98')
                rows[tag]=val
            omitted.update(covered)
            print("sign,b",s,b,"raw",len(kept)+len(covered),"kept",len(kept))
        assert (len(rows),len(omitted))==((72,20) if s<0 else (74,10))
        interior=[k for k in list(rows)+list(omitted) if k[2][0] not in (k[0],Q("4.95") if k[3] else (UL if s>0 else LL)[k[0]-4])]
        assert not interior
        print('Interior lambda:',interior)
        print("C4",s,"rows",len(rows),"maximum",max(rows.values()))
