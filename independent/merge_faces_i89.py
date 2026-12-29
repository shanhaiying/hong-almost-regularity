"""Independent six-face test of the round 89 positive D=a merger.
No project imports. The congruence basis is (1,e2,e1-e3)."""
from sympy import QQ
from sympy.polys.rings import ring
P,x,t=ring("x,t",QQ)
q=QQ
one=P.one
zero=P.zero


def require(val, *details):
    if not val:
        raise ValueError(details)


def sym(a,b,c,d,e,f):
    return ((a,b,c),(b,d,e),(c,e,f))


def det(A):
    (a,b,c),(_,d,e),(_,_,f)=A
    return a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b


def adj(A):
    (a,b,c),(_,d,e),(_,_,f)=A
    return sym(d*f-e*e,c*e-b*f,b*e-c*d,a*f-c*c,b*c-a*e,a*d-b*b)


def transformed(u,W,w,Y,d,i,beta,r,v):
    # Y=h*y, d=h*delta. Both matrices have the common factor u*psi.
    h=W-u
    psi=W*h
    eta=1-u
    A=sym(u**3,-u*u*Y,-u*u*d,
          u*(psi*(i+eta*beta)-u*Y-(1-i)*u*u/4),
          u*psi*(i-beta*w),
          u*(psi*(4-3*i)+(1-i)*u*u+u*Y)+psi*beta*(eta-w*w))
    scale=psi*u**3*v/r
    T=sym(scale,scale*u,scale*w,scale*u*u+u*psi*r*eta,
          scale*u*w-u*psi*r*w,scale*w*w+psi*r*(eta-w*w))
    C=adj(T)
    p=det(A)-sum(C[i][j]*A[j][i] for i in range(3) for j in range(3))-2*det(T)
    return p.exquo(u**4)


def cases():
    for k in [6,5]:
        big=k==6
        u=x/6 if big else one/5
        beta=q(3,5) if big else q(29,50)
        r=q(265,1000) if big else q(317,1000)
        phi=q(7,100) if big else q(1,10)
        v=q(23,500) if big else q(47,640)
        require((r-q(1,1000))**2<phi<=r*r,"r")
        for i in ([0,1]if big else [0]):
            if i:
                L=u/q(191,500)
                M=q(5,6)+u
                w=-(1-u)/3
            else:
                L=one*q(2,3)
                M=1+q(3,2)*u
                w=u if big else zero
            W=L+(M-L)*t
            h=W-u
            for side in [0,1]:
                if i:
                    X=W-1 if side==0 else (2-5*u)/3
                    Y=W*X
                    d=h*(1-2*side)
                else:
                    z=L if side==0 else W
                    Y=h*z-W
                    d=(1+int(big)*z)*h
                p=transformed(u,W,w,Y,d,i,beta,r,v)
                if i:
                    p-=4*(u*W*h)**2*(-w)*h*v
                else:
                    require(p==transformed(u,W,-w,Y,-d,i,beta,r,v),"reflection")
                F=p.exquo(W if i else h)
                yield (k,i,side),F,L,M,u

def boundary_checks():
    # The interval extension uses W <= (1+2u)(2+2u)/(2+3u).
    u=x/5
    require((1+3*u/2)*(2+3*u)-(1+2*u)*(2+2*u)==u*u/2,"W upper")
    require(q(47,640)*q(4,5)*q(1,25)==q(235,100000),"N5 cap")
    require(q(23,500)*q(5,216)==q(23,21600),"N6 cap")
    require(q(7,10)*q(2,3)>q(2,5),"reflection")
    require(q(29,100)>q(1,5)+q(9,280),"sign gap")
    require(q(29,50)-q(47,640)*q(13,10)*q(11,10)>q(34,100),"P base")
    require(q(34,100)*q(4,5)>q(23,10)**2/(36*q(7,10)),"iota=0")
    require(q(3,5)-q(23,500)>0 and q(5,6)>q(2,3),"iota=1 base")
    require(q(3,32)+q(1,36)>q(42,100)*q(10,36),"count slope")
    require(1+3*q(9,70)/16<q(7,10)*(1+5*q(2,3)-q(10,7))**2/4,
            "zero count")
    print("Spectrum-to-W bound, caps, sign and plane margins passed.")


def sign(p,*cancel):
    if not p:
        return 0
    for b in (*cancel,x):
        if b.degree(x)==0:
            continue
        require(b.degree(x)<=1 and b.get((0,0),0)>=0 and sum(b.values())>0,
                "factor",b)
        while True:
            z,rem=p.div(b)
            if rem:
                break
            p=z
    require(p.degree(t)==0 and p,"univariate",p)
    # Reconstruct the nonstandard basis by direct triangular elimination.
    n=p.degree(x)
    a=[]
    s=p
    for j in range(n+1):
        value=s.get((j,0),0)
        a.append(value)
        s-=value*x**j*(1-x)**min(2,n-j)
    require(not s and min(a)>0,"coefficient",a)
    return len(a)


def cubic(F,L,M,u):
    g=M-L
    H,K=L-u,M-u
    for b in [L,H,M,K,g]:
        require(b.get((0,0),0)>=0 and sum(b.values())>0,"endpoint",b)
    require(F.degree(t)<=5,"degree")
    # Long division in t. Quotient is scaled by g**8 for four steps.
    rem=F
    quo=zero
    divisor=(L+g*t)*(H+g*t)
    for j in range(3,-1,-1):
        f=sum((value*x**a for (a,b),value in rem.items() if b==j+2),zero)
        quo=g*g*quo+f*t**j
        rem=g*g*rem-f*t**j*divisor
    require(rem.degree(t)<=1 and quo*divisor+rem==g**8*F,"division")
    def at(z,b):
        return z.compose(t,b)
    def coeff(z,k):
        return sum((v*x**a for (a,b),v in z.items() if b==k),zero)
    r0,r1=coeff(rem,0),coeff(rem,1)
    f0=at(F,zero)
    f1=at(F,one)
    d2,d3=coeff(quo,2),coeff(quo,3)
    return (sign(f0,u,L,H),sign(f1,M,K),sign(g**8*f1-(d2+d3)*M*K,g,M,K),
            sign(g*r0-L*r1,g),sign(H*r1-g*r0,g),sign(-d3,g))


def run():
    boundary_checks()
    totals=[]
    for key,F,L,M,u in cases():
        result=cubic(F,L,M,u)
        require(all(result[:3]),"vanishing endpoint",key)
        print(key,"degree",F.degrees(),"cubic",result,"total",sum(result))
        totals.append(sum(result))
    require(totals==[29,25,31,31,6,5],"tally",totals)
    print("Total",sum(totals))
    print("All coefficients in nonzero arrays are strictly positive.")


if __name__=="__main__":
    run()

