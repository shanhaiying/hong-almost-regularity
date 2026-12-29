"""Independent algebra checks for trial86 sections 1-4 and 8 only."""
from sympy import symbols, Rational as Q, cancel, diff
N=0
def verify(ok,tag):
    global N
    if not ok: raise ArithmeticError(tag)
    N+=1

def ident(left,right,tag):
    verify(cancel(left-right)==0,tag)

# Two-class deviations, exchange determinant, and one-coordinate monotonicity.
t,h,c,a,b,n,p,q,u,v,x,y,g,j,L,A,B,Z,D=symbols('t h c a b n p q u v x y g j L A B Z D')
s=(t-1)*(h/t+c)
ident(-(t-1)*(h*t+c)+s*t**2,(t-1)**2*c*(1+t),"P")
ident((t-1)*(h*t+c)-s,(t-1)**2*h*(1+1/t),"Q")
ident((u+v/x**2)*(-u+v/y**2)-v**2/(x*y)**2,u*(v*(y**-2-x**-2)-u),"exchange")
den=a*t**2+b*t+c
ident(diff((1-D*t*t)/den,t)*den**2,-D*b*t*t-2*(a+c*D)*t-b,"monotonicity")

# Boundary constants via rational enclosures for sqrt(2), sqrt(3), alpha.
z=Q("0.7676")
lo=Q("0.7675")
verify(3*z*z-z-1>0>3*lo**2-lo-1,"alpha")
verify(Q(91,120)<lo and z<Q(4,5),"g3 threshold")
verify(Q(".7071")**2<Q(1,2)<Q(".7072")**2,"c")
verify(Q("1.7320")**2<3<Q("1.7321")**2,"sqrt3")
K=Q(9,8)
ident(t*(t+j+(g-j)*(t-1/t+j*(1-1/t)))-(g+2),
      (g-j+1)*(t*t+j*(t-1)-2),"common count")
verify(Q(3,2)+3*Q(5,6)>5*z and Q(5,6)>z,"max t")
verify(2*z>1/z and z+(2*z-1/z)/3<Q(".85"),"U")
verify(2*(K-1/K)>K-Q(2,3) and K-z>Q(".35"),"path gap")
verify(K+3/K==Q(91,24) and K+4/K>6*z and 1/K>z,"degree forcing")
ident(3*A-1/A-1,(3*A**2-A-1)/A,"strict M at alpha")
verify(5*z-2*K-1/K<Q(".7071"),"M-psi")
verify(3*(1-1/K)+Q(".7071")>1,"overlap")
verify(2*K-Q(3,2)-Q(2,3)>0,"max pi")
verify(6*z<8/Q("1.7321") and 3*z<4/Q("1.7321"),"terminal sums")
verify(2*(Q(".85")-Q(".7071"))<Q(".35"),"pair spread")
verify((Q(3,5))**2+12-12*Q(3,5)*Q("1.7320")<0,"discriminant")
ident((A/2+1/A)**2-2,(A**2-2)**2/(4*A**2),"first ratio")
verify(1/lo<4*lo-Q("1.7321"),"prior prefix")
ident((6-4*t)/(1+t)-(2/t-t),(t-1)*((t-1)**2+1)/(t*(t+1)),"common")
ident(1/t**2+t-1/t-1,(t-1)**2*(t+1)/t**2,"second ratio")
verify(3*Q("1.4143")-Q(1,2)<Q(15,4) and Q("1.4143")**2>2,"steep")
verify(Q(91,24)>0 and (2*Q(91,24)-3)**2>21,"low window")
verify(3*Q(7,9)-Q(9,7)>1 and 1+Q(7,9)-Q(9,7)<Q(1,2),"reversed pair")
J=A-2/A
ident((A+t)**2-4-t*(2*(L-1/t)+t-L),A*J-t*(L-2*A),"two-slot margin")
ident((A+t+D)**2-(A+t)**2-2*t*D,D*(2*A+D),"large attachment")

# Section 8, d=4 or c<1 checks, including real-root sign.
P=L**2-(b-1)*L-(b+1)
ident(4*P-(L-b)**2+(b-6)*L,3*L**2-(b+2)*(L+b+2),"route")
for B in (4,5,6):
    g0=2*(B-2)**2+1
    verify(B**2-2>g0,"small c")
    if B<=5:verify(B*(B-1)>g0 and Q(3,4)<=lo,"large c")
print("Independent identities and boundary checks:",N,"passed")

