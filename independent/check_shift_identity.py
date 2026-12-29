"""Original determinant expansion, used only to audit the new Schur formula."""
from pathlib import Path
import runpy
orig=runpy.run_path(str(Path(__file__).resolve().parents[1]/'checks/c2.py'))
globals().update(orig)
def shifted_expanded(p, s, u, w, W, Y, d, J, phi, root, v0):
    """Return 4*(p(1)-p'(1))*(u*B)^3/u^4."""
    B = W*(W-s*u)
    k = [(1-u+w)/2, u, (1-u-w)/2]
    e = [1-p, p, -1]
    f = [1, 0, -1] if p else [QQ(-1, 2), 1, QQ(-1, 2)]
    g = [(u*u+s*u*(Y-d))/2, -s*u*Y, (u*u+s*u*(Y+d))/2]
    # A = u*psi*H. Expand the 3x3 determinant directly.
    A = [[u*B*e[i]*e[j]-u**3*f[i]*f[j]/4-J*k[i]*k[j]
          + (u*g[i]+J*k[i] if i == j else 0) for j in range(3)]
         for i in range(3)]
    tau=v0*u**3/root
    T=[[B*((tau-root)*k[i]*k[j]+(root*k[i] if i==j else 0))
        for j in range(3)] for i in range(3)]
    def det(M):
        (a,b,c), (_,m,n), (_,_,z) = M
        return a*m*z + 2*b*c*n - a*n*n - m*c*c - z*b*b
    def value(t):
        return det([[a+t*b for a,b in zip(row,col)] for row,col in zip(A,T)])
    # The even part of det(A+tT) has degree at most two.
    d0 = det(A)
    P = (8*d0-2*(value(1)+value(-1))-8*det(T)).exquo(u**4)
    return P

args=[args for l,args in ordinary()]
for g,p,s,u,w,W,Y,ds,J,ph,rt,v0,A in short_drop():
    for d in ds:args.append((p,s,u,w,W,Y,d,J,ph,rt,v0))
for arg in args:
    assert shifted(*arg)==shifted_expanded(*arg)
assert len(args)==36
print("All 36 shifted determinant identities agree exactly.")
