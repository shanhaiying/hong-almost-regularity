"""Audit all extra ordinary assignment-count endpoints using the original
expanded determinant and independently normalized Bernstein formula."""
from pathlib import Path
import runpy
from math import comb
root=Path(__file__).resolve().parents[1]
a=runpy.run_path(str(root/'checks/c2.py'))
b=runpy.run_path(str(root/'independent/check_shift_identity.py'))
n=0;entry_count=0;zero_count=0
for lab,args in a['full_count_endpoints']():
    p,s,u,w,W,Y,d,J,ph,rt,v0=args
    P=b['shifted_expanded'](*args)
    assert a['shifted'](*args)==P
    F=P.exquo(W if p else W-s*u)
    large=len(lab[0])==2
    if large:F=F.exquo(a['x']**min(i for i,j,k in F))
    N,M,K=F.degrees()
    assert K==0
    z={(r,t):sum(v*a['QQ'](comb(r,i),comb(N,i))*a['QQ'](comb(t,j),comb(M,j))
                  for (i,j,k),v in F.items() if i<=r and j<=t)
       for r in range(N+1) for t in range(M+1)}
    assert all(v>=0 for v in z.values())
    assert all(z[r,t]>0 for r in ([N] if large else [0,N]) for t in (0,M))
    n+=1;entry_count+=len(z);zero_count+=sum(v==0 for v in z.values())
assert (n,entry_count,zero_count)==(74,2916,288)
print("All 74 ordinary endpoints independently checked with expanded determinants and standard Bernstein coefficients.")
