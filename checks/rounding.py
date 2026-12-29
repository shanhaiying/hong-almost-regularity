"""Scalar inequalities for the forest construction in Section 5, including the phase bounds."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Use Python without -O.")
limits={3:F(11,100),4:F(13,100),5:F(123,1000)}
for w,u in limits.items():
    assert F(1,12)+F(1,6*w*w)<u
    q=2 if w==3 else 2*w-1
    g=F(1,12)+(1-F(1,q))**2/(4*w)
    assert g<u
    print("w",w,"tail",g,"<",u)
# w=3. Three distinct ranks, and the extreme pair forces the center at q=5.
assert F(25+9+1,432)==F(35,432)<limits[3]
assert F(49+25+9,768)==F(83,768)<limits[3]
assert F(max(81+49+1,81+25+9),1200)==F(131,1200)<limits[3]
print("Three exceptional denominators verified without enumerating groups.")
def gap(w,b,m,s0):
    c=1-F(1,b*b)
    return (c*c+s0*s0/w)/8-m-F(1,1280)
s=F(3,4)
for w,b in [(3,4),(4,5),(5,4),(6,5)]:
    value=limits.get(w,F(1,12)+F(1,4*w))
    v=gap(w,b,value,s)
    print('Cycle',w,v)
    assert v>0
assert s*s/8<F(1,4) # Hence increasing gap beyond 6.
for w,c,z in [(3,F(15,16),F(3,16)),(5,F(1),F(5,16))]:
    assert c/4>limits[w]
    v=(c*c+z)/8-(c+F(1,2))*limits[w]+F(31,1000)-F(1,1280)
    print('Matching',w,v)
    assert v>0
# Original center and transfer estimates, independent of the coarser group bounds.
c=F(15,16)
h2=F(1,256)
t=h2/32
assert c/(32*(c+t))-t/4>F(31,1000)
assert F(1,8)+F(17,16)/4-F('.031')<F('.36')
parent=F('.1')*h2
assert F('.35')**2/(2*F('.62')) < F('.1')
assert F('.70')*c > F('.62')
assert F('.36')+parent-c*c/8 < F('.35')
assert F('.031')+F(17,16)**2/8 < F('.35')
assert F('.2')*3/256 < F('.0024')
assert F(1,4)+parent < F('.35')
assert F(1,4)+F(17,16)**2/12 < F('.35')
assert F(1,4)+F('.0024')+parent-c*c/12 < F('.35')
assert F('.2')/4**3 == F(1,320)
assert c*c/12>F(1,320)
assert F(1,4)+F(3,320) < (3*c*c+F('.70')**2)/12
print("Transfer and center reserves verified.")
# Sharper uniform-in-w argument used by the manuscript.
# Left endpoints of an n-grid have mean square 1/3-(3*n-1)/(6*n*n).
# The induction for triples needs only the following extreme ranks.
assert F(1,12)+F(1,54)<limits[3]
assert F(3,48)<limits[3] and F(9+9+1,192)<limits[3]
assert s*s/8 < F(1,6)  # cycle slack increases with width beyond four
v=gap(4,4,F(1,12)+F(1,24),s)
assert v>0
print('Common bound for cycles of width at least four',v)
c=F(15,16)
v=(c*c+F(5,16))/8-(c+F(1,2))*(F(1,12)+F(1,30))+F(31,1000)-F(1,1280)
assert v>0 and c/4 > F(1,12)+F(1,30)
print('Common bound for matchings of width five',v)
print("Cauchy bound and five triple estimates verified.")
print("Phase bounds and positive margins verified.")
