"""Terminal order budget, S=3/5. Python 3.10+, exact rational enclosures."""
from fractions import Fraction as Q
from math import comb,isqrt
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def enclose(j):
    D=10**36
    n=isqrt((3*j-5)*D**2//(5*(j-1)))
    lo,hi=Q(n,D),Q(n+1,D)
    assert lo**2<=Q(3*j-5,5*(j-1))<=hi**2
    def poly(x,y,k):
        # k=0: F; k=1: xG. Bound each positive magnitude separately.
        a=b=Q(0)
        for l in range(k,j+1,2):
            def term(t,d):
                return comb(j,l)*(1-d)**(l-1)*(1+(l-1)*d)*t**(l+k)/j**l if l else Q(1)
            u,v=term(x,hi),term(y,lo)
            if (l-k)%4: a,b=a-v,b-u
            else: a,b=a+u,b+v
        return a,b
    x,y=Q(0),Q(3)
    assert poly(y,y,0)[1]<0  # A(3)<=3<pi
    for _ in range(65):
        t=(x+y)/2
        u,v=poly(t,t,0)
        if u>0: x=t
        else:
            assert v<0
            y=t
    return poly(x,y,1)
def show(pair):
    a,b=pair
    assert 0<=a<=b
    return (a*10**10//1,-((-b*10**10)//1))
# K_S=22+6 sqrt(15)
assert 23**2<36*15<24**2
E={j:enclose(j) for j in range(2,47)}
r=min(E,key=lambda j:E[j][1])
assert all(E[j][0]>E[r][1] for j in E if j!=r)
print('minimizer',r,'E bounds times 10^10',show(E[r]))
for j in range(2,r):
    a,b=E[j]
    assert a>E[j+1][1]
    print(j,show(E[j]),'excess times 10^10',show((a/E[r][1]-1,b/E[r][0]-1)))
# Strict change of sign of the three-stage derivative at an interior point.
r_min=r
q,r,Y=Q(3,10),Q(1,40),Q(5,3)
assert q*q-4*q**3+18*q*r-4*r-27*r*r==Q(1,8000)
assert 1-2*q*Y==0 and Y*(1-r*Y)**2/(1-q*Y)==Q(2645,864)
assert Y/(1-q*Y)==Q(10,3)<16
print('cubic witness OK')
for n,tol in [(4,Q(1,100)),(8,Q(1,1000)),(15,Q(1,10000))]:
    assert E[n][1] < (1+tol)*E[r_min][0]
    assert E[n-1][0] > (1+tol)*E[r_min][1]
    print(tol,'minimum order cap',n)

assert r_min==29 and Q('4.6380921697')<E[29][0]<=E[29][1]<Q('4.6380921698')
src=(Path(__file__).resolve().parents[1]/'Paper2_v037.tex').read_text(encoding='utf8')
tab=[v.split(' & ') for v in src.splitlines() if r'\%$ & ' in v]
assert len(tab)==3
for row,n in zip(tab,(4,8,15)):
    assert int(row[1])==n
    for j,t in zip((n-1,n),row[2:]):
        a,b=map(Q,t.split('(')[1].split(')')[0].split(','))
        assert a<100*(E[j][0]/E[r_min][1]-1)<=100*(E[j][1]/E[r_min][0]-1)<b
print('Section 10 percent intervals passed')
