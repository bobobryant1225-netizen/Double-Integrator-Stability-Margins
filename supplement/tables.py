"""Read the combined table from Paper2_v037.tex. Python 3.10+, standard library."""
from fractions import Fraction as Q
from math import comb,isqrt
from pathlib import Path
if not __debug__: raise RuntimeError("Assertions required")
src=(Path(__file__).resolve().parents[1]/'Paper2_v037.tex').read_text(encoding='utf8')
rows=[s.rstrip('\\').split(' & ') for s in src.splitlines() if s.count(' & ')==11 and s[0].isdigit()]
assert len(rows)==9
def sqrtbox(x):
    n=10**22
    k=isqrt(int(x*n*n))
    return Q(k,n), Q(k+(k*k!=x*n*n),n)
def e(n,d,k):
    return Q(comb(n,k),n**k)*(1-d)**(k-1)*(1+(k-1)*d)
def mean(j,d,right):
    # Direct coefficient differences. Enclose new or preceding radical.
    w=(1-d)/j
    if d==0:
        return Q((j-2)*j,j+1) if right else Q(j-3)
    if not right and d< Q(1,j-1):return (j-3)/(1-d)
    n=j+1 if right else j-1
    lo,hi=sqrtbox((n*(1+(j-1)*d*d)/j-1)/(n-1))
    def diff(k,upper):
        v=e(j,d,k)
        if right:return e(n,lo if upper else hi,k)-v
        return v-e(n,hi if upper else lo,k)
    assert diff(3,False)>0
    return diff(4,not right)/diff(3,right)/w
def upper(t):
    # Secant at the test point, unsimplified
    return (2*t-1-Q('2.8')*Q('.054')*t*t)/(t*(1-2*Q('.206')*t))
def lower(t):
    d=Q('.27')
    w=(1-d)/6
    q=5*(1-d*d)/12
    H=w*w*t/q
    s=Q('3.71')/4
    return w/q*(4*s-4*H*s**3)/(1-6*H*s*s+H*H*s**4)
assert upper(Q('.85'))<Q('1.08')<lower(0)
assert upper(Q('.965'))<Q('1.358')<Q('1.364')<lower(Q('.85'))
for row,starts in zip(rows,['0 1/2','0 1/3','.2 .25','0 .2 .3','.217','.23','.27','.27','.3']):
    j=int(row[0])
    X,R,C,I,A,L,B,c,cost,gap=map(Q,row[2:])
    p=1-2*R*X
    K=p/(p-A*(L+B)*X)
    G=C+A*B/p
    J=R*(2*X-1-Q('2.8')*c*X*X)/(X*p)-c+3*I*X
    def price(x):return (L+B)*(K*(1-x+G*x*x)+J*x*x)/(1-2*R*x)**2
    top=max(price(Q(1,2)),price(X))
    assert 4*R<1 and K>1 and p>0 and top<cost,(row,top)
    ds=list(map(Q,starts.split()))
    g=min(mean(j,d,True)-mean(j,d,False) for d in ds)
    assert g>=gap,(row,float(g))
    gain=gap
    if gap<=cost:
        assert j==6
        d=Q(row[1].split('--')[1])
        v=Q('3.68' if d==Q('.23') else '3.64')
        assert mean(j,ds[0],True)>Q('3.71')
        # lower enclosure of left mean via direct e4/e3
        lo,hi=sqrtbox((5*(1+5*d*d)/6-1)/4)
        assert (e(6,d,4)-e(5,lo,4))/(e(6,d,3)-e(5,hi,3))*6/(1-d)>v
        H=Q('.965')*(1-d)/(15*(1+d))
        def M(n):
            a=v/n
            return sum(comb(n,k)*a**k*(-H)**(k//2) for k in range(1,n+1,2))/sum(comb(n,k)*a**k*(-H)**(k//2) for k in range(0,n+1,2))
        gain+=M(4)-M(3)-Q('.16')*H
        assert gain>Q('.0506' if d==Q('.23') else '.0683')
    if j==6 and row[1]=='.217--.23':
        assert p==Q('.5571') and Q('1.02873')<K<Q('1.02874')
        assert Q('.07022')<G<Q('.07023') and Q('.28217')<J<Q('.28218')
        assert price(Q(1,2))<Q('.042084') and price(X)<Q('.047127')
        assert g>Q('.00216') and gain>Q('.050686') and gain-cost>Q('.0026')
        print('Worked row passed')
    assert gain>cost
    print(j,row[1], 'cost max %.9f, gap bound %.9f, certified gain >= %.6f'%(float(top),float(g),int(gain*10**6)/1e6))
print('PASS: 9 rows; shared x threshold and both exceptional gains verified.')

# Terminal exclusions. F(t) decreases on each root bracket by the paper's bounds.
terms=[s.rstrip('\\').split(' & ') for s in src.splitlines() if s.count(' & ')==6 and s.startswith(('6 & ','7 & '))]
assert len(terms)==11
step=Q(1,10000)
count=0
for row in terms:
    j=int(row[0])
    d,x,z,u=map(Q,row[1:5])
    q=(j-1)*(1-d*d)/(2*j)
    dl,dh=sqrtbox((1+(j*j-1)*d*d)/(j*j))
    for n,l,h,t in [(j,d,d,z),(j+1,dl,dh,x)]:
        def F(y,up):
            return sum(e(n,l if up==(k%4==0) else h,k)*(-y/q)**(k//2) for k in range(0,n+1,2))
        assert F(t,False)>=0>=F(t+step,True),row
    assert mean(j,d,True)>=u
    r,c,f,i,v=(e(j,d,k)/q**(k//2) for k in range(3,8))
    if d:
        left,right=map(Q,row[5:])
        slope=(u-prev)/(d-last)
        assert 0<slope<2 and u-slope*d>3
        w=(1-d)/j
        N=j-2
        H=w*w*x/q
        s=u/N
        num=sum(comb(N,k)*s**k*(-H)**(k//2) for k in range(1,N+1,2))
        den=sum(comb(N,k)*s**k*(-H)**(k//2) for k in range(0,N+1,2))
        assert den>0 and w*num>q*den*left
        upper_num=1-c*(x+z)+i0*(X*X+X*Z+Z*Z)
        lower_den=1-r0*(X+Z)+f*(x*x+x*z+z*z)-4*v0*X**3
        assert lower_den>0 and upper_num<right*lower_den and left>right
        count+=1
    prev,last,X,Z,r0,i0,v0=u,d,x+step,z+step,r,i,v
assert count==9
print('PASS: 22 terminal root brackets and 9 exclusion intervals.')
