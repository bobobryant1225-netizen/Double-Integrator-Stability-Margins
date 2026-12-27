"""Selected bounds for Sections 6-9. Standard library, Python 3.10+."""
from fractions import Fraction as F
from math import comb,isqrt
from pathlib import Path
if not __debug__: raise RuntimeError("Run with assertions")
base=Path(__file__).resolve().parents[1]/'Paper2_v037.tex'
lines=base.read_text(encoding='utf8').splitlines()
def rows(width,size):
    data=[x.rstrip('\\').split(' & ') for x in lines if x[0:1].isdigit() and x.count(' & ')==width-1]
    assert len(data)==size
    return data
def fs(s):return list(map(F,s.split()))
def low(x):
    n=10**18
    return F(isqrt(int(x*n*n)),n)
def e(j,d,k):return F(comb(j,k),j**k)*(1-d)**(k-1)*(1+(k-1)*d)
def C(j,d,k):return e(j,d,k)/e(j,d,2)**(k//2)
def d(j,m):return low(F(j-m,m*(j-1)))
def test6():
    Z=F(9,8)
    assert C(13,d(13,4),3)<F('.21')
    assert C(13,low(F(29,120))+F('1e-18'),5)>F('.0055')
    assert (F(2,9)*Z-F('1.83')*F('.0055')*Z**2)/(1-F(2,9)*Z+F('.94')*F('.0055')*Z**2)<F('.315')
    assert (F('4.2')*F('.685')**2-2)*Z+F('.685')*F('1.49')*F('.06')>0
    U=3*F(5,54)*Z**2
    assert U+F('.46')*U/3+F('.59475')*(2*Z-1-F('.88')*U)<F('.965')
    Z=F('1.16')
    data=rows(10,5)
    assert len(data)==5
    for ix,row in enumerate(data):
        m,J=map(int,row[:2])
        r,R,c,l,E,X,k,K=map(F,row[2:])
        assert (J-4)**2*(m-1)>=(J+8)**2
        assert C(m-1,0,3)>=r and C(m-1,0,5)>=l
        # Exhaust orders, include the uniform upper endpoint.
        for j in range(m,J+1):
            h=d(j,m)
            for p,cap in zip((3,4,5),(R,c,E)):
                assert C(j,h,p)<=cap,(m,j,p)
            if j<J:
                assert (j-3)*(1-h)/(2*j)<=X
        q=F(m-1,2*m)
        H=4*X*X*(J-5)/(6*q*(J-4))
        assert X/(1-Z*H)<=k and 3*Z*X*X<q
        assert F('1.1')*(m-4)/(2*m)/(1-F('1.1')*Z*(m-4)*(m-5)/(6*m*m*F('.375')))<k
        D=(R*Z-F('1.85')*l*Z**2)/(1-R*Z+F('.95')*l*Z**2)
        assert D<fs('.364 .3821 .3921 .396 .4005')[ix]
        assert (3+K)*(1-D)**2>2
        assert (1-2*R*Z)>F('.59')*(1-F('1.38')*r*Z+3*E*Z**2)
        a=F('1.59')*(r-3*E*Z)
        f=F('2.72')-K+Z*(a+(K+2)*r-F('1.25'))
        g=Z*(k-a)/(1-2*R*Z)
        assert f>fs('.205 .265 .261 .301 .346')[ix] and 0<g<fs('.176 .117 .121 .164 .222')[ix]
        print('6',m,'D*, test slack, two endpoint slacks',*(round(float(x),8) for x in (D,(3+K)*(1-D)**2-2,f,F('.27')-g)))
    for j in range(5,11):
        for p in range(j-2):
            # Ratio to the leading binomial from direct odd-power differences.
            for h in range(3,p+4,2):
                a=F((h-1)*comb(j,h)*comb(j-h,p+3-h),2*comb(j,3)*comb(j-3,p))
                assert a==comb(p,h-3)*fs('1 1/5 3/35 1/21')[(h-3)//2]
        assert 1-F('1.16')+F('.104')*F('1.16')**2<0
def atan(x):return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(12))
def test8():
    pi=F('1.5708')
    for s in ['0 .4 1.191 .269 1.39 .14','.4 .55 1.069 .202 1.37 .025','.55 .6 1.031 .181 1.36 .005']:
        l,b,U,V,A,L=fs(s)
        assert pi-atan(b)<U and pi-atan(l)<6*atan(V)
        assert 4/(3*(1-V*V/2))<A and A*b*V<1 and A-2/(3*(1+V*V))<F('.8')
        c=6*(1-F('.8')*b*V)/(1+V*V)
        assert 2*c*V<A*(2*b+U)
        z=1-b*U+c*V*V-A*(2*b+U)*V
        print('8 small t',float(b),float(z))
        assert z>L
    t,v,b=fs('.6 .174 .29')
    assert F(4,3)*(1-b/2)*(1-b/4)/(1-b/3)**2*(1-F('.6')*v*v)/(1+v*v)**2>F('1.19')
    assert v*v*(1+v*v)/(2*t*(t-v/2))<F('.051')
    assert 4*v*v*(1+v*v)<F('.354')**2
    H=F('1.473')
    assert t/(1+t*t)+pi-atan(t)<H
    assert H**2<F('.99')**2*(F('1.26')**2+F('.71')*(H-F('.5'))**2)
    for s in ['.6 .174 .721 .171','.7 .162 .502 .243']:
        t,v,L,B=fs(s)
        assert pi-atan(t)<6*atan(v)
        Y=6*v
        loss=max(((1/(1+t*t)+F('.051'))*Y-F('1.19')*w)/(2*(t-w)) for w in [0,v])
        assert loss<L
        if t<F('.7'):
            assert (F('.574')*Y)**2<4*B**2*(F('1.26')**2+F('.71')*(F('.44')+F('.969')*Y)**2)
        else:assert B==Y/4
        margin=F('1.19')-L-F('2.70')*B
        assert margin>0
        print('8 sign',float(t),float(loss),float(margin))
test6()
test8()

def coeff(f,n):
    # Lagrange interpolation at n+1 integers for a known degree bound
    result=[F(0)]*(n+1)
    for i in range(n+1):
        a=[f(F(i))]
        for j in range(n+1):
            if i==j:continue
            a=[F(x-j*y,i-j) for x,y in zip([0]+a,a+[0])]
        result=[x+y for x,y in zip(result,a)]
    return result
def times(a,b):
    v=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):v[i+j]+=x*y
    return v
def sub(a,b):return [x-y for x,y in zip(a,b,strict=True)]
def der(a):return [i*x for i,x in enumerate(a) if i]
def negder(a,b):return sub(times(a,der(b)),times(der(a),b))
def test9():
    tab=rows(3,5)
    assert len(tab)==5
    for n in range(2,8):
        p=F(n-1,n+1)
        a,b=[1,1,2*p],times([1,p],[1,2,3*p])
        u=negder(a,b)
        assert u==[1+p,6*p,7*p*p+p,6*p*p,6*p**3]
        assert sub([2*x for x in times(u,der(b))],times(der(u),b))==[4+2*p*p,12*p*p+30*p,18*p**3+90*p*p,130*p**3-2*p*p,72*p**4+18*p**3,54*p**4,36*p**5]
        assert negder([1,3,4*p],times([1,1],[1,2,3*p]))==[0,4-2*p,6*p+6,18*p,12*p*p]
        # Clear the common denominator of the two step lengths and e3.
        for y in (F(i,13) for i in range(9)):
            h=2*y/((n+1)*(1-p*y*y))
            g=(1+p*y*y)/(n*(1-p*y*y))
            v,w=(1-h)/n,(1-g)/(n+1)
            assert e(n,h,2)==e(n+1,g,2)
            A=h*v
            B=n*(n+1)*(v-w)**2/2
            assert (2*A+B)/(2*(3*A+B))==(1+y+2*p*y*y)/(2*(1+2*y+3*p*y*y))
            change=e(n+1,g,3)-e(n,h,3)
            ell=2*(1-y)*(1+2*y+3*p*y*y)/(3*n*(n+1)*(1+y)*(1-p*y*y)**2)
            assert change/w==ell and change/v==ell*p*(1+y)/(1+p*y)
    bounds=fs('1.1 1.25 1.4 1.6 1.8')
    for ix,(n,b,m) in enumerate([(n,bounds[n-3],F(n-2)) for n in range(3,8)]+[(5,F('1.125'),F('.5')),(6,F('1.4'),F('1.5'))]):
        p=F(n-1,n+1)
        def poly(Y):return b*(1+2*Y)*(1+2*Y+(1-p)*Y*Y)**2-(1+4*Y+3*(1+p)*Y*Y)*(1+Y)**2
        left=coeff(lambda v:(1+v)**5*poly(m/(1+v)),5)
        if ix<5:
            right=coeff(lambda v:poly(m+v),5)
            mins=[F(x) for a in tab[ix][1:] for x in a.split(',')]
            assert all(x>=y>0 for x,y in zip(right+left,mins,strict=True)),(n,right,left)
        else:
            mins=fs('.20 1.69 3.43 2.81 1 .125' if n==5 else '4.64 31 49 26 5 .4')
            assert all(x>=y>0 for x,y in zip(left,mins))
    for ix,row in enumerate(rows(6,3)):
        j=int(row[0])
        m=j-3
        H,V,var,D,K=map(F,row[1:])
        d0=fs('0 .217 .27')[ix]
        X=fs('1.08 1.075 1.082')[ix]
        assert 2*X*(1-d0)/(j*(j-1)*(1+d0))<=H
        y=fs('0 .247 .575')[ix]
        if j>5:assert y*y<j*((j-1)*d0-1)/((j-2)*((j-1)*d0+1))
        p=F(j-2,j)
        assert m+F(m,j-2)*(1+3*y+4*p*y*y)/((1+y)*(1+2*y+3*p*y*y))<=V
        assert 1/(4*(j-2)**2*(1+y)**2)<=var
        assert 1-comb(m,2)*H*((V/m)**2+var)>=D
        assert V/(1-comb(m,2)*H*(V/m)**2)<=K
        assert [K,3*(K-1),6*K][ix]*var/D<fs('.259 .145 .199')[ix]
        N=j-2
        def num(n):return [F((-1)**k*comb(n,2*k+1),n**(2*k+1)) for k in range((n+1)//2)]
        def den(n):return [F((-1)**k*comb(n,2*k),n**(2*k)) for k in range(n//2+1)]
        A=times(num(N),den(m))
        B=times(num(m),den(N))
        diff=[(x-y)*3/(F(1,m*m)-F(1,N*N)) for x,y in zip(A+[0],B+[0])]
        assert diff[:N]==[0]+[fs('1 1/5'),fs('1 21/112 1/112'),fs('1 981/6000 54/6000 1/6000')][ix],diff
        print('9 moment',j,'pass')
    table=rows(12,9)
    assert len(table)==9
    for i,row in enumerate(table):
        j=int(row[0])
        X,R,c,I,a,L,B,c0=map(F,row[2:10])
        h=fs('0 0 .2 0 .217 .23 .217 .27 .27')[i]
        assert C(j,h,3)<=R and C(j,h,4)<=c and C(j,h,6)<=I and 2/((j-1)*(1+h))<=a
        if c0:assert C(j,F(row[1].split('--')[1]),4)>=c0
        lb=F(1,9) if j==3 else 2*bounds[j-4]/(3*(j-1)*j)
        rb=2*bounds[j-3]*(j-1)/(3*j*j*(j+1))
        if i==4:
            assert F(6,4)*F(15,215)<F(1,9) and 7*F('.23')/(1+low(1+35*F('.23')**2))<F('.6')
            lb=F('2.25')/90
            rb=F('2.8')*F('.8')/126
        assert lb<=L and rb<=B,(j,lb,rb)
    print('9 polynomial signs, step constants and coefficient bounds pass')
test9()


# Remaining boundary cases: provide rational checks independent of the product scan.
def edges():
    Z=F('1.16')
    r,R,c,E=fs('.259 .267 .104 .0125')
    assert C(9,0,3)>=r and all(C(10,0,k)<=v for k,v in zip((3,4,5),(R,c,E)))
    assert 1-R*Z>F('.69') and (1-2*R*Z)>F('.59')*(1-F('1.38')*r*Z+3*E*Z**2)
    assert F('1.59')*(r-3*E*Z)>F('.342')
    assert F('1.25')-F('.91')*Z-F('1.27')*c*Z**2>0
    assert F('.25')-Z*F('.048')/(1-2*R*Z)>0
    assert F('.33')/(1-F('1.1')*Z*30/(600*F(4,9)))<F('.39')
    for m in range(5,11):
        p=m-3
        assert sum(comb(p,h)*k/F(m-1)**h for h,k in zip([0,2,4,6],fs('1 1/5 3/35 1/21')))<F('1.1')
    # Check cubic coefficients of the secant lower bound in reverse powers.
    def poly(y):
        z=Z-y
        return F('2.72')-F('5.1')*z+(F('2.5')+F('2.846')*F('.102'))*z*z-F('3.5')*F('.102')*z**3
    assert coeff(poly,3)==fs('.0013770432 .06766016 1.547932 .357')
    # Exact J factors, curvature floor and uniform F at coarse root upper limits.
    for j in range(3,8):
        n=j+1
        t=fs('1.04 1.06 1.08 1.1 1.1')[j-3]
        def real(b):
            return 1+sum((-t)**i*C(n,b,2*i) for i in range(1,n//2+1))
        if j==7:
            assert real(0)==F(38971601,6146560000)>0
            assert real(F(1,7))==F(-33088213,224788480000)<0
            print("9.3 uniform counterexample",real(0),"feasible endpoint",real(F(1,7)))
        else:assert real(0)<0
        N=j-2
        H=F('2.2')/(j*(j-1))
        K=N-F(N,j+1)
        assert 1-comb(N,2)*H>0 and N*N*H<F('1.57')**2
        assert [0,K,3*K-3,6*K*(1-H)-12,10*K*(1-3*H)-30][N-1]>=0
        if j>=5:
            V=fs('2 3.5 68/15')[j-5]
            assert V**3*(F(1,(N-1)**2)-F(1,N*N))/3>fs('.27 .16 .22')[j-5]
    print('7 and 9 boundary checks pass')
edges()


def unexpanded():
    # A+B*i*x, x^2 = (11/10)/q. No symmetric coefficient formulas.
    for shares,expected in [([F(1,8)]*8,F(38971601,6146560000)),([F(1,4)]+[F(3,28)]*7,F(-33088213,224788480000))]:
        assert sum(shares)==1
        S=sum(p*p for p in shares)
        a,b=F(1),F(0)
        for p in shares:a,b=a-b*p*F(11,5)/(1-S),b+a*p
        assert a==expected
        print('8-stage original product, S =',S,'F =',a)
unexpanded()
