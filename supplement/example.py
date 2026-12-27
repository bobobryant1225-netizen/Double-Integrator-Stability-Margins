from fractions import Fraction as F

if not __debug__:raise RuntimeError('enable assertions')
# Pairs represent x+y sqrt(D). Each Routh table uses one fixed D.
D=7
def mul(a,b):
    x,y=a;u,v=b
    return x*u+D*y*v,x*v+y*u
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def div(a,b):
    u,v=b
    z=u*u-D*v*v
    x,y=mul(a,(u,-v))
    return x/z,y/z
def sign(a):
    x,y=a
    if not y:return (x>0)-(x<0)
    if x*y>=0:return 1 if y>0 else -1
    return (1 if x>0 else -1)*(1 if x*x>D*y*y else -1)
def pair(x):return F(x),F(0)
def expand(shares):
    c=[pair(1)]
    for p in shares:
        c=[sub(a,mul(b,(-p[0],-p[1]))) for a,b in zip(c+[pair(0)],[pair(0)]+c)]
    return c
def routh(e,t):
    c=[pair(1),pair(4)]+[mul(v,pair(t**i)) for i,v in enumerate(e)]
    c.reverse()
    u=c[::2];v=c[1::2]+[pair(0)]*(len(c)%2)
    col=[sign(u[0]),sign(v[0])]
    for _ in range(len(c)-2):
        w=[div(sub(mul(v[0],u[i]),mul(u[0],v[i])),v[0]) for i in range(1,len(u))]+[pair(0)]
        col.append(sign(w[0]))
        assert col[-1]!=0
        u,v=v,w
    return ''.join('+' if s>0 else '-' for s in col)
# e3 from the conjugate pair of stage shares in the two published constructions.
models={'fixed':list(map(pair,[1,1,F(3,10),F(7,270)])),
        'smooth':list(map(pair,[1,1,F(3,10),F(3,125)])),
        'Q6':expand([(F(1,6),F(1,6))]+[(F(1,6),F(-1,30))]*5)}
D=10
models['Q3']=expand([(F(1,3),F(1,15))]+[(F(1,3),F(-1,30))]*2)

models['P0']=expand([(F(1,3),F(-1,15))]+[(F(1,3),F(1,30))]*2)
for key,e in models.items():
    D=7 if key=='Q6' else 10
    assert e[:3]==list(map(pair,[1,1,F(3,10)]))
    for t in [F(13,20),F(653,1000)]:
        col=routh(e,t)
        count=sum(i!=j for i,j in zip(col,col[1:]))
        assert count==(2 if key=='Q6' or (t==F(653,1000) and key=='Q3') else 0)
        print(key,t,col,count)
# J_S=ceil(4+12 sqrt(S)/(1-sqrt(S))) by squaring positive sides.
def cutoff(s):
    j=5
    while (j-4)**2<s*(j+8)**2:j+=1
    return j
for s,m,j in [(F(1,9),9,10),(F(1,9)-F(1,10**8),10,10),(F(1,10),10,10),(F(1,11),11,10),(F(1,2),2,33)]:
    assert m==-(-1//s) and cutoff(s)==j
    print('S,m,cap',s,m,j)
# finite single crossings do not by themselves imply ordered switching
x=F(3,2)
assert 3*x==x+3<2*x+2
print('single-crossing counterexample OK')
