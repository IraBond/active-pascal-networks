"""Independent integer-polynomial checker. Python 3.9+, standard library only.
Coefficients are in ascending order. Empty lists signify zero internally.
Run python verify.py next to p3.json, p5.json and p7.json.
"""
from fractions import Fraction
from itertools import zip_longest
from math import gcd, comb
from pathlib import Path
import json
if not __debug__: raise SystemExit("Run without -O.")
def norm(a):
    a=list(a)
    while a and a[-1]==0:a.pop()
    return a
def add(a,b,c=1):
    return norm(x+c*y for x,y in zip_longest(a,b,fillvalue=0))
def sub(a,b):return add(a,b,-1)
def mul(a,b):
    v=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):v[i+j]+=x*y
    return norm(v)
def der(a):return norm(i*x for i,x in enumerate(a) if i)
def val(a,t):
    z=0
    for v in a[::-1]:z=z*t+v
    return z
def reduce_mod(a,l):return norm(x%l for x in a)
def rem(a,b,l):
    assert b
    inv=pow(b[-1],-1,l)
    a=reduce_mod(a,l)
    while len(a)>=len(b):
        a=reduce_mod(add(a,[0]*(len(a)-len(b))+b,-a[-1]*inv),l)
    return a
def gcd_deg(a,b,l):
    while b:a,b=b,rem(a,b,l)
    return len(a)-1
def factors(poly,l):
    # gcd(X^(l^j)-X,P) sees exactly the irreducible factors of degree dividing j.
    assert l>=2 and all(l%j for j in range(2,l))
    f=reduce_mod(poly,l)
    assert len(f)==len(poly) and gcd_deg(f,reduce_mod(der(f),l),l)==0
    y=[0,1]; degrees=[]
    for j in range(1,len(f)):
        a,b,k=[1],y,l
        while k:
            if k%2:a=rem(mul(a,b),f,l)
            b=rem(mul(b,b),f,l)
            k//=2
        y=a
        total=gcd_deg(f,reduce_mod(sub(y,[0,1]),l),l)
        new=total-sum(v for v in degrees if j%v==0)
        assert new>=0 and new%j==0
        degrees.extend([j]*(new//j))
    assert sum(degrees)==len(f)-1
    return degrees
def direct_layout(p):
    # Direct rows, no recursive construction. Verify all depth-two inter-block edges.
    sites={(n,k) for n in range(p*p) for k in range(n+1) if comb(n,k)%p}
    cell={(n,k) for n in range(p) for k in range(n+1)}
    assert sites=={(p*r+i,p*j+k) for r,j in cell for i,k in cell}
    actual={((n,k),(n-1,h)) for n,k in sites if n%p==0 for h in [k,k-1] if (n-1,h) in sites}
    expected={((p*(r+1),p*(j+h)),(p*(r+1)-1,p*j+h*(p-1))) for r,j in cell if r<p-1 for h in (0,1)}
    assert actual==expected
def check(p):
    item=json.loads(Path(__file__).with_name('p%d.json'%p).read_text())
    assert item['p']==p
    direct_layout(p)
    den=item['den']
    assert min(den)>0
    # Use one-based levels of hubs. Row layout after grounding C is
    # A, B, all hubs, then all non-top entrances.
    cells=[(r,j) for r in range(1,p+1) for j in range(1,r+1)]
    nh=len(cells)
    assert len(item['V'])==2*nh+1 and all(len(z)==2 for z in item['V'])
    H={v:k+2 for k,v in enumerate(cells)}
    U={v:k+1+nh if k else 0 for k,v in enumerate(cells)}
    pots=[]
    for col in (0,1):
        v=[norm(z[col]) for z in item['V']]+[[]]
        flows=[[] for _ in v]
        def send(i,j,leg):
            # t times current. A top leg has resistance t, a bottom link has resistance 1.
            z=sub(v[i],v[j])
            if leg=='base':z=norm([0]+z)
            flows[i]=add(flows[i],z)
            flows[j]=sub(flows[j],z)
        for r,j in cells:
            send(U[r,j],H[r,j],'top')
            if r>1:
                if j<r:send(U[r,j],H[r-1,j],'base')
                if j>1:send(U[r,j],H[r-1,j-1],'base')
        send(H[p,1],1,'base')
        send(H[p,p],len(v)-1,'base')
        rhs=[[] for _ in v]
        rhs[col]=[0]+den
        rhs[-1]=sub([],rhs[col])
        assert flows==rhs
        pots.append(v)
    n,d=item['apex'];h,k=item['base'];P,Q=item['projective']
    assert min(n+d+h+k+P+Q)>0
    assert mul(pots[1][1],k)==mul([2],mul(den,h))
    assert mul(sub(mul([2],pots[0][0]),pots[1][1]),d)==mul([2],mul(den,n))
    assert mul(P,mul(d,h))==mul(Q,mul(n,k))
    assert min(sub(h,k))>0
    W=sub(mul(der(P),Q),mul(P,der(Q)))
    assert min(W)>0 and min(sub(mul(Q,Q),W))>0
    f=item['fixed'];q=item['multiplier']
    assert len(f)==len(q)==1+{3:2,5:7,7:16}[p]
    assert min(f[-1],q[-1])>0 and gcd(*f)==gcd(*q)==1
    diff=sub([0]+Q,P)
    c,rest=divmod(diff[-1],f[-1])
    assert c>0 and rest==0 and diff==mul([c,c],f)
    assert val(f,0)<0<val(f,1)
    # Homogeneous Horner evaluation k^deg(q) q(h/k), divisibility by f over Q.
    r=[];power=[1]
    for j in q[::-1]:
        r=add(mul(r,h),power,j)
        power=mul(power,k)
    while len(r)>=len(f):
        r=add(mul(r,[f[-1]]),[0]*(len(r)-len(f))+f,-r[-1])
        if r:
            g=gcd(*r)
            r=[z//g for z in r]
    assert not r
    if p==5:assert q==[1186793,-13481556,46581216,-50141392,21622434,-2857422,-419061,100860]
    print('p =',p,'nodes',len(v),'polynomial ground equations',2*(len(v)-1),'PASS')
    tests={3:{7:[2]},5:{7:[7],53:[2,5]},7:{103:[16],109:[1,15],211:[1,2,13]}}[p]
    for l,pattern in tests.items():
        assert factors(f,l)==pattern==factors(q,l)
        print('Both polynomials mod',l,pattern)
    # Exact interval arithmetic with all-positive coefficients.
    lo,hi=Fraction(0),Fraction(1)
    for _ in range(120):
        mid=(lo+hi)/2
        if val(f,mid)>0:hi=mid
        else:lo=mid
    for label,L,R in [('t',lo,hi),('rho',val(h,lo)/val(k,hi),val(h,hi)/val(k,lo))]:
        a,b=int(L*10**24),int(R*10**24)
        assert a==b and L<R
        print(label,'in [',a,',',a+1,'] x 10^-24')
if __name__=='__main__':
    for p in [3,5,7]:check(p)
    print('All checks passed.')
