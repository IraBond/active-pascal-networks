import sympy as s
from sympy.polys.matrices import DomainMatrix
t,x=s.symbols('t x')
def network(p):
    cells=[(r,j) for r in range(p) for j in range(r+1)]
    pts=['A','B','C']+[('h',*v) for v in cells]+[('u',*v) for v in cells[1:]]
    M=s.zeros(len(pts))
    def edge(v,w,c):
        i,j=pts.index(v),pts.index(w)
        M[i,i]+=c
        M[j,j]+=c
        M[i,j]-=c
        M[j,i]-=c
    for r,j in cells:
        h=('h',r,j)
        edge('A' if r==0 else ('u',r,j),h,1)
        if r<p-1:
            for k in (j,j+1):edge(h,('u',r+1,k),t)
        elif j in (0,r): edge(h,'B' if j==0 else 'C',t)
    return pts,M
def solve(p):
    pts,M=network(p)
    ix=[j for j in range(len(pts)) if j!=2]
    rhs=t*s.eye(len(pts))[:,0:2]
    A=DomainMatrix.from_Matrix(M.extract(ix,ix))
    B=DomainMatrix.from_Matrix(rhs[ix,:])
    A,B=A.unify(B)
    U,d=A.solve_den(B,method='rref')
    assert (A*U-B.scalarmul(d)).is_zero_matrix
    U,d=U.cancel_denom(d)
    V=U.to_Matrix()
    den=A.domain.to_sympy(d)
    a=s.cancel((V[0,0]-V[1,1]/2)/den)
    b=s.cancel(V[1,1]/(2*den))
    return a,b,V,den

def coeff(z,u=t):
    return [int(v) for v in reversed(s.Poly(z,u,domain=s.ZZ).all_coeffs())]
def generate(p):
    a,b,V,d=solve(p)
    N,D=s.fraction(s.cancel(a/b))
    f=s.primitive(s.div(t*D-N,t+1,t)[0],t)[1]
    if s.LC(f,t)<0:f=-f
    H,K=s.fraction(b)
    q=s.primitive(s.resultant(f,H-x*K,t),x)[1]
    if s.LC(q,x)<0:q=-q
    n,dn=s.fraction(a)
    return dict(p=p,den=coeff(d),V=[[coeff(z) for z in row] for row in V.tolist()],
                apex=[coeff(n),coeff(dn)],base=[coeff(H),coeff(K)],
                projective=[coeff(N),coeff(D)],fixed=coeff(f),multiplier=coeff(q,x))
if __name__=='__main__':
    from pathlib import Path
    import json
    for p in (3,5,7):
        case=generate(p)
        print(p,'fixed point polynomial',case['fixed'])
        Path(__file__).with_name('p%d.json'%p).write_text(json.dumps(case,indent=1)+'\n')
