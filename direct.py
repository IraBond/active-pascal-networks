"""Extra independent check against literal active-parent grids. Python standard library."""
from verify import val, Path, Fraction, json, comb
def terminal(p,m):
    end=p**m-1
    A,B,C=(0,0),(end,0),(end,end)
    graph={}
    def link(i,j,c):
        graph[i][j]=graph[j][i]=graph[i].get(j,0)+c
    for r in range(end+1):
        for j in range(r+1):
            if comb(r,j)%p:
                graph[r,j]={}
                for k in (j,j-1):
                    if (r-1,k) in graph: link((r,j),(r-1,k),Fraction(1))
    # Eliminate vertices one at a time by conductance Schur complements.
    internal=set(graph)-{A,B,C}
    while internal:
        u=min(internal,key=lambda v:(len(graph[v]),v))
        internal.remove(u)
        legs=list(graph.pop(u).items())
        total=sum(g for _,g in legs)
        for i,(v,g) in enumerate(legs):
            del graph[v][u]
            for w,h in legs[:i]:link(v,w,g*h/total)
    x,y,z=graph[A].get(B,0),graph[A].get(C,0),graph[B].get(C,0)
    assert x==y
    delta=x*y+y*z+z*x
    return z/delta,x/delta
for p in (3,5,7):
    data=json.loads(Path(__file__).with_name(f'p{p}.json').read_text())
    a,b=Fraction(0),Fraction(1)
    for m in [1,2]:
        t=a/b
        def value(key):
            h,k=data[key]
            return b*val(h,t)/val(k,t)
        a,b=value('apex'),value('base')
        assert terminal(p,m)==(a,b-1)
        print('PASS',p,m,'R_AB =',a+b-1,'R_BC =',2*(b-1))
