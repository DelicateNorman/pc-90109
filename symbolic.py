"""Companion to four.py and five.py. Formal polynomials in t,a,b and
i modulo i^2+1; Newton identities on the two permutation modules."""
from flint import fmpq_mpoly_ctx,fmpq as F
from itertools import permutations,combinations,product
from math import comb
ctx=fmpq_mpoly_ctx.get(['t','a','b','i'])
t,a,b,i=ctx.gens()
one=ctx.constant(1)
zero=ctx.constant(0)
def red(z):
    return z%(i*i+1)

def polys(chart):
    z=a+i*b
    if chart==5:cols=[(one,t),(-t,one),(one,-t),(t,one),(one,z)]
    else:cols=[(one,zero),(zero,one),(one,t),(one,t*z) if chart==0 else (t*z,one)]
    n=len(cols)
    H=[[red(sum((f-2*i*f.derivative('i'))*g for f,g in zip(u,v))) for v in cols] for u in cols]
    def term(g):
        s=one
        for j,k in enumerate(g):s=red(s*H[j][k])
        return s
    terms=[(g,term(g)) for g in permutations(range(n))]
    p=sum(x for g,x in terms)
    def module(k):
        idx=list(combinations(range(n),k))
        m=len(idx)
        return [[p*int(h==l)-sum((z for g,z in terms if tuple(sorted(g[j] for j in A))==B),zero)
                  for l,B in enumerate(idx)] for h,A in enumerate(idx)]
    def trace(X):
        return red(sum(r[j] for j,r in enumerate(X)))
    def form(X,Y):
        return red(sum(u*v for row,col in zip(X,zip(*Y)) for u,v in zip(row,col)))
    L=module(1);M=module(2)
    Q=[[red(sum(r*s for r,s in zip(row,col))) for col in zip(*L)] for row in L]
    w=[0,trace(L),trace(Q),form(L,Q),form(Q,Q)]
    e=[one]
    for k in range(1,n):
        e.append(red(sum((-1)**(j-1)*w[j]*e[k-j] for j in range(1,k+1)))*F(1,k))
    count=1 if chart!=5 else 3
    s=trace(M)-trace(L)-count*p
    s2=form(M,M)-trace(Q)-count*p*p
    if chart!=5 and red(s*s)!=s2:raise ValueError('extra eigenvalue')
    return e[1:]+([s] if chart!=5 else [s,red(s*s-s2)*F(1,2)])

def controls(P,m,chart,left):
    deg=(4*m,m,m) if chart==5 else (2*m,2*m,m)
    D={}
    for (x,y,z,j),r in P.terms():
        if j or x%2 or z%2 or (chart==5 and y%2):raise ValueError('parity')
        if chart==5:r/=5**(x//2);y//=2
        for h in range(y+1):
            key=x//2,h,z//2
            if any(l>n for l,n in zip(key,deg)):raise ValueError('degree')
            D[key]=D.get(key,0)+r*comb(y,h)*left**(y-h)

    mesh=list(product(*(range(n+1) for n in deg)))
    for axis,n in enumerate(deg):
        D={u:sum(D.get(u[:axis]+(h,)+u[axis+1:],0)*F(comb(u[axis],h),comb(n,h))
                 for h in range(u[axis]+1)) for u in mesh}
    return [D[k] for k in mesh]

def compare():
    import five,four
    for chart in [0,1,5]:
        count=0
        degrees=[1,2,3,4,1,2] if chart==5 else [1,2,3,1]
        for j,(P,m) in enumerate(zip(polys(chart),degrees)):
            for l in ([0] if chart==5 else [-1,0]):
                result=controls(P,m,chart,l)
                reference=(five.sign(j,m,True) if chart==5 else four.run(chart,j,m,l,True))
                if min(result)<0 or result!=reference:raise ArithmeticError('coefficient mismatch')
                count+=len(result)
        print('chart',chart,'symbolic comparisons',count)

if __name__=='__main__':compare()
