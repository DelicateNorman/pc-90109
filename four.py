"""Subfamily of the order-four theorem: one orthogonal pair in C^2."""
from five import elementary, check
from flint import fmpq_mat, fmpq
from itertools import combinations, permutations, product
from math import comb
from functools import lru_cache

G=list(permutations(range(4)))
pairs=list(combinations(range(4),2))
op=[[pairs.index(tuple(sorted(g[i] for i in c))) for c in pairs] for g in G]

@lru_cache(None)
def data(t,a,b,k):
    z=(a*t,b*t)
    v=[(1,0,0,0),(0,0,1,0),(1,0,t,0),(1,0,*z) if k==0 else (*z,1,0)]
    def term(g):
        x,y=1,0
        for i,j in enumerate(g):
            s,h,r,l=v[i]
            e,f,m,n=v[j]
            A=s*e+h*f+r*m+l*n
            B=s*f-h*e+r*n-l*m
            x,y=x*A-y*B,x*B+y*A
        return x,y
    c=[term(g) for g in G]
    x=elementary(c,G)
    y=elementary(c,op)
    p=sum(re for re,im in c)
    check(p>0 and sum(im for re,im in c)==0,'scalar')
    return x[1:4]+[y[1]-x[1]-p]

def transform(n,pow,left):
    V=fmpq_mat([[(i**pow-left)**j for j in range(n+1)] for i in range(n+1)])
    B=fmpq_mat([[fmpq(comb(i,j),comb(n,j)) for j in range(n+1)] for i in range(n+1)])
    return B*V.inv()

def run(k,j,m,l,return_controls=False):
    u=transform(2*m,2,0)
    a=transform(2*m,1,l)
    b=transform(m,2,0)
    raw=fmpq_mat([[data(t,x,y,k)[j] for x,y in product(range(2*m+1),range(m+1))]
                   for t in range(2*m+1)])
    points=u*raw
    result=[]
    for i in range(2*m+1):
        r=fmpq_mat(2*m+1,m+1,[points[i,h] for h in range(raw.ncols())])
        result.extend((a*r*b.transpose()).entries())
    check(min(result)>=0,'negative coefficient')
    if return_controls:return result
    return len(result),result.count(0)

if __name__=='__main__':
    for k,l in product((0,1),(-1,0)):
        print('chart and left endpoint',k,l,'(count, zeros)',
              [run(k,j,m,l) for j,m in enumerate([1,2,3,1])])
