"""Five-site certificate: two orthonormal bases and one arbitrary ray in C^2.
Exact arithmetic; only python-flint is needed. No coefficient input.
"""
from itertools import combinations,permutations,product
from functools import lru_cache
from math import comb
from flint import fmpz_mat,fmpq_mat,fmpq
I=tuple(range(5))
perms=list(permutations(I))

def check(ok,reason):
    if not ok:raise ArithmeticError(reason)

def module(k):
    sets=list(combinations(I,k))
    return [[sets.index(tuple(sorted(p[i] for i in s))) for s in sets] for p in perms]

M1=module(1)
M2=module(2)

def values(t,a,b):
    cols=[(1,0,t,0),(-t,0,1,0),(1,0,-t,0),(t,0,1,0),(1,0,a,b)]
    def ip(x,y):
        j,k,m,n=x;p,q,r,s=y
        return (j*p+k*q+m*r+n*s,j*q-k*p+m*s-n*r)
    H=[[ip(x,y) for y in cols] for x in cols]
    def term(p):
        real,imag=1,0
        for i,j in enumerate(p):
            u,v=H[i][j]
            real,imag=real*u-imag*v,imag*u+real*v
        return real,imag
    return [term(p) for p in perms]

def elementary(c,M):
    n=len(M[0])
    A=[[0]*(2*n) for i in range(2*n)]
    for (r,s),order in zip(c,M):
        for i,j in enumerate(order):
            A[i][i]+=r;A[i+n][i+n]+=r
            A[i][j]-=r;A[i+n][j+n]-=r
            A[i][j+n]+=s;A[i+n][j]-=s
    test=fmpz_mat(A)
    check(test==test.transpose(),'Hermitian')
    square=list(reversed((-test).charpoly().coeffs()))
    # det(tI+realification(D)) is det(tI+D)^2
    e=[1]
    for i in range(1,n+1):
        a=int(square[i])-sum(e[j]*e[i-j] for j in range(1,i))
        check(a%2==0,'square')
        e.append(a//2)
    check(all(square[i]==sum(e[j]*e[i-j] for j in range(max(0,i-n),min(n,i)+1))
              for i in range(2*n+1)),'square check')
    return e

@lru_cache(None)
def data(t,a,b):
    c=values(t,a,b)
    per=sum(r for r,s in c)
    check(per>0 and not sum(s for r,s in c),'permanent')
    x=elementary(c,M1)
    y=elementary(c,M2)
    # Divide off the singleton module and three eigenvalues equal to per.
    u=y[1]-x[1]-3*per
    v=y[2]-x[2]-x[1]*(3*per+u)-3*per**2-3*per*u
    def multiply(p,r):
        z=[0]*(len(p)+len(r)-1)
        for i,s in enumerate(p):
            for j,t0 in enumerate(r):z[i+j]+=s*t0
        return z
    z=multiply(x,[1,u,v])
    for _ in range(3):z=multiply(z,[1,per])
    check(z==y and x[-1]==0,'block ranks')
    return x[1:5]+[u,v]

def basis(n,d):
    V=fmpq_mat([[(d*i*i)**j for j in range(n+1)] for i in range(n+1)])
    B=fmpq_mat([[fmpq(comb(m,j),comb(n,j)) for j in range(n+1)] for m in range(n+1)])
    return B*V.inv()

def sign(i,m,return_controls=False):
    M=fmpq_mat([[data(t,a,b)[i] for a,b in product(range(m+1),repeat=2)] for t in range(4*m+1)])
    A=basis(4*m,5)*M
    L=basis(m,1)
    result=[]
    for t in range(4*m+1):
        values=L*fmpq_mat(m+1,m+1,[A[t,j] for j in range((m+1)**2)])*L.transpose()
        result.extend(values.entries())
    zeros=[j for j,y in enumerate(result) if y==0]
    check(min(result)>=0,'negative control coefficient')
    check(zeros==([0,(m+1)**2] if i in (3,5) else []),'zero locus')
    if return_controls:return result
    print(i+1,len(result),'zeros',zeros,'minimum',min(result))

if __name__=='__main__':
    for i,m in enumerate([1,2,3,4,1,2]):sign(i,m)
