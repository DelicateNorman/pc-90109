"""Exact check of a 3-parameter family with unrestricted internal dimension.
Uses NumPy integer indexing, Python integers, and FLINT characteristic polynomials.
No floating-point test or optimizer. Run python3 -B verify.py.
"""
import gzip
from itertools import combinations, permutations, product
from math import prod, comb
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from flint import fmpz_mat

I=tuple(range(6))
G=list(permutations(I))
pos={g:i for i,g in enumerate(G)}
inv=[pos[tuple(p.index(j) for j in I)] for p in G]
odd=[sum(p[i]>p[j] for i,j in combinations(I,2))%2 for p in G]
sign=np.array([1-2*k for k in odd],dtype=np.int64)
subsets=list(combinations(I,3))
maps=np.array([[subsets.index(tuple(sorted(p[i] for i in A))) for p in G] for A in subsets])
SCALE=1<<21
GAP=1<<34
ROOT=Path(__file__).resolve().parent/'certificates'

def require(c,msg):
    if not c:raise ArithmeticError(msg)

def action(co):
    # P(p) reads input at p(A) for output A.
    out=np.zeros((20,20),dtype=co.dtype)
    for r,j in enumerate(maps):
        np.add.at(out[r],j,co)
    return out

def crossing():
    res=[]
    for cut in combinations(I,2):
        rest=tuple(i for i in I if i not in cut)
        rows=list(product(permutations(cut),permutations(rest)))
        def entry(u,v):
            a,b=u;c,d=v
            p=[None]*6
            p[c[0]]=d[0]
            p[c[1]]=a[1]
            p[b[0]]=a[0]
            for k in range(1,4):p[b[k]]=d[k]
            return pos[tuple(p)]
        res.append([[entry(x,y) for y in rows] for x in rows])
    return np.array(res)
cross=crossing()

def witness(v):
    # v: 15 x 48 x 2, real and imaginary parts of Gaussian integers.
    # Sum abs squares and Cauchy give sum |co_pi| <= 48 * norm2.
    # All absolute sums below (including partial sums for each entry)
    # are bounded by 96 * norm2 even splitting the complex products.
    require(v.dtype==np.int64 and v.shape==(15,48,2),'shape')
    require(np.max(np.abs(v))<1<<21,'range')
    require(not v.sum(1).any(),'centering')
    total=int((v*v).sum())
    require(96*total<1<<60,'integer budget')
    out=[]
    a,b=v[:,:,0],v[:,:,1]
    for terms in (a[:,:,None]*a[:,None,:]+b[:,:,None]*b[:,None,:],
                  b[:,:,None]*a[:,None,:]-a[:,:,None]*b[:,None,:]):
        co=np.zeros(720,dtype=np.int64)
        np.add.at(co,cross.ravel(),terms.ravel())
        require(co.sum()==0 and np.array_equal(co[inv],co if not out else -co),'group symmetry')
        out.append(co)
    return out

def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c)

def sample(u,x,y):
    # Cross factors t occur in pairs. Put u on even-to-odd and 1 on odd-to-even.
    z=[(0,0),(1,0),(x,y)]
    def entry(i,j):
        a,b=z[i//2];c,d=z[j//2]
        if i%2==j%2:return (1+u*(a*c+b*d),(-1)**(i%2)*u*(a*d-b*c))
        if i%2:return (c-a,d-b)
        return (u*(a-c),u*(d-b))
    B=[[entry(i,j) for j in I] for i in I]
    def term(p):
        v=(1,0)
        for i in I:v=mul(v,B[i][p[i]])
        return v
    a,b=np.array([term(p) for p in G],dtype=object).T
    return [action(a),action(b)]

grid=range(-2,3)
samples=np.array([sample(*v) for v in product(grid,repeat=3)],dtype=object).reshape(5,5,5,2,20,20)

def bern(l,h):
    # Degree 4 Lagrange interpolation, homogeneous Bernstein expansion.
    mat=[]
    for i in grid:
        arr=[1]
        for j in grid:
            if j==i:continue
            arr=[(l-128*j)*a+(h-128*j)*b for a,b in zip(arr+[0],[0]+arr)]
        den=prod(i-j for j in grid if j!=i)
        mat.append([s*(24//den)*(12//comb(4,j)) for j,s in enumerate(arr)])
    return np.array(mat,dtype=object).T

def controls(box):
    obj=samples
    for axis,(l,h) in enumerate(box):
        obj=np.moveaxis(np.tensordot(bern(l,h),obj,axes=(1,axis)),0,axis)
    return obj.reshape(125,2,20,20)

def check_point(mat,v):
    W=witness(v)
    X=[action(z).astype(object) for z in W]
    # Plancherel budget outside the three-subset representation
    norm=lambda a:sum(i*i for i in a.flat)
    residual=720*sum(norm(z.astype(object)) for z in W)
    residual-=sum(5*norm(y)+norm(y+y[::-1]) for y in X)
    cap=20*(SCALE**2-SCALE**2//GAP)
    require(0<=residual<5*cap**2,'Plancherel')
    require(sum(int(z@sign)**2 for z in W)<cap**2,'sign')
    P=sum(mat[0,0])
    require(P>0 and (mat[0].sum(1)==P).all() and not mat[1].sum(1).any(),'scalar')
    eye=np.eye(20,dtype=object)
    a=20*SCALE**2*(P*eye-mat[0])-P*X[0]-P*(SCALE**2//GAP)*(20*eye-1)
    b=-20*SCALE**2*mat[1]-P*X[1]
    require((a==a.T).all() and (b==-b.T).all(),'Hermitian')
    require(not a.sum(1).any() and not b.sum(1).any(),'trivial')
    # Delete the last coordinate on the complex side; ones are in the kernel.
    a,b=a[:-1,:-1],b[:-1,:-1]
    r=fmpz_mat(np.block([[a,-b],[b,a]]).tolist())
    require(min((-r).charpoly().coeffs())>0,'matrix residual')
    return P

def unpack(path):
    data=gzip.decompress(path.read_bytes())
    require(len(data)==4*(6+125*15*48*2),'length')
    vals=np.frombuffer(data,dtype='<i4').astype(np.int64)
    box=tuple(tuple(map(int,r)) for r in vals[:6].reshape(3,2))
    return box,vals[6:].reshape(125,15,48,2)

def band(path):
    box,v=unpack(path)
    for i,M in enumerate(controls(box)):
        try:check_point(M,v[i])
        except ArithmeticError as e:raise ArithmeticError((path.name,i,e))
    return box

def coverage(boxes):
    # Each unit cube on this grid stands for its entire closed hull.
    cover=np.zeros((128,256,128),dtype=np.uint8)
    for (a,b),(c,d),(e,f) in boxes:
        require(1<=a<b<=128 and -128<=c<d<=128 and 0<=e<f<=128,'bounds')
        r=cover[a:b,c+128:d+128,e:f]
        require(not r.any(),'overlapping interiors')
        r.fill(1)
    require(cover[1:,128:,:].all() and cover[32:,:128,:].all(),'hole')

def main():
    paths=sorted(ROOT.glob('*.bin.gz'))
    coverage([unpack(p)[0] for p in paths])
    with Pool(12) as pool:boxes=pool.map(band,paths)
    coverage(boxes)
    print('Covered u=[1/128,1], a=[0,1], b=[0,1] and u=[1/4,1], a=[-1,0], b=[0,1].')
    print('Boxes:',len(boxes),'Bernstein controls:',len(boxes)*125)
    print('Relative gap off the symmetric subspace after subtracting contraction squares >= 1/'+str(GAP))
    print('Remaining u <= 1/128: analytic proof required.')
    print('PASS: three-basis polynomial certificate')
if __name__=='__main__':main()
