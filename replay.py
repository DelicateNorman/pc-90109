"""Independent all-block check by integral polytabloids.
No use of verify.py, the Plancherel bound or numerical optimization.
"""
from itertools import product, permutations, combinations
from math import prod, comb, lcm
from fractions import Fraction as Q
from pathlib import Path
import gzip
import numpy as np
from flint import fmpz_mat, nmod_mat
from multiprocessing import Pool

def need(ok,why):
    if not ok:raise ArithmeticError(why)

letters=range(6)
group=list(permutations(letters))
num={g:i for i,g in enumerate(group)}
def parity(x):
    return (-1)**sum(a>b for a,b in combinations(x,2))
sgn=np.array(list(map(parity,group)),dtype=int)

def words(part):
    """One tabloid per word; standard tableaux are ballot words."""
    seq=tuple(j for j,m in enumerate(part) for _ in range(m))
    allwords=sorted(set(permutations(seq)))
    index={w:i for i,w in enumerate(allwords)}
    base=[]
    for w in allwords:
        if any(w[:i].count(j)>w[:i].count(j-1)
               for i in range(1,7) for j in range(1,len(part))):continue
        cells=[[i for i in letters if w[i]==j] for j in range(len(part))]
        columns=[[r[k] for r in cells if k<len(r)] for k in range(part[0])]
        e=[0]*len(index)
        for cols in product(*(permutations(c) for c in columns)):
            t=list(w)
            for new in cols:
                for height,site in enumerate(new):t[site]=height
            e[index[tuple(t)]]=prod(map(parity,cols))
        base.append(e)
    B=np.array(base,dtype=np.int64)
    need(fmpz_mat(B.tolist()).rank()==len(B),'basis')
    m=[]
    for g in group:
        # Column j of P_g sends tabloid w_j to the word w_j composed with g.
        ix=[index[tuple(w[i] for i in g)] for w in allwords]
        if sum(x!=i for i,x in enumerate(g))==2:
            need(fmpz_mat(np.vstack((B,B[:,ix])).tolist()).rank()==len(B),'invariance')
        m.append((B[:,ix]@B.T).ravel())
    return np.array(m),len(base)

def transforms():
    dims=[];maps=[]
    for part in ((6,),(5,1),(4,2),(4,1,1),(3,3),(3,2,1)):
        a,d=words(part)
        dims.append(d);maps.append(a)
        if part!=(3,2,1):
            dims.append(d);maps.append(sgn[:,None]*a)
    need(sum(d*d for d in dims)==720,'list')
    mat=np.column_stack(maps)
    need(nmod_mat(mat.tolist(),1000003).rank()==720,'faithful representation')
    return dims,fmpz_mat(mat.tolist())

def gridvalues():
    data=[]
    for t,x,y in product(range(5),repeat=3):
        # Spinors represented by (real0,imag0,real1,imag1).
        cols=[(1,0,0,0),(0,0,1,0),(1,0,t,0),(-t,0,1,0),
              (1,0,x*t,y*t),(-x*t,y*t,1,0)]
        def ip(u,v):
            a,b,c,d=u
            e,f,g,h=v
            return a*e+b*f+c*g+d*h,a*f-b*e+c*h-d*g
        H=[[ip(a,b) for b in cols] for a in cols]
        row=[]
        for p in group:
            r,s=1,0
            for i,j in enumerate(p):
                a,b=H[i][j]
                r,s=r*a-s*b,r*b+s*a
            row.extend((r,s))
        data.append(row)
    return fmpz_mat(data)

def coeffs(lo,hi,power):
    from flint import fmpq_mat
    v=fmpq_mat([[(i**power)**j for j in range(5)] for i in range(5)])
    # Recover y^j coefficients; substitute y=(lo+(hi-lo)x)/128;
    # x^i has coefficient binom(m,i)/binom(4,i) on Bernstein control m.
    a=fmpq_mat([[0 if i>j else comb(j,i)*lo**(j-i)*(hi-lo)**i
                 for j in range(5)] for i in range(5)])
    b=fmpq_mat([[comb(m,i)*12//comb(4,i) for i in range(5)] for m in range(5)])
    scale=fmpq_mat([[int(i==j)*128**(4-i) for j in range(5)] for i in range(5)])
    A=b*a*scale*v.inv()
    denom=lcm(*(int(x.q) for x in A.entries()))
    return np.array([int(x*denom) for x in A.entries()],dtype=object).reshape(5,5)

def inverse_link():
    # Read each contraction first as an ordered list of sources and destinations.
    ixs=[]
    for cut in combinations(letters,2):
        rows=list(product(permutations(cut),permutations(sorted(set(letters)-set(cut)))))
        for (a,b),(c,d) in product(rows,repeat=2):
            sources=(b[0],c[0],c[1],*b[1:])
            targets=(a[0],d[0],a[1],*d[1:])
            ixs.append(num[tuple(targets[sources.index(i)] for i in letters)])
    return ixs+list(range(len(group)))

def gram(d):
    vals=d.reshape(125,15,48,2).astype(np.int64)
    need(abs(vals).max()<1<<21 and not vals.sum(2).any(),'coefficients')
    # With |coordinate|<2^21, each coefficient accumulated over
    # 15*48^2 terms is smaller than 2^59 in absolute value.
    out=[]
    for row in vals:
        a,b=row[:,:,0],row[:,:,1]
        def outer(x,y):return x[:,:,None]*y[:,None,:]
        re=outer(a,a)+outer(b,b)
        im=outer(b,a)-outer(a,b)
        for m in (re,im):
            z=np.concatenate((m.ravel(),np.zeros(720,dtype=np.int64)))
            out.append(np.add.reduceat(z[order],start).tolist())
    return fmpz_mat(out)

def minors(a,b):
    n=len(a)
    prev=1
    for k in range(n):
        piv=a[k][k]
        need(piv>0 and b[k][k]==0,'nonpositive complex pivot')
        for i in range(k+1,n):
            r,s=a[k][i],b[k][i]
            for j in range(i,n):
                t,v=a[k][j],b[k][j]
                u,f=divmod(piv*a[i][j]-r*t-s*v,prev)
                w,g=divmod(piv*b[i][j]-r*v+s*t,prev)
                need(f==g==0,'nonexact Bareiss division')
                a[i][j],b[i][j]=u,w
        prev=piv

def setup():
    global dims, transform, values, order, start
    dims,transform=transforms()
    values=gridvalues()
    links=inverse_link()
    order=np.argsort(links)
    start=np.r_[0,np.bincount(links).cumsum()[:-1]]

def one(file):
    raw=np.frombuffer(gzip.decompress(file.read_bytes()),dtype='<i4')
    box=list(map(int,raw[:6]))
    axes=[coeffs(box[i],box[i+1],2 if i==0 else 1) for i in (0,2,4)]
    mix=fmpz_mat(np.kron(np.kron(*axes[:2]),axes[2]).tolist())
    h=mix*values
    lines=[]
    w=gram(raw[6:]).tolist()
    for i in range(125):
        pairs=[int(h[i,j]) for j in range(1440)]
        p=sum(pairs[::2])
        need(p>0 and sum(pairs[1::2])==0,'invalid scalar')
        for b in range(2):
            r=[-20*2**42*x-p*int(y) for x,y in zip(pairs[b::2],w[2*i+b])]
            if b==0:r[0]+=20*2**42*p
            need(sum(r)==0,'trivial')
            if b==0:r[0]-=20*2**8*p
            lines.append(r)
    blocks=(fmpz_mat(lines)*transform).tolist()
    for i in range(125):
        m=1
        for d in dims[1:]:
            a,b=([[int(x) for x in row[j:j+d]] for j in range(m,m+d*d,d)]
                 for row in blocks[2*i:2*i+2])
            need(all(a[k][j]==a[j][k] and b[k][j]==-b[j][k]
                     for k in range(d) for j in range(d)),'adjoint')
            minors(a,b)
            m+=d*d
        need(m==720,'count')
    return box

if __name__=='__main__':
    files=sorted((Path(__file__).resolve().parent/'certificates').glob('*.bin.gz'))
    with Pool(12,initializer=setup) as pool:
        boxes=pool.map(one,files)
    volume=0
    for j,box in enumerate(boxes):
        a,b,c,d,e,f=box
        need(1<=a<b<=128 and -128<=c<d<=128 and 0<=e<f<=128,'bounds')
        need(a>=32 or c>=0,'outside')
        for other in boxes[:j]:
            need(any(box[i+1]<=other[i] or other[i+1]<=box[i] for i in (0,2,4)),'overlap')
        volume+=(b-a)*(d-c)*(f-e)
    need(volume==(127+96)*128**2,'coverage')
    print('Boxes:',len(boxes),'volume in grid units:',volume)
    print('Controls:',125*len(boxes),'nontrivial blocks:',1250*len(boxes))
    print('PASS: all Specht blocks, relative gap >= 2^-34')
