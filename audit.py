"""Independent checks of product contractions and the two-triple expansion."""
from itertools import permutations, product, combinations
from collections import defaultdict
from math import comb
from random import Random
import verify as v

def check(ok,msg):
    if not ok:raise ArithmeticError(msg)

def times(*zs):
    u,w=1,0
    for a,b in zs:u,w=u*a-w*b,u*b+w*a
    return u,w

def conj(z):
    a,b=z
    return a,-b

def add(*zs):
    return tuple(map(sum,zip(*zs)))

def norm(z):
    return sum(a*a for a in z)

def inner(a,b):
    return add(*(times(conj(j),k) for j,k in zip(a,b)))

def monomials(V):
    H=[[inner(a,b) for b in V] for a in V]
    return [times(*(H[j][p[j]] for j in range(6))) for p in v.G]

def squares(vec,V):
    n=len(V[0])
    sums=0
    for cut,rows in zip(combinations(range(6),2),vec.tolist()):
        other=sorted(set(range(6))-set(cut))
        acc=defaultdict(lambda:(0,0))
        for (a,b),z in zip(product(permutations(cut),permutations(other)),rows):
            f=times(conj(z),inner(V[a[0]],V[b[0]]))
            for coord in product(range(n),repeat=4):
                h=times(f,conj(V[a[1]][coord[0]]),*(V[b[i]][coord[i]] for i in range(1,4)))
                acc[coord]=add(acc[coord],h)
        sums+=sum(map(norm,acc.values()))
    return sums

def test_squares(rng):
    for path in sorted(v.ROOT.glob('*.gz'))[::13]:
        box,block=v.unpack(path)
        vec=block[62]
        check(vec.any(),box)
        for n in [2,3]:
            V=[[(rng.randint(-3,3),rng.randint(-3,3)) for _ in range(n)] for _ in range(6)]
            co=list(zip(*(a.tolist() for a in v.witness(vec))))
            expected=add(*(times(c,s) for c,s in zip(co,monomials(V))))
            check(expected==(squares(vec,V),0),'contraction')
    print('8 exact comparisons with direct component contractions')

def test_triples(rng):
    for n in [2,3]:
        V=[[(rng.randint(-2,2),rng.randint(-2,2)) for _ in range(n)] for _ in range(6)]
        A,B=(0,2,4),(1,3,5)
        classified=[(0,0)]*4
        for p,s in zip(v.G,monomials(V)):
            k=sum(p[j] in B for j in A)
            classified[k]=add(classified[k],s)
        for k in range(4):
            acc=defaultdict(lambda:(0,0))
            for a,b in product(permutations(A),permutations(B)):
                f=times(*(inner(V[a[i]],V[b[i]]) for i in range(k)))
                for idx in product(range(n),repeat=6-2*k):
                    w=times(f,*(conj(V[x][h]) for x,h in zip(a[k:],idx)),
                            *(V[x][h] for x,h in zip(b[k:],idx[3-k:])))
                    acc[idx]=add(acc[idx],w)
            lhs=comb(3,k)**2*sum(map(norm,acc.values()))
            check((lhs,0)==times((36,0),classified[k]),'multiplicity')
    print('8 crossed sums agree with all 720 terms grouped by crossing count')

def reject():
    def expect(msg,op):
        try:op()
        except ArithmeticError as e:
            if msg!=str(e):raise
            return
        raise ArithmeticError('false acceptance: '+msg)
    files=sorted(v.ROOT.glob('*.bin.gz'))
    boxes=[v.unpack(p)[0] for p in files]
    for i in range(len(files)):
        expect('hole',lambda:v.coverage(boxes[:i]+boxes[i+1:]))
    expect('overlapping interiors',lambda:v.coverage(boxes+[boxes[0]]))
    for p in files:
        box,block=v.unpack(p)
        if box==((64,128),(0,64),(64,128)):break
    else:raise ArithmeticError('octahedron corner')
    j=4*25+4
    M=v.controls(box)[j]
    x=block[j].copy()
    v.check_point(M,x)
    expect('matrix residual',lambda:v.check_point(M,x*0))
    broken=x.copy();broken[0,0,0]+=1
    expect('centering',lambda:v.check_point(M,broken))
    broken=x.copy();broken[:,:,1]*=-1
    expect('matrix residual',lambda:v.check_point(M,broken))
    broken=x.copy();broken[0,0,0]=2**21
    expect('range',lambda:v.check_point(M,broken))
    print('Rejected',len(files),'single omissions, duplicate box, zero witness, bad centering, conjugated witness, out-of-range integer')

if __name__=='__main__':
    rng=Random(109)
    test_squares(rng)
    test_triples(rng)
    reject()
