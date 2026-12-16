"""Audit pole-root Gram family using integer group rings and two expansions."""
from itertools import permutations
from collections import Counter
from fractions import Fraction as Q
from math import factorial,prod

def collapse(v,q):
    # Cyclic powers modulo z^q=1, followed by primitive root identities.
    a=[v[i] for i in range(q)]
    if q in (3,5,7):
        assert len(set(a[1:]))==1,a
        return a[0]-a[1]
    if q==4:
        assert a[1]==a[3]
        return a[0]-a[2]
    if q==6:
        assert a[1]+a[2]==a[4]+a[5]
        return a[0]-a[2]-a[3]+a[5]
    raise ValueError(q)

def direct(cols,q):
    table=[[[((b-a)%q) for a,b in zip(x,y) if a is not None and b is not None]
              for y in cols] for x in cols]
    out=Counter()
    for pi in permutations(range(q+2)):
        poly=Counter({0:1})
        for i,j in enumerate(pi):
            nxt=Counter()
            for t in table[i][j]:
                for k,v in poly.items():nxt[(k+t)%q]+=v
            poly=nxt
            if not poly:break
        out.update(poly)
    return collapse(out,q)

def fock(cols,q):
    r=len(cols[0])
    terms=Counter({((0,)*r,0):1})
    for x in cols:
        nxt=Counter()
        for (indices,u),c in terms.items():
            for i,a in enumerate(x):
                if a is None:continue
                k=list(indices);k[i]+=1
                nxt[tuple(k),(u+a)%q]+=c
        terms=nxt
    out=Counter()
    for (indices,u),c in terms.items():
        w=c*prod(factorial(i) for i in indices)
        for j in range(q):
            out[(u-j)%q]+=w*terms[indices,j]
    return collapse(out,q)

def family(q):
    G=[(0,None),(None,0)]+[(0,j) for j in range(q)]
    K=[(0,None,None,None),(None,None,None,0)]+[(0,-j,j,0) for j in range(q)]
    g=fock(G,q);k=fock(K,q)
    assert g==2*factorial(q+1)
    if q<=5:
        assert direct(G,q)==g and direct(K,q)==k
    return Q(g,2**q),Q(k,4**q),Q(k,g*2**q)
if __name__=='__main__':
    for q in (3,4,5,6,7):
        print(q+2,*family(q))
    assert family(5)[-1]==Q(1237,1152)
