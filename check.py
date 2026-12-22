"""Finite checks for the hyperclique argument. No external packages."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from functools import lru_cache


def sets(n,k):
    return list(combinations(range(n),k))


def partitions(n):
    if not n:
        yield ()
    else:
        for p in partitions(n-1):
            for a in range(max(p,default=-1)+2):
                yield p+(a,)


def fwht(a):
    """Unnormalized Walsh transform in natural order."""
    a=list(a)
    step=1
    while step<len(a):
        for start in range(0,len(a),2*step):
            for j in range(start,start+step):
                a[j],a[j+step]=a[j]+a[j+step],a[j]-a[j+step]
        step*=2
    return a


def empty_quotient(n,k,examples):
    # Independent reference polynomial from all partitions into label classes.
    parts=list(partitions(n))
    edges=sets(n,k)
    def vals(pi):
        return sum(1<<i for i,e in enumerate(edges) if len({pi[j] for j in e})==k)
    def falling(b):
        # z^n (1/z)_b, where z=1/m.
        a=[0]*(n+1); a[n-b]=1
        for i in range(b):
            for j in range(n,0,-1):
                a[j]-=i*a[j-1]
        return a
    reference=[(vals(p),falling(len(set(p)))) for p in parts]

    @lru_cache(None)
    def choices(e):
        # Index 0 is the root, each other index chooses no link or an earlier one.
        return [tuple((e[i],e[j]) for j,i in enumerate(choice) if i>=0)
                for choice in product(*(range(-1,j) for j in range(k))) if max(choice)>=0]

    @lru_cache(None)
    def expand(pi,mask):
        r=n-len(set(pi))
        unforced=vals(pi)&mask
        a=[0]*(n+1); counts=[0]*(n+1)
        counts[r]=1
        if not unforced:
            a[r]=1
            return a,counts
        e=edges[(unforced&-unforced).bit_length()-1]
        for pairs in choices(e):
            p=pi
            for i,j in pairs:
                x,y=p[i],p[j]
                assert x!=y
                p=tuple(x if h==y else h for h in p)
            assert n-len(set(p))==r+len(pairs)
            sub,ways=expand(p,unforced)
            for i in range(r+1,n+1):
                a[i]+=(-1)**(len(pairs)+1)*sub[i]
                counts[i]+=ways[i]
        return a,counts

    for mask in examples:
        ref=[sum(poly[j] for flags,poly in reference if not flags&mask) for j in range(n+1)]
        z,counts=expand(tuple(range(n)),mask)
        assert z==ref and z[0]==0
        assert all(2*counts[r] <= (k*(k-1))**r for r in range(1,n+1))
        assert all(abs(z[r]) <= counts[r] for r in range(1,n+1))
        # Truncating exactly at rank L retains all and only final terms below L.
        for L in range(1,n+1):
            for m in [4*k*k,11*k*k+1]:
                tail=sum(abs(z[r])*m**(n-r) for r in range(L,n+1))
                assert tail <= (k*k)**L*m**(n-L)
    print('empty polynomial:',n,k,len(examples),'inputs,',len(parts),'partitions')


def projection():
    # N=5,t=4,k=3. Test PB on a basis for B intersected with C.
    edges=sets(5,3)
    sub=[sum(1<<j for j,e in enumerate(edges) if set(e)<=set(u)) for u in sets(5,4)]
    size=1<<len(edges)
    H=[sum(not (D&U) for U in sub) for D in range(size)]
    B=[s for s in range(size) if any(s&U==s for U in sub)]
    assert all(sum(1 for D in range(size) if not D&(U|V))<=size//2**7
               for U,V in combinations(sub,2))
    assert all(abs(int(h>0)-h)<=comb(h,2) for h in H)
    assert all(sum(1 for s in B if s&~U==x)<=4*2**(4-3)
               for U in sub for x in set(s&~U for s in B) if x)
    def project(u):
        return fwht([a*int(h>0) for a,h in zip(fwht(u),H)])
    for s in set(B)-set(sub):
        u=[0]*size; u[s]=1
        for U in sub:
            u[U]=-int(s&U==s)
        z=project(u)
        for U in sub:
            assert sum(z[x] for x in B if x&U==x)==0
        assert project(z)==[size*x for x in z]
        f=[(-1)**x.bit_count()*(size*a-b) for x,(a,b) in enumerate(zip(u,z))]
        assert all(c==0 or all(d&U!=U for U in sub) for d,c in enumerate(fwht(f)))
    print('finite projection:',len(B)-len(sub),'basis vectors on cube of size',size)


def quotient_support():
    # From N=4,t=4,k=3 to n=5. The finite coefficient at the empty graph
    # is 15, other values are (-1)^(edges+1). Keep repeated images only once.
    base=sets(4,3); edges=sets(5,3)
    copies=[sum(1<<j for j,e in enumerate(edges) if set(e)<=set(u)) for u in sets(5,4)]
    count=0
    for p in partitions(5):
        if max(p)>=4:continue
        images=[tuple(sorted(p[i] for i in e)) for e in edges]
        bits=[1<<base.index(e) if e in base else 0 for e in images]
        Q=[0]
        for b in bits:Q += [old|b for old in Q]
        vals=[15 if x==0 else (-1)**(x.bit_count()+1) for x in Q]
        assert all(c==0 or all(d&U!=U for U in copies) for d,c in enumerate(fwht(vals)))
        count+=1
    print('simple quotient support:',count,'partitions')


def reflections():
    # Nontrivial signed operator on four bits with one forbidden triple.
    probs=[F(1,5),F(2,3),F(1,2),F(7,8)]
    words=list(product(range(2),repeat=4))
    D=[d for d in words if sum(d[:3])<3]
    # Signed coefficient test. Check every matrix entry and product eigenvector.
    coeff={d:(-1)**sum(d)*(i+1) for i,d in enumerate(D)}
    def R(i,a,b):
        return 2*(probs[i] if b else 1-probs[i])-int(a==b)
    def matrix(x,y):
        return sum(coeff[d]*prod(R(i,a,b) if d[i] else int(a==b)
                                 for i,(a,b) in enumerate(zip(x,y))) for d in D)
    T=[[matrix(x,y) for y in words] for x in words]
    for x,row in zip(words,T):
        assert all(w==0 for w,y in zip(row,words) if all(x[i]!=y[i] for i in range(3)))
    for s in words:
        eig=sum(coeff[d]*(-1)**sum(a*b for a,b in zip(s,d)) for d in D)
        v=[prod(a-q for a,q,b in zip(x,probs,s) if b) for x in words]
        assert [sum(a*b for a,b in zip(row,v)) for row in T]==[eig*x for x in v]
    print('signed reflections:',len(words),'biased product eigenvectors')


def interpolation():
    for L in (3,4,5,8,11,17,32,51):
        nodes=[F(1,L**8//(j*j)) for j in range(1,L+1)]
        weights=[prod(y/(y-x) for y in nodes if y!=x) for x in nodes]
        assert sum(map(abs,weights))<=4*L
        for r in range(L):
            assert sum(w*x**r for x,w in zip(nodes,weights))==int(r==0)
    print('exact interpolation: 8 sizes through L=51')


def cylinders():
    # Two tetrahedra with a common edge, one extra free edge, two fixed edges.
    # Every nonempty maximal separated pair is a rectangle of common neighbors.
    edges = sets(5, 3)
    copies = [{i for i, e in enumerate(edges) if set(e) <= set(u)}
              for u in sets(5, 4)]
    first, second = copies[:2]
    extra = min(set(range(len(edges))) - first - second)
    half = F(1, 2)
    for fair, biased in [(first | second, {extra}), (first, (second-first) | {extra}),
                         (set(), first | second | {extra}), (set(), set())]:
        free = sorted(fair | biased)
        biases = [half if e in fair else F(1+(e % 3), 5) for e in free]
        # Words index the support. Fixed bits cancel from all differences.
        words = range(1 << len(free))
        masses = [prod(p if x >> i & 1 else 1-p for i,p in enumerate(biases))
                  for x in words]
        assert sum(masses) == 1
        def mask(J):
            return sum(1 << free.index(e) for e in J)
        possible = [mask(J) for J in copies if J <= set(free)]
        adj = [frozenset(y for y in words if any((x^y) & J == J for J in possible))
               for x in words]
        # All possible nonempty intersections of rows, then complete the other side.
        choices = set()
        for row in adj:
            choices |= {row} | {old & row for old in choices}
        equal = set()
        for right in choices - {frozenset()}:
            left = frozenset(x for x in words if right <= adj[x])
            product_mass = prod(sum(masses[x] for x in side) for side in (left,right))
            assert product_mass <= F(1, 4**4)
            if product_mass == F(1, 4**4):
                equal.add((left,right))
        expected = set()
        for J in copies:
            if J <= fair:
                j = mask(J)
                for a in {x & j for x in words}:
                    expected.add((frozenset(x for x in words if x & j == a),
                                  frozenset(y for y in words if y & j == j ^ a)))
        assert equal == expected
        print('cylinders:', len(words), 'support points,', len(choices - {frozenset()}),
              'maximal pairs,', len(equal), 'ordered equalities')
    # For n=t=4, only the full graph passes the self-pair test.
    full = (1 << comb(4,3))-1
    for x in range(full+1):
        assert [y for y in range(full+1) if x & y == full] == ([full] if x == full else [])
        assert [y for y in range(full+1) if x ^ y == full] == [full ^ x]


def scales():
    for t in (2048, 2049, 4096):
        M = comb(t,2)
        for k in range(3,t-1):
            M = M*(t-k+1)//k
            # bit_length is a strict upper bound on log2(M).
            assert k*M//t > 25*t*M.bit_length()
            assert M >= t >= k and M**6 >= 4*k*k
            # (2/M^4)^M <= M^-4 and the final certificate bound is strict.
            assert M >= 4 and 12 + 4*M < M**3
        print('integer sufficient estimates at t=%d, all 3 <= k <= %d' % (t,t-2))


if __name__=='__main__':
    empty_quotient(5,3,range(1,1024))
    empty_quotient(5,4,range(1,32))
    empty_quotient(6,3,[1,3,17,123,65537,2**20-1])
    projection()
    quotient_support()
    reflections()
    interpolation()
    cylinders()
    scales()
