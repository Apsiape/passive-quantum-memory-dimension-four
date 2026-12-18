"""Independent finite dimensions and identities. python -I -B ranks.py"""
from itertools import product, combinations
from math import prod
from fractions import Fraction
from pathlib import Path
import runpy

class PairError(ValueError):
    """A triple fails the private-pair identities."""


def pair(plus, minus):
    # Each one-site column is (output bit, amplitude).
    columns = dict(I=((0,1),(1,1)), X=((1,1),(0,1)),
                   Y=((1,1j),(0,-1j)), Z=((0,1),(1,-1)))
    def act(word,x):
        a,c = columns[word[0]][x//2]
        b,d = columns[word[1]][x%2]
        return 2*a+b,c*d

    for s,ops,kind in [(1,plus,'positive'),(-1,minus,'negative')]:
        if len(ops)!=3 or any(len(w)!=2 or set(w)-columns.keys() for w in ops):
            raise PairError('malformed '+kind+' Pauli triple')
        if any(w.count('Y')%2 for w in ops):
            raise PairError('nonreal '+kind+' Pauli operator')
        def apply(indices,x):
            phase=1
            for i in indices:
                x,c=act(ops[i],x)
                phase*=c
            return x,phase
        for x in range(4):
            for i,j in combinations(range(3),2):
                if apply((i,j),x)!=apply((j,i),x):
                    raise PairError('noncommuting '+kind+' Pauli triple')
            if apply((0,1,2),x)!=(x,s):
                raise PairError('wrong product of '+kind+' Pauli triple')
        # Trace of the joint spectral projector, expanded over eight subsets.
        traces={}
        for mask in product((0,1),repeat=3):
            indices=[i for i in range(3) if mask[i]]
            traces[mask]=sum(c for x in range(4)
                             for y,c in [apply(indices,x)] if y==x)
        mult={}
        for v in product((-1,1),repeat=3):
            m=sum(t*prod(a**b for a,b in zip(v,mask))
                  for mask,t in traces.items())/8
            if m!=int(prod(v)==s):
                raise PairError('wrong joint spectrum of '+kind+' Pauli triple')
            mult[v]=int(m.real)
        for h in [Fraction(3,2),Fraction(5,1),Fraction(53,3)]:
            def total(t):
                return sum(m*h**(a+b+t*c) for (a,b,c),m in mult.items())
            tanh=(h*h-1)/(h*h+1)
            if total(1)/total(-1)!=(1+s*tanh**3)/(1-s*tanh**3):
                raise PairError('wrong partition ratio for '+kind+' Pauli triple')
    print("Pauli triple signs and six exact partition ratios agree.")


def pictures():
    # A tiny matched-picture model. A marked start must abut its delimiter
    # on the right, AND send it a separate bond at displacement n.
    # t=1/2, D=8. Six dummies use the private fair sign.
    def one(L,n,permit):
        A = list(product((-1,1),repeat=L))
        z = sum(prod(16+permit[i]*a[i]*b[i]+a[i-1]*b[(i-n)%L]
                     for i in range(L)) for a in A for b in A)
        explicit = Fraction(z,4**L*16**L)
        matched = []
        for word in product(range(3),repeat=L):
            if all((word[i]!=1 or permit[i]) and
                   (word[i]==1)==(word[(i+1)%L]==2) and
                   (word[i]==1)==(word[(i+n)%L]==2) for i in range(L)):
                matched.append(sum(x!=0 for x in word))
        via_tiles = sum(Fraction(1,16)**k for k in matched)
        assert explicit==via_tiles
        return sorted(matched)
    assert one(5,3,[1]*5)==[0]
    assert one(6,3,[1]*6)==[0,6,6]
    assert one(6,3,[1,0]*3)==[0,6]
    assert one(6,3,[0]*6)==[0]
    assert one(6,1,[1]*6).count(2)==6
    print("Five cyclic picture sums agree. L=6, offset 3 has two false pictures of size 6.")

def rank(columns):
    pivots = {}
    for w in columns:
        while w:
            r = w.bit_length()
            if r not in pivots:
                pivots[r] = w
                break
            w ^= pivots[r]
    return len(pivots)

def parity():
    for L in [2,3,4]:
        sites = list(product(range(L),repeat=4))
        pos = {p:i for i,p in enumerate(sites)}
        def stars(i):
            for a in sites:
                for j in range(4):
                    if i!=j:
                        b = list(a)
                        b[j] = (b[j]-1)%L
                        yield (1<<pos[a]) ^ (1<<pos[tuple(b)])
        assert rank(stars(0))==L**4-L
        assert rank([*stars(0),*stars(1)])==L**4-1
    print("Two star species leave exactly one parity at sides 2, 3 and 4.")

def shear():
    # Two overlapping enabled rows XX and ZZ on two A slots. In V=(x|z)
    # take a rank-one X projection killing XX and its transpose on Z.
    # These implement K(XX)=0 and K(ZZ)=ZZ.
    def omega(u,v):
        return (((u&3)&(v>>2))^((v&3)&(u>>2))).bit_count()%2
    def K(v):
        x,z = v&3,v>>2
        return (x.bit_count()%2) | ((3*(z&1))<<2)
    def transform(u):
        a,b = u&15,u>>4
        c = K(a^b)
        return u^c^(c<<4)
    def form(u,v):
        return omega(u&15,v&15)^omega(u>>4,v>>4)
    assert transform(3)==3 and transform(12)==12<<4
    for u in range(256):
        assert transform(transform(u))==u
        if u&15==u>>4:
            assert transform(u)==u
        for v in range(256):
            assert form(u,v)==form(transform(u),transform(v))
    print("Doubled-label shear: two overlapping rows, 256 labels and 65536 pairings pass.")


def independent():
    dimensions={}
    # For the unfiltered models the positive-degree Koszul resolution
    # gives W=the periodized infinite stabilizers. When the stars are
    # multiplied by h, B_X=h ker(S_Z^t), B_Z=ker(S_X^t) for the original
    # list. Check for a surviving cross pairing via image/quotient ranks
    # without using the decision procedure's Laurent syzygy algorithm.
    ns = runpy.run_path(str(Path(__file__).with_name("decision.py")))
    examples = {name:args for name,args,_ in ns["examples"]()}
    def test(base,h,L):
        sites = list(product(range(L),repeat=4))
        n = len(sites)
        lookup = {p:i for i,p in enumerate(sites)}
        def shifted(i,f):
            return lookup[tuple((a+b)%L for a,b in zip(sites[i],f))]
        def expand(v,k):
            for i in range(n):
                w = 0
                for j,f in v:
                    w ^= 1<<((j-k)*n+shifted(i,f))
                yield w
        q,S = examples[base]
        X = [w for v in S[:4] for w in expand(v,0)]
        Z = [w for v in S[4:] for w in expand(v,q)]
        # dim( h ker Z^t + im X) - rank X
        # = rank [[Z^t,0],[h,X]] - rank Z - rank X.
        def cols():
            trans = [0]*(q*n)
            for i,v in enumerate(Z):
                while v:
                    low = v & -v
                    trans[low.bit_length()-1] |= 1<<i
                    v ^= low
            for j in range(q):
                for i in range(n):
                    w = trans[j*n+i]
                    for f in h:
                        w ^= 1<<(len(Z)+j*n+shifted(i,f))
                    yield w
            for x in X:
                yield x << len(Z)
        return rank(cols())-rank(Z)-rank(X)
    zero = (0,)*4
    x,y,*_ = ns["AXES"]
    for name,base,h,expect in [
            ("face","face",[zero],[6]*4),
            ("sheared","sheared",[zero],[6]*4),
            ("order_three","order_three",[zero],[0,0,12,0]),
            ("thick","thick",[zero],[6,12,6,12]),
            ("even_only","thick",[zero,x],[0,6,0,6]),
            ("filtered","face",[zero,x,y],[6]*4),
            ("mixed_degree","mixed_degree",[zero],[6]*4)]:
        values = [test(base,h,L) for L in range(1,5)]
        print(name,"independent log2(r_L), L=1..4",values)
        dimensions[name]=values
        assert values==expect
    # A free span has all physical annihilators as W, so B is isotropic.
    # Edge stars and the cubic stack are injective Laurent maps on
    # their generator types. The plaquettes of the edge model have
    # dual evaluations coming from the infinite coboundary, hence
    # W_X consists of periodized vertex stars. The Z part of B
    # is orthogonal to those, while its X part is exactly the stars.
    # Compute rank of the pairing between these parts by extracting
    # the periodized star matrix and its whole annihilator. For an
    # X-only list the complementary part of B is zero.
    def pairing(X,Z):
        return rank(sum(((u&v).bit_count()&1)<<j
                        for j,v in enumerate(Z)) for u in X)
    def nullspace(rows,m):
        pivot = {}
        for u in rows:
            while u:
                j = u.bit_length()-1
                if j not in pivot:
                    pivot[j] = u
                    break
                u ^= pivot[j]
        for k in range(m):
            if k not in pivot:
                v = 1<<k
                for j,u in sorted(pivot.items()):
                    v |= ((u&v).bit_count()&1)<<j
                yield v
    def checks(L,kind):
        xyzw = tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
        sites = list(product(range(L),repeat=4))
        addr = {e:i for i,e in enumerate(sites)}
        def expand(types):
            ans = []
            for base in sites:
                v = 0
                for j,delta in types:
                    z = tuple((a+b)%L for a,b in zip(base,delta))
                    v ^= 1<<(len(sites)*j+addr[z])
                ans.append(v)
            return ans
        if kind=="edge":
            X=expand([(i,e) for i in range(4) for e in
                      (zero,tuple(-t for t in xyzw[i]))])
            return pairing(X,list(nullspace(X,4*L**4)))
        if kind=="haah_stack":
            f = [zero,*xyzw[:3]]
            g = [zero]+[tuple(a+b for a,b in zip(i,j))
                         for i,j in combinations(xyzw[:3],2)]
            X=expand([(j,e) for j,col in enumerate([f,g]) for e in col])
            Z=expand([(j,tuple(-a for a in e))
                      for j,col in enumerate([g,f]) for e in col])
            return pairing(X,Z)
        if kind=="stars_only":
            # B is a subgroup of X since W contains every X.
            return pairing([1<<j for j in range(6*L**4)],[])
        if kind=="face_and_edge":
            return test("face",[zero],L)+checks(L,"edge")
        raise ValueError(kind)
    for kind in ("edge","haah_stack","stars_only","face_and_edge"):
        values = [checks(l,kind) for l in range(1,5)]
        print(kind,"independent log2(r_L), L=1..4",values)
        dimensions[kind]=values
        assert values == [6 if kind=="face_and_edge" else 0]*4
    return dimensions

def compare_gram(dimensions):
    # A second evaluation via the decision procedure's Laurent relations.
    # Keep every finite kernel vector and compute the whole commutator rank.
    ns=runpy.run_path(str(Path(__file__).with_name("decision.py")))
    def compute(q,S):
        sd=ns["dual"](S,2*q)
        eps=sd[q:]+sd[:q]
        rel=ns["kernel"](S,2*q)
        J=ns["kernel"](ns["dual"](rel,len(S)),len(rel))
        physical=ns["LaurentImage"](eps,len(S))
        F=eps+[v for v in J if not physical.has(v)]
        D=ns["kernel"](F,len(S))
        return ns["dual"](D,len(F))
    def finite(q,columns,L):
        n=L**4
        m=q*n
        coords=list(product(range(L),repeat=4))
        address={v:j for j,v in enumerate(coords)}
        def translates():
            for col in columns:
                for x in coords:
                    w=0
                    for row,off in col:
                        w ^= 1 << (row*n+address[tuple((a+b)%L for a,b in zip(x,off))])
                    yield w
        # Remove any dependencies after projection onto the physical slots.
        mask=(1<<(2*m))-1
        basis={}
        for w in ns['intkernel'](translates()):
            w &= mask
            while w:
                j=w.bit_length()-1
                if j not in basis:
                    basis[j]=w
                    break
                w ^= basis[j]
        # Build the map from physical slots to functionals on this basis.
        duals=[0]*(2*m)
        for i,w in enumerate(basis.values()):
            while w:
                j=w.bit_length()-1
                duals[(j+m)%(2*m)] |= 1<<i
                w ^= 1<<j
        def gram():
            for w in basis.values():
                col=0
                while w:
                    j=w.bit_length()-1
                    col ^= duals[j]
                    w ^= 1<<j
                yield col
        size=rank(gram())
        assert size%2==0
        return size//2
    assert len(dimensions)==11
    for name,(q,S),_ in ns['examples']():
        columns=compute(q,S)
        actual=[finite(q,columns,L) for L in range(1,5)]
        assert actual==dimensions[name],(name,actual,dimensions[name])
    print("All 44 independent log2(r_L) values match half the finite commutator rank.")



if __name__ == "__main__":
    import json
    table=json.loads(Path(__file__).with_name('compiled.json').read_bytes())
    pair(table['plus'],table['minus'])
    pictures()
    parity()
    shear()
    compare_gram(independent())

