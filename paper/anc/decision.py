"""4D binary commuting Pauli algorithm. Standard library only. See the paper on the four-dimensional period.
Promise: a common all-plus sector on large tori. The phase and positive costs
are immaterial under this promise. No numerical guesses about large periods.

Use python -I -B decision.py for the built-in examples, or pass a JSON file
with {"qubits":q,"columns":[[[row,a,b,c,d], ...], ...]}. Each column is
a generator. Each term is X (row 0..q-1) or Z (row q..2q-1) with four
signed integer offsets. Include both terms for a Y. Terms add modulo two.
"""
from itertools import combinations, product, permutations, count
from collections import defaultdict
from heapq import heappush, heappop
from math import prod
import json
import sys

ZERO = (0,)*4
AXES = [tuple(int(i == j) for j in range(4)) for i in range(4)]


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def neg(a):
    return tuple(-x for x in a)


def unit(i, e=ZERO):
    return {(i,e)}


def mul(v,e):
    return {(r,add(f,e)) for r,f in v}


def dual(A, rows):
    """Columns of conjugate transpose, with number of original rows."""
    out = [set() for _ in range(rows)]
    for j,v in enumerate(A):
        for i,e in v:
            out[i].add((j,neg(e)))
    return out


def apply(A, v):
    r = set()
    for j,e in v:
        r ^= mul(A[j],e)
    return r


def divides(a,b):
    return all(x <= y for x,y in zip(a,b))


def minimum(v):
    if not v:
        return ZERO
    return tuple(map(min,zip(*(e for i,e in v))))


class Basis:
    """Polynomial module basis, over F2. No truncated search."""
    def __init__(self, columns, cut=0):
        self.cut = cut
        self.vec = []
        self.lead = []
        self.byrow = defaultdict(list)
        self.pairs = []
        for v in columns:
            self.insert(set(v))
        while self.pairs:
            _,i,j,m = heappop(self.pairs)
            self.insert(mul(self.vec[i], sub(m,self.lead[i][1])) ^
                        mul(self.vec[j], sub(m,self.lead[j][1])))

    def key(self,t):
        i,e = t
        return (i < self.cut, sum(e), e, i)

    def head_reduce(self,v):
        while v:
            r,e = max(v,key=self.key)
            for j in self.byrow[r]:
                a = self.lead[j][1]
                if divides(a,e):
                    v ^= mul(self.vec[j], sub(e,a))
                    break
            else:
                break
        return v

    def insert(self,v):
        v = self.head_reduce(v)
        if not v:
            return
        r,e = max(v,key=self.key)
        j = len(self.vec)
        for i in self.byrow[r]:
            m = tuple(map(max, zip(e,self.lead[i][1])))
            heappush(self.pairs,(sum(m),i,j,m))
        self.vec.append(v)
        self.lead.append((r,e))
        self.byrow[r].append(j)

    def minimal(self):
        for j,(r,e) in enumerate(self.lead):
            if not any(i != j and divides(self.lead[i][1],e)
                       for i in self.byrow[r]):
                yield self.vec[j]


def kernel(A, rows):
    """Clear monomial denominators per column. Eliminate target rows on
    graph columns. Laurent localization is flat. Undo column scalings."""
    shifts = [neg(minimum(v)) for v in A]
    graph = [mul(v,shifts[i]) ^ unit(rows+i) for i,v in enumerate(A)]
    b = Basis(graph, rows)
    out = []
    seen = set()
    for v in b.minimal():
        if any(i < rows for i,e in v):
            continue
        w = {(j-rows, add(e,shifts[j-rows])) for j,e in v}
        w = mul(w,neg(minimum(w)))
        assert not apply(A,w)
        if frozenset(w) not in seen:
            seen.add(frozenset(w))
            out.append(w)
    return out


def lift5(v):
    """Use t=(x1 x2 x3 x4)^(-1) for ideal membership."""
    out = set()
    for r,e in v:
        h = max(0,-min(e))
        out.add((r,tuple(x+h for x in e)+(h,)))
    return out


class LaurentImage:
    def __init__(self,A,rows):
        rel = [unit(i,(0,)*5) ^ unit(i,(1,)*5) for i in range(rows)]
        self.b = Basis([lift5(v) for v in A] + rel)
    def has(self,v):
        return not self.b.head_reduce(lift5(v))


def scale(e,m):
    return tuple(m*x for x in e)


def delta(v,e,m):
    return v ^ mul(v,scale(e,m))


def ratio(v,e,s,k):
    w = set()
    for x in range(0,k,s):
        w ^= mul(v,scale(e,x))
    return w


def unimodular(W):
    d = 0
    for p in permutations(range(4)):
        inv = sum(p[i]>p[j] for i,j in combinations(range(4),2))
        d += (-1)**inv * prod(W[i][p[i]] for i in range(4))
    return abs(d)==1


def candidates():
    """Fair enumeration. Test small standard choices first."""
    for t in range(1,9):
        yield AXES,t
    for h in count(1):
        directions = [v for v in product(range(-h,h+1),repeat=4) if v!=ZERO]
        # Ordered bases are allowed. Sign/order repeats are harmless.
        for W in permutations(directions,4):
            if unimodular(W):
                for t in range(1,h+1):
                    yield W,t


def find_period(D,D1,D2,fr,g0,g1):
    # M=ker D1*, E=ker D2*/im D1*. E0=M/im D*.
    dd = dual(D1,g0)
    cycles = kernel(dual(D2,g1),len(D2))
    boundaries = LaurentImage(dd,g1)
    if all(boundaries.has(v) for v in cycles):
        return 0
    s = next(l for l in count(1)
             if all(boundaries.has(delta(v,e,l)) for e in AXES for v in cycles))
    M = kernel(dd,g1)
    dstar = dual(D,fr)
    im = LaurentImage(dstar,g0)
    if all(im.has(v) for v in M):
        return 2*s
    for W,t in candidates():
        k = s*t
        for i in range(3):
            image = LaurentImage(dstar+[delta(v,W[i],s) for v in M],g0)
            if not all(image.has(ratio(v,W[j],s,k))
                       for j in range(i+1,4) for v in M):
                break
        else:
            return 2*k


def intkernel(columns):
    basis = {}
    for j,x in enumerate(columns):
        v = 1<<j
        while x:
            i = x.bit_length()-1
            if i not in basis:
                basis[i] = (x,v)
                break
            a,b = basis[i]
            x ^= a
            v ^= b
        else:
            yield v


def finite_test(q,D,fr,L):
    """Physical columns are first in F. Project ker D* onto those slots.
    Commutator nonzero is invariant under the physical lambda swap."""
    n = L**4
    m = q*n
    mask = (1<<(2*m))-1
    def columns():
        for v in dual(D,fr):
            for e in product(range(L), repeat=4):
                u = 0
                for r,f in v:
                    pos = r
                    for x,y in zip(e,f):
                        pos = L*pos+(x+y)%L
                    u ^= 1<<pos
                yield u
    low = (1<<m)-1
    seen = []
    for w in intkernel(columns()):
        w &= mask
        if not w:
            continue
        a,b = w&low,w>>m
        if any(((a&d)^(b&c)).bit_count()%2 for c,d in seen):
            return True
        seen.append((a,b))
    return False


def decide(q,S):
    assert q>=0 and all(0<=r<2*q and len(e)==4 for v in S for r,e in v)
    sd = dual(S,2*q)
    eps = sd[q:]+sd[:q]
    if any(apply(eps,v) for v in S):
        raise ValueError("Noncommuting translates")
    rel = kernel(S,2*q)
    J = kernel(dual(rel,len(S)),len(rel))
    # Rather than append duplicate generators, keep all physical columns
    # and any needed virtual generators. This also fixes the lift A.
    physical = LaurentImage(eps,len(S))
    F = eps + [v for v in J if not physical.has(v)]
    D = kernel(F,len(S))
    D1 = kernel(D,len(F))
    D2 = kernel(D1,len(D))
    H = find_period(D,D1,D2,len(F),len(D),len(D1))
    if H == 0:
        return {"period":1,"reason":"E=0","cofinite":False,"infinite":False}
    m = H
    while m%2==0:
        m //= 2
    sample = {}
    def test(L):
        if L not in sample:
            sample[L] = finite_test(q,D,len(F),L)
        return sample[L]
    powers = [1<<b for b in range((H//m).bit_length())]
    cofinite = all(test(L) for L in powers)
    infinitely = any(test(L) for L in powers) or any(test(m*L) for L in powers)
    return {"period":H, "tested":sample, "cofinite":cofinite,"infinite":infinitely}


def koszul(level, polys=None):
    """Qubits in degree level, X below, Z above."""
    p = polys or [[ZERO,e] for e in AXES]
    cells = list(combinations(range(4),level))
    q = len(cells)
    S = []
    for J in combinations(range(4),level-1):
        v = set()
        for a,I in enumerate(cells):
            if set(J)<=set(I):
                i, = set(I)-set(J)
                for e in p[i]:
                    v ^= unit(a,neg(e))
        S.append(v)
    for J in combinations(range(4),level+1):
        v = set()
        for a,I in enumerate(cells):
            if set(I)<=set(J):
                i, = set(J)-set(I)
                for e in p[i]:
                    v ^= unit(q+a,e)
        S.append(v)
    return q,S


def examples():
    x,y,z,w = AXES
    f = [ZERO,x,y,z]
    g = [ZERO,add(x,y),add(y,z),add(z,x)]
    haah = (2, [{(0,e) for e in f}|{(1,e) for e in g},
                {(2,neg(e)) for e in g}|{(3,neg(e)) for e in f}])
    def special(first):
        return koszul(2,[first,[ZERO,y],[ZERO,z],[ZERO,w]])
    face = koszul(2)
    yield "face",face,(True,True)
    yield "edge",koszul(1),(False,False)
    yield "haah_stack",haah,(False,False)
    yield "sheared",special([ZERO,x,y,scale(y,2)]),(True,True)
    yield "order_three",special([ZERO,x,scale(x,2)]),(False,True)
    q,thick = special([ZERO,scale(x,2)])
    yield "thick",(q,thick),(True,True)
    def filtered(c,p):
        ans = set()
        for e in p:
            ans ^= mul(c,e)
        return ans
    yield "even_only",(q,[delta(c,x,1) for c in thick[:4]]+thick[4:]),(False,True)
    yield "filtered",(q,[filtered(c,[ZERO,x,y]) for c in face[1][:4]]+face[1][4:]),(True,True)
    yield "mixed_degree",special([ZERO,x,scale(x,2),scale(x,4)]),(True,True)
    yield "face_and_edge",(10,
         [{(r if r<6 else r+4,e) for r,e in v} for v in face[1]]+
         [{(r+6 if r<4 else r+12,e) for r,e in v} for v in koszul(1)[1]]),(True,True)
    yield "stars_only",(6,face[1][:4]),(False,False)


def main():
    if len(sys.argv)==2 and sys.argv[1].endswith('.json'):
        with open(sys.argv[1], encoding='utf-8') as f:
            data = json.load(f)
        cols = []
        for seq in data['columns']:
            v = set()
            for i,*e in seq:
                v ^= unit(i,tuple(e))
            cols.append(v)
        print(json.dumps(decide(data['qubits'],cols)))
        return
    for name,args,expected in examples():
        if len(sys.argv)>1 and name not in sys.argv[1:]:
            continue
        result = decide(*args)
        print(name,json.dumps(result),flush=True)
        assert (result["cofinite"],result["infinite"])==expected


if __name__=="__main__":
    main()

