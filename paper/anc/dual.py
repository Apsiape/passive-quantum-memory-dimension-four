"""Independent checks via characters, multinomials and the shifted Koszul complex."""
import json
from itertools import combinations, product
from fractions import Fraction
from math import comb
from pathlib import Path


def cyclic(n):
    # Each subset of positions indexes a character on the space of X labels.
    size = 1 << n
    chars = [0]*size
    for t in range(n):
        chars[1<<t] = sum(1<<j for j in range(size) if (j>>t)&1)
    for u in range(1,size):
        bit = u & -u
        chars[u] = chars[bit] ^ chars[u-bit]
    image = {0}
    for k in range(n):
        row = sum(1<<((k-i)%n) for i in range(3))
        image |= {x ^ row for x in image}
    ann = sum(1<<z for z in image)
    index = size//len(image)
    assert index == 4
    # Formal geometric series product for f^(2^j-1), unwrapped.
    def multiply(left,right):
        out = set()
        for x in left:
            out.symmetric_difference_update(x+y for y in right)
        return out

    def fold(poly,pos):
        mask = 0
        for s in poly:
            mask ^= 1<<((s+pos)%n)
        return mask

    b = [{2**j, 2**(j+1)} for j in range(6)]
    path = []
    for k in range(6):
        term = {0}
        for s in range(k):
            term = multiply(term, {0} | b[s])
        path.append(term)
    opts = [[] for _ in range(n)]
    for a in range(1,6):
        for c in range(a):
            residue = multiply(b[a], b[c])
            word = path[c] ^ multiply(b[c], path[a])
            for t in range(n):
                opts[t].append((fold(residue,t),fold(word,t)))
    hist = [0]*(n+1)
    weights = [0]*size
    for kept in range(size):
        responses = []
        for o in opts:
            admissible = [val for bits,val in o if bits & kept == 0]
            if not admissible:
                break
            responses.append(admissible[0])
        if len(responses) != n:
            continue
        rejecting = 0
        for i in range(n):
            moved = set([i, (i+1)%n, (i+2)%n])
            r_char = chars[1<<i]
            for pos in moved:
                r_char ^= chars[responses[pos]]
            rejecting |= r_char
            for k in range(n):
                if (kept>>k)&1:
                    y = sum(1<<((k-i)%n) for i in range(3))
                    assert (r_char>>y)&1 == 0
        fixed = ((1<<size)-1) ^ rejecting
        assert fixed & ~ann == 0
        dim = n - (fixed.bit_count().bit_length()-1)
        assert fixed.bit_count() == 2**(n-dim)
        hist[dim] += 1
        weights[kept] = 1
    # Contract the mask indicator with the 2x2 weight matrix, one axis at a time.
    for j in range(n):
        t = 1<<j
        for k in range(size):
            if not k&t:
                a,bv = weights[k], weights[k+t]
                weights[k],weights[k+t] = a+3*bv, a+bv
    probs = [Fraction(weights[z],4**n//(2**z.bit_count())) for z in image]
    return [n,index,sum(hist),hist,str(min(probs)),str(max(probs))]


def multinomial(p,a,j):
    scale = pow(p,j)
    degree = pow(p,a-1)*scale
    digits = []
    for y in range(degree+1):
        for x in range(degree+1-y):
            if x+y == 0:
                continue
            val = comb(degree,y)*comb(degree-y,x) % (p**a)
            if val:
                assert not ((x % scale) or (y % scale))
                digits.append((x//scale,y//scale,val))
    # Both coordinates have nonnegative digits below radix. Decode by Euclidean division.
    base = pow(p,4)
    assert all(max(x,y)<base and x+y>0 for x,y,_ in digits)
    count = comb(7,2)*len(digits)**2
    return [p,a,j,degree,sorted(digits),count]


def koszul(d,L):
    # Ring k[t_i]/((1+t_i)^L+1), differential contracting with the t_i.
    high = [s for s in range(1,L) if comb(L,s)%2]
    def rank(k):
        pivots = {}
        for I in combinations(range(d),k):
            for b in product(range(L-1,-1,-1), repeat=d):
                col = set()
                for t in I:
                    comp = tuple(v for v in I if v != t)
                    options = [b[t]+1] if b[t]<L-1 else high
                    for r in options:
                        col.add((comp, b[:t]+(r,)+b[t+1:]))
                while col:
                    w=min(col)
                    if w in pivots:
                        col.symmetric_difference_update(pivots[w])
                    else:
                        pivots[w] = col
                        break
        return len(pivots)
    r,s = rank(2),rank(3)
    sites = L**d*comb(d,2)
    betti = sites-r-s
    assert betti == comb(d,2)
    extra = betti if d == 3 else 0
    return [d,L,sites,r,s,r+extra,s,2*(betti-extra)]


report = dict(toric=[koszul(d,L) for d,L in product((3,4),(2,3,4))],
              masks=[cyclic(n) for n in range(6,13,3)],
              powers=[multinomial(p,a,j) for p,a,j in [(2,2,4),(2,3,4),(3,2,3),(5,2,2)]])
Path('dual.run.json').write_bytes((json.dumps(report,sort_keys=True,indent=2)+'\n').encode())
print(json.dumps(report,sort_keys=True))

