"""Direct physical-coordinate diagnostics. Standard library only."""
import itertools as it
import json
from fractions import Fraction
from pathlib import Path


def span(rows):
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length() - 1
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    return basis


def toric(d, L):
    coords = list(it.product(range(L), repeat=d))
    cells = [{(a, I): n for n, (a, I) in enumerate(it.product(
        coords, it.combinations(range(d), k)))} for k in range(d+1)]

    def boundary(k):
        rows = []
        for a, I in cells[k]:
            r = 0
            for i in I:
                J = tuple(j for j in I if j != i)
                t = list(a)
                t[i] = (t[i] + 1) % L
                r ^= 1 << cells[k-1][a, J]
                r ^= 1 << cells[k-1][tuple(t), J]
            rows.append(r)
        return rows

    def apply(columns, vec):
        result = 0
        while vec:
            bit = vec & -vec
            vec -= bit
            result ^= columns[bit.bit_length()-1]
        return result

    d2, d3 = boundary(2), boundary(3)
    assert all(not apply(d2, w) for w in d3)
    r2, r3 = len(span(d2)), len(span(d3))
    n = len(d2)
    wz = r3
    wx = n - r3 if d == 3 else r2
    return [d, L, n, r2, r3, wx, wz, 2*(n-wx-wz)]


def splitpowers(p, a, j):
    m, N = p**a, p**(a-1+j)
    poly = {(0, 0): 1}
    for _ in range(N):
        z = {}
        for (x, y), c in poly.items():
            for t in [(x,y), (x+1,y), (x,y+1)]:
                z[t] = (z.get(t, 0) + c) % m
        poly = {t: c for t, c in z.items() if c}
    assert poly.pop((0,0)) == 1
    s = p**j
    assert all(x % s == y % s == 0 for x,y in poly)
    digits = [(x//s, y//s, poly[x,y]) for x,y in sorted(poly)]
    base = p**4
    places = set()
    for lo, hi in it.combinations(range(1, 8), 2):
        for x,y,_ in digits:
            for z,w,_ in digits:
                r = (x*base**lo + z*base**hi, y*base**lo + w*base**hi)
                assert r not in places and r != (0,0)
                places.add(r)
    return [p,a,j,N,digits,len(places)]


def masks(L):
    # Multiplication by 1+x+x^2 on the cyclic shift ring.
    def rot(x,j):
        j %= L
        return ((x << j) | (x >> (L-j))) & ((1 << L)-1)

    def f(x):
        return x ^ rot(x,1) ^ rot(x,2)

    units = range(1 << L)
    syndromes = sorted(set(map(f, units)))
    cycles = [w for w in units if not f(w)]
    v = [1]
    for j in range(5):
        s = 2**j
        v.append(v[j] ^ rot(v[j],s) ^ rot(v[j],2*s))
    trials = []
    for j in range(1,6):
        for i in range(j):
            w = v[i] ^ rot(v[j],2**i) ^ rot(v[j],2**(i+1))
            trials.append((w, f(w) ^ 1))
    good = []
    rankhist = [0]*(L+1)
    for M in units:
        choices = []
        for t in range(L):
            w = next((rot(u,t) for u,h in trials if not (rot(h,t) & ~M)), None)
            if w is None:
                break
            choices.append(w)
        if len(choices) != L:
            continue
        cols = [(1<<t) ^ choices[t] ^ choices[(t+1)%L] ^ choices[(t+2)%L]
                for t in range(L)]
        assert all((f(c) & ~M)==0 for c in cols)
        rank = len(span(cols))
        assert len(span(cols + cycles)) == rank
        rankhist[rank] += 1
        good.append(M)
    # On a joint eigenvector each non-erased weight is 3 or 1, erased weight 1.
    masses = []
    for y in syndromes:
        num = sum(3**(L-(y|M).bit_count()) for M in good)
        den = 2**(2*L-y.bit_count())
        masses.append(Fraction(num,den))
    assert len(good) > 0 and min(masses) > 0
    return [L,len(cycles),len(good),rankhist,str(min(masses)),str(max(masses))]


data = {
    'masks': [masks(L) for L in [6,9,12]],
    'powers': [splitpowers(*args) for args in [(2,2,4),(2,3,4),(3,2,3),(5,2,2)]],
    'toric': [toric(d,L) for d in [3,4] for L in [2,3,4]]
}
output = json.dumps(data,sort_keys=True,indent=2) + '\n'
Path('direct.run.json').write_bytes(output.encode('ascii'))
print(json.dumps(data, sort_keys=True))

