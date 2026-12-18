"""Sparse powers, two-scale residuals, spacing and the first-success tail.

Scalar test model: one cyclic qudit of order m = p^a per cell of Z^d, the
syndrome of a shift word v is f*v (checks are translates of a fixed clock
pattern), so J = R is free, the charge c is the unit at the origin, v_e = 1 and
T = R/(f).  Words are executed one unit shift at a time; the syndrome after each
unit move is tracked exactly, so peaks are measured, not inferred.
"""
import itertools as it
import json
import math


def pmul(a, b, m):
    out = {}
    for x, c in a.items():
        for y, e in b.items():
            z = tuple(i + j for i, j in zip(x, y))
            out[z] = (out.get(z, 0) + c * e) % m
    return {k: v for k, v in out.items() if v}


def ppow(a, n, m, d):
    r = {(0,) * d: 1}
    base = dict(a)
    while n:
        if n & 1:
            r = pmul(r, base, m)
        base = pmul(base, base, m)
        n >>= 1
    return r


def subst(a, s):
    return {tuple(s * i for i in k): v for k, v in a.items()}


class Runner:
    """Executes words; tracks syndrome support size after every unit move."""

    def __init__(self, f, m):
        self.f = f
        self.m = m
        self.syn = {}
        self.nz = 0
        self.peak = 0
        self.moves = 0

    def unit(self, pos, times=1):
        for _ in range(times):
            self.moves += 1
            for x, c in self.f.items():
                z = tuple(i + j for i, j in zip(pos, x))
                old = self.syn.get(z, 0)
                new = (old + c) % self.m
                if old and not new:
                    self.nz -= 1
                    del self.syn[z]
                elif new and not old:
                    self.nz += 1
                    self.syn[z] = new
                elif new:
                    self.syn[z] = new
            if self.nz > self.peak:
                self.peak = self.nz


def make_plan(f, p, a, d):
    """Return h0, u, uinv and a recursive executor for v_{e,j}."""
    m = p ** a
    h0 = ppow(f, p ** (a - 1), m, d)
    zero = (0,) * d
    u = h0[zero]
    assert u % p == 1 % p, 'constant coefficient of h0 must be 1 mod p'
    uinv = pow(u, -1, m)
    v0 = {k: (uinv * c) % m for k, c in ppow(f, p ** (a - 1) - 1, m, d).items()}
    mult = ppow(h0, p - 1, m, d)          # h_0^{p-1}; h_j^{p-1} = mult(x^{p^j})

    def run_v(R, j, shift):
        if j == 0:
            for k, c in sorted(v0.items()):
                R.unit(tuple(s + t for s, t in zip(shift, k)), c)
            return
        sc = p ** (j - 1)
        for k, c in sorted(mult.items()):
            off = tuple(sc * t for t in k)
            for _ in range(c):
                run_v(R, j - 1, tuple(s + t for s, t in zip(shift, off)))

    return h0, u, uinv, run_v


def check_sparse(f, p, a, d, jmax):
    m = p ** a
    h0, u, uinv, run_v = make_plan(f, p, a, d)
    rows = []
    for j in range(jmax + 1):
        R = Runner(f, m)
        run_v(R, j, (0,) * d)
        gj = {k: (uinv * c) % m for k, c in subst(h0, p ** j).items()}
        gj = {k: c for k, c in gj.items() if c}
        assert R.syn == gj, ('final syndrome of v_{e,j} is not g_j', j)
        # direct check: v_{e,j} = u^{-1} f^{p^{j+a-1}-1}, so f*v = u^{-1} f^{p^{j+a-1}}
        direct = ppow(f, p ** (j + a - 1), m, d)
        assert {k: (uinv * c) % m for k, c in direct.items() if (uinv * c) % m} == gj
        rows.append(dict(j=j, moves=R.moves, peak=R.peak, final_support=len(R.syn)))
    return dict(f=str(sorted(f.items())), p=p, a=a, d=d, levels=rows)


def check_two_scale(f, p, a, d, pairs):
    m = p ** a
    h0, u, uinv, run_v = make_plan(f, p, a, d)
    zero = (0,) * d
    out = []
    for (i, j) in pairs:
        gi = {k: (uinv * c) % m for k, c in subst(h0, p ** i).items()}
        gj = {k: (uinv * c) % m for k, c in subst(h0, p ** j).items()}
        bi = {k: (-c) % m for k, c in gi.items() if k != zero and c}
        assert (1 - gi.get(zero, 0)) % m == 0
        bj = {k: (-c) % m for k, c in gj.items() if k != zero and c}
        R = Runner(f, m)
        run_v(R, i, zero)
        for k, c in sorted(bi.items()):
            for _ in range(c):
                run_v(R, j, k)
        # expected syndrome (1 - b_i b_j) c with c = unit at origin
        bb = pmul(bi, bj, m)
        expect = {k: (-c) % m for k, c in bb.items()}
        expect[zero] = (expect.get(zero, 0) + 1) % m
        expect = {k: c for k, c in expect.items() if c}
        assert R.syn == expect, ('two-scale identity fails', i, j)
        resid = [k for k in R.syn if k != zero]
        out.append(dict(i=i, j=j, moves=R.moves, peak=R.peak,
                        residual_places=len(resid),
                        max_residual_norm=max(max(abs(t) for t in k) for k in resid)))
    return out


def separation(f, p, a, d, lmax):
    """Distinctness and spacing of the formal residual places P0^l v + P0^h w."""
    m = p ** a
    h0 = ppow(f, p ** (a - 1), m, d)
    V = [k for k in h0 if any(k)]
    rad = max(max(abs(t) for t in k) for k in V)
    s = 1
    while p ** s <= 2 * rad + 1:
        s += 1
    P0 = p ** s
    res = []
    for l0 in range(1, 3):
        pts = {}
        for l in range(l0, lmax):
            for h in range(l + 1, lmax + 1):
                for v in V:
                    for w in V:
                        z = tuple(P0 ** l * x + P0 ** h * y for x, y in zip(v, w))
                        assert z not in pts, 'collision of residual places'
                        pts[z] = (l, h)
        pl = list(pts)
        mind = min(max(abs(x - y) for x, y in zip(A, B))
                   for A, B in it.combinations(pl, 2))
        res.append(dict(l0=l0, P0=P0, places=len(pl), min_sup_distance=mind,
                        bound=P0 ** l0, ok=mind >= P0 ** l0))
    return res


def tails(zeta=0.02, A=1.0, l0=1, Hs=(10, 20, 40, 80, 160)):
    """Compare sum_h (#choices) e^{A h} Pr(first success at level h)."""
    out = []
    for H in Hs:
        two = one = 0.0
        q = 1 - zeta
        for h in range(l0 + 1, H + 1):
            n_before = (h - 1 - l0) * (h - l0) // 2   # pairs with level < h
            n_at = h - l0
            pr2 = q ** n_before * (1 - q ** n_at)
            two += (1 + h) ** 2 * math.exp(A * h) * pr2
            pr1 = q ** (h - 1 - l0) * zeta
            one += (1 + h) * math.exp(A * h) * pr1
        out.append(dict(H=H, two_scale_sum=two, one_scale_sum=one))
    return out


if __name__ == '__main__':
    F2 = {(0, 0): 1, (1, 0): 1, (0, 1): 1}
    F3d = {(0, 0, 0): 1, (1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}
    F2b = {(0, 0): 1, (1, 0): 1, (0, 1): 1, (1, 1): 1, (2, 0): 1}
    report = {
        'sparse': [check_sparse(F2, 2, 1, 2, 9),
                   check_sparse(F2, 2, 2, 2, 5),
                   check_sparse(F2, 3, 1, 2, 5),
                   check_sparse(F3d, 2, 1, 3, 7),
                   check_sparse(F2b, 2, 1, 2, 6)],
        'two_scale': [check_two_scale(F2, 2, 1, 2, [(0, 3), (1, 4), (2, 6), (3, 7)]),
                      check_two_scale(F2, 2, 2, 2, [(0, 2), (1, 3), (1, 4)]),
                      check_two_scale(F2, 3, 1, 2, [(0, 2), (1, 3)])],
        'separation': [separation(F2, 2, 1, 2, 6), separation(F2, 2, 2, 2, 5),
                       separation(F3d, 2, 1, 3, 5)],
        'tails': tails(),
    }
    with open('sparse_two_scale.run.json', 'w') as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report)[:4000])
