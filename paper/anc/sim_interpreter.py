"""Do the counter table and tile rows implement the
paper's two-stack program convention (program.tex, Section 15.2)?

Three independent levels are compared on many program integers u:
  (1) a direct interpreter of the program convention written from the paper text;
  (2) the 152-instruction counter machine in counter.json, executed literally;
  (3) the tape-level head dynamics read from the transition rows in tiles.gz,
      started from the bottom row prescribed in the paper (unary P=u on track 0,
      delimiter at column 8u), with the halting test of the top row.
Usage: python -I -B sim_interpreter.py . 512 32
"""
import sys, json, gzip
from pathlib import Path

if not __debug__:
    raise ValueError("enable assertions")
anc = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
code = json.loads((anc / 'counter.json').read_text(encoding='utf8'))

# ---------- (1) direct interpreter of the paper's program convention ----------
def bits_of(u):
    k = 0
    while True:
        yield (u >> k) & 1
        k += 1

def parse_records(u, nrec):
    g = bits_of(u)
    recs = []
    for _ in range(nrec):
        b0, b1, b2 = next(g), next(g), next(g)
        op = b0 + 2 * b1 + 4 * b2          # least significant first
        a = 0
        while next(g) == 1:
            a += 1
        b = 0
        while next(g) == 1:
            b += 1
        recs.append((op, a, b))
    return recs

def direct(u, maxsteps):
    # records beyond the encoded ones are all-zero padding: op 0, a=b=0 (stop 0)
    nrec = u.bit_length() + 2
    recs = parse_records(u, nrec)
    Ls = Rs = 0
    pc = 0
    for _ in range(maxsteps):
        op, a, b = recs[pc] if pc < len(recs) else (0, 0, 0)
        if op in (0, 1):
            return op
        if op in (2, 3):
            Ls = 2 * Ls + (op - 2); pc = a
        elif op in (4, 5):
            Rs = 2 * Rs + (op - 4); pc = a
        elif op == 6:
            bit = Ls & 1; Ls >>= 1; pc = a if bit == 0 else b
        else:
            bit = Rs & 1; Rs >>= 1; pc = a if bit == 0 else b
    return None

# ---------- (2) the counter machine of counter.json ----------
def counter(u, maxsteps):
    reg = [0] * 8
    reg[0] = u
    lab = 'start'
    steps = 0
    while steps < maxsteps:
        ins = code[lab]
        if ins[0] == 'H':
            return ins[1], steps
        if ins[0] == 'I':
            reg[ins[1]] += 1; lab = ins[2]
        else:
            r, z, s = ins[1], ins[2], ins[3]
            if reg[r] == 0:
                lab = z
            else:
                reg[r] -= 1; lab = s
        steps += 1
    return None, steps

# ---------- (3) tape level from tiles.gz rows ----------
rows = {}
with gzip.open(anc / 'tiles.gz', 'rt', encoding='ascii') as f:
    for s in f:
        j, x, a, w, e, y, b = json.loads(s)
        if a:   # a head at this site: deterministic update
            key = (j, x, a)
            assert key not in rows, key
            rows[key] = (w, e, y, b)
# head names in the order used by the tables (README): absence, returns, seeks, erases
names = ['.'] + ['b' + k for k in code] + ['s' + k for k in code if code[k][0] != 'H'] + \
        ['e' + k for k in code if code[k][0] == 'D']
assert len(names) == 383, len(names)
idx = {n: i for i, n in enumerate(names)}

def tag(i):
    return i if i < 8 else 8 + (i % 8)

def tape(u, maxrows, width):
    n = 8 * u
    assert width > n
    bits = [1 if (i < n and i % 8 == 0) else 0 for i in range(width)]
    pos, head = 0, idx['bstart']
    for t in range(maxrows):
        h = names[head]
        if h in ('bH0', 'bH1') and pos == 0:
            return int(h[-1]), t
        key = (tag(pos), bits[pos], head)
        if key not in rows:
            return ('stuck', h, pos), t
        w, e, y, b = rows[key]
        bits[pos] = y
        if w:      # move left, message -b on west edge
            pos -= 1; head = -w
        elif e:    # move right
            pos += 1; head = e
        else:
            head = b
        if pos < 0 or pos >= width:
            return ('off-tape', pos), t
    return None, maxrows

# ---------- programs ----------
def encode(recs):
    out = []
    for op, a, b in recs:
        out += [op & 1, (op >> 1) & 1, (op >> 2) & 1] + [1] * a + [0] + [1] * b + [0]
    return sum(bit << k for k, bit in enumerate(out))

fails = 0
# (a) hand programs exercising empty pop, push/pop order and both branches
hand = {
    'empty_popL_reads_0': [(6, 1, 2), (1, 0, 0)],                 # zero -> rec1 = H1
    'push1L_popL_one': [(3, 1, 0), (6, 3, 2), (1, 0, 0)],          # one -> rec2 = H1; zero -> padding H0
    'push0R_popR_zero': [(4, 1, 0), (7, 2, 3), (1, 0, 0)],         # zero -> rec2 = H1; one -> padding H0
    'push1R_popR_one': [(5, 1, 0), (7, 3, 2), (1, 0, 0)],
    'push0L_popL_zero': [(2, 1, 0), (6, 2, 3), (1, 0, 0)],
}
for name, recs in hand.items():
    u = encode(recs)
    d = direct(u, 1000)
    c, cs = counter(u, 5 * 10**7)
    ok = (d == c == 1)
    fails += not ok
    print(f'{name:20s} u={u:<9d} direct={d} counter={c} counter_steps={cs} {"ok" if ok else "FAIL"}', flush=True)

# (b) exhaustive: every program integer 1 <= u <= U1, direct vs counter machine
U1 = int(sys.argv[2]) if len(sys.argv) > 2 else 512
tot = halted = 0
for u in range(1, U1 + 1):
    d = direct(u, 200)
    c, cs = counter(u, 3 * 10**6)
    tot += 1
    if d is None and c is None:
        continue
    halted += 1
    if d != c:
        fails += 1
        print('MISMATCH direct/counter u=', u, d, c, flush=True)
print(f'exhaustive u=1..{U1}: {halted} halting programs, direct and counter agree unless reported', flush=True)

# (c) tape level from tiles.gz rows: every 1 <= u <= U2
U2 = int(sys.argv[3]) if len(sys.argv) > 3 else 32
tcount = 0
for u in range(1, U2 + 1):
    c, cs = counter(u, 3 * 10**6)
    if c is None:
        continue
    tp, tr = tape(u, 5 * 10**7, 8 * u + 2000)
    tcount += 1
    if tp != c:
        fails += 1
        print('MISMATCH counter/tape u=', u, c, tp, tr, flush=True)
print(f'tape level u=1..{U2}: {tcount} halting programs compared with the counter machine', flush=True)
print('ALL AGREE' if fails == 0 else f'{fails} FAILURES', flush=True)
if fails:
    raise SystemExit(1)
