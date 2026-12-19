"""Independent double counts on examples, and tests of the sampling argument."""
from collections import Counter
from itertools import combinations as choose, combinations_with_replacement as multi
from math import comb, prod
from random import Random

from check import SCALE, block_weight, need

V = frozenset(range(19))


def subs(s, k):
    return [frozenset(t) for t in choose(sorted(s), k)]


P, T, B, U, W = [subs(V, k) for k in range(2, 7)]
PAIRS = {t: subs(t, 2) for t in T + U}
FACES = {b: frozenset(subs(b, 3)) for b in B + U + W}


def cyclic():
    def ok(t):
        sizes = Counter(x % 3 for x in t)
        return len(sizes) == 3 or any(sizes[i] == 2 and sizes[(i+1) % 3] == 1 for i in range(3))
    h = set(filter(ok, T))
    need(len(h) == 573 and not any(FACES[b] <= h for b in B), 'cyclic lower bound')
    return h


STARTERS = [[0,1,2,4],[0,3,7,12],[0,1,5,6],[0,2,6,10],[0,2,8,13],[0,2,5,15],[0,2,7,11],[0,1,7,15],[0,1,8,9],[0,2,9,12],[0,1,12,16]]


def partial_design():
    blocks = {frozenset((x+t) % 18 for x in b) for b in STARTERS for t in range(18)}
    labels = frozenset(range(18))
    used = Counter(t for b in blocks for t in subs(b, 3))
    need(len(blocks) == 198 and len(used) == 792 and max(used.values()) == 1, 'partial quadruple system')
    freq = Counter(sum(t not in used for t in subs(b, 3))
                   for b in subs(labels, 4) if b not in blocks)
    need(freq == Counter({0: 2538, 1: 288, 2: 36}), 'uncovered faces')


def twenty():
    # A different construction suffices to check existence, but use the one in the paper.
    vertices = [(x, y) for x in range(3) for y in range(3)]
    def translate(points, p):
        return frozenset(((x+p[0]) % 3, (y+p[1]) % 3) for x, y in points)
    base = set()
    for p in vertices:
        for x, y in ((1, 0), (0, 1), (1, 1), (1, 2)):
            line = translate([(0, 0), (x, y), (-x, -y)], p)
            base.add(line | {(3, 3)})
        for r in (1, 2):
            circle = [(x, y) for x, y in vertices if (x*x+y*y) % 3 == r]
            base.add(translate(circle, p))
    need(len(base) == 30, 'ten-point blocks')
    pts = vertices + [(3, 3)]
    need(Counter(t for b in base for t in subs(b, 3)) == Counter(subs(pts, 3)),
         'ten-point Steiner system')
    blocks = {frozenset((x, i) for x in pair for i in (0, 1)) for pair in choose(pts, 2)}
    for b in base:
        for j in range(16):
            if j.bit_count() % 2 == 0:
                blocks.add(frozenset((x, j >> i & 1) for i, x in enumerate(sorted(b))))
    pairs = [(x, i) for x in pts for i in (0, 1)]
    need(len(blocks) == 285, 'twenty-point blocks')
    need(Counter(t for b in blocks for t in subs(b, 3)) == Counter(subs(pairs, 3)),
         'twenty-point Steiner system')


def sampling():
    partial_design()
    twenty()
    labels = list(range(16))
    affine = [b for b in subs(labels, 4) if xor4(*b) == 0]
    need(Counter(t for b in affine for t in subs(b, 3)) == Counter(subs(labels, 3)),
         'sixteen-point Steiner system')
    for a in (16, 17, 18, 19):
        need(block_weight(a, (1,)*4) == 3*SCALE, 'isolated block')
        if a <= 17:
            need(block_weight(a, (a-3,)*4) == 3*SCALE // (13+4*(a-16)), 'full degree')
        if a == 18:
            need(block_weight(a, (a-3,)*4) == 3*SCALE*198 // 3060, 'full degree')
        if a == 19:
            need(block_weight(a, (a-3,)*4) == 3*SCALE // 17, 'full degree')
        for q in multi(range(1, a-2), 4):
            w = block_weight(a, q)
            for i in range(4):
                if q[i] < a-3:
                    need(w >= block_weight(a, q[:i]+(q[i]+1,)+q[i+1:]), 'weight monotonicity')


def xor4(x, y, z, t):
    return x ^ y ^ z ^ t


def random_example(a, seed):
    rng = Random(seed)
    h = {t for t in T if rng.randrange(100) < 70}
    marked = set(range(a, 19))
    for b in B:
        if b & marked and FACES[b] <= h:
            h.remove(next(t for t in subs(b, 3) if t & marked))
    return h


def identities(h, a):
    """The examples need not be counterexamples. Use actual degrees in the cap identity."""
    marked = set(range(a, 19))
    blocks = [b for b in B if FACES[b] <= h]
    need(all(b.isdisjoint(marked) for b in blocks), 'marked vertex')
    c = Counter(t for b in blocks for t in FACES[b])
    holes = set(T) - h
    av = Counter(p for t in holes for p in PAIRS[t])
    dv = Counter(x for t in holes for x in t)
    need(sum(c.values()) == 4*len(blocks), 'incidence')
    for p in P:
        x, y = p
        total = sum(av[q] for t in T if p <= t for q in PAIRS[t])
        need(total == 15*av[p] + 2*(dv[x]+dv[y]), 'pair neighbourhood')
    lhs, rhs = Counter(), Counter()
    for b in blocks:
        for t in FACES[b]:
            for s in FACES[b] - {t}:
                for j in range(16-c[s], 16-c[t]):
                    lhs[c[t], j] += 1
    for t in h:
        for p in PAIRS[t]:
            for j in range(av[p], 16-c[t]):
                rhs[c[t], j] += c[t]
    need(lhs <= rhs, 'ordered faces')

    stored = set(blocks)
    by_block, by_six = Counter(), Counter()
    for b in blocks:
        counts = {x: sum((f | {x}) in stored for f in FACES[b]) for x in V-b}
        need(all(counts[x] == 0 for x in marked), 'marked completions')
        need(set(counts.values()) <= {0, 1, 2, 4}, 'outside values')
        incident = [c[f]-1 for f in FACES[b]]
        u = Counter(counts.values())
        need(sum(incident) == sum(counts.values()), 'total extensions')
        need(u[4] <= min(incident) <= max(incident) <= 15-u[0], 'extension limits')
        for i, j in multi((0, 1, 2, 4), 2):
            by_block[i, j] += comb(u[i], 2) if i == j else u[i]*u[j]
    extensions = Counter()
    marks = Counter()
    for s in W:
        for x in s:
            extensions[s-{x}] += 1
        for pair in subs(s, 2):
            count = sum(pair | {x} in holes for x in s-pair)
            marks[pair, count] += 1
        l = [b for b in subs(s, 4) if b in stored]
        for b in l:
            i, j = sorted(sum(x not in t for t in l)-1 for x in s-b)
            by_six[i, j] += 1
    need(extensions == Counter({u: 14 for u in U}), 'five-set multiplicities')
    for pair in P:
        for i in range(5):
            need(marks[pair, i] == comb(av[pair], i) * comb(17-av[pair], 4-i),
                 'six-set pair frequencies')
    need(sum(sum(b <= u for b in subs(u, 4) if b in stored) for u in U)
         == 15*len(blocks), 'block count on five-sets')
    need(by_block == by_six, 'signature incidence')

    balance, pairs, degrees, stars = (Counter() for _ in range(4))
    for u in U:
        m = FACES[u] & holes
        for x in u:
            r = len((u-{x}) & marked)
            count = sum(x not in t for t in m)
            balance[r, count] += 19-a-r if x not in marked else -(a-4+r)
            link = [t for t in m if x in t]
            for t in link:
                degrees[x, len((t-{x}) & marked)] += 1
            for t, t1 in choose(link, 2):
                k, l = sorted(len((v-{x}) & marked) for v in (t,t1))
                stars[x, k, l] += 15 if len(t & t1) == 1 else 1
        for p in PAIRS[u]:
            v = u-p
            miss = {x for x in v if p | {x} in holes}
            pairs[p, len(v & marked), len(miss-marked), len(miss & marked)] += 1
    need(not any(balance.values()), 'extension balance')

    for p in P:
        x = sum(1 for v in V-p-marked if p | {v} in holes)
        y = av[p]-x
        r = len(p & marked)
        for marked_third, population, omitted in ((0, a-2+r, x), (1, 19-a-r, y)):
            tot = sum(p <= t and bool((t-p) & marked) == marked_third for t in h)
            need(tot == population-omitted, 'coloured pair counts')
        for l in range(4):
            for i in range(4-l):
                for j in range(l+1):
                    n = comb(x,i)*comb(a-2+r-x,3-l-i)*comb(y,j)*comb(19-a-r-y,l-j)
                    need(pairs[p,l,i,j] == n, 'pair extension')
    for x in V:
        d = Counter(len((t-{x}) & marked) for t in holes if x in t)
        for i in range(3):
            need(degrees[x,i] == 120*d[i], 'degree')
            for j in range(i,3):
                n = comb(d[i],2) if i == j else d[i]*d[j]
                need(stars[x,i,j] == 15*n, 'pairs at a vertex')
    extensions = {t: {x: sum(p | {x} in holes for p in PAIRS[t]) for x in V-t} for t in T}
    for t in T:
        s = sum(av[p] for p in PAIRS[t])
        d = Counter(extensions[t].values())
        need(sum(i*k for i, k in d.items()) == s - 3*(t in holes), 'profile sum')
        if t in h:
            need(d[0] == c[t] and max(av[p] for p in PAIRS[t]) <= 16-c[t] <= s,
                 'profile degree bounds')
    for length, outer in [(2,U), (3,W)]:
        direct, by_profile = Counter(), Counter()
        for u in outer:
            for t in FACES[u]:
                seq = tuple(sorted(extensions[t][x] for x in u-t))
                direct[t in holes, seq] += 1
        for t in T:
            d = Counter(extensions[t].values())
            for seq in multi(range(4), length):
                by_profile[t in holes, seq] += prod(comb(d[i], seq.count(i)) for i in range(4))
        need(direct == by_profile, 'multiple outside points')


if __name__ == '__main__':
    sampling()
    identities(cyclic(), 19)
    identities(set(T), 19)
    identities(set(), 19)
    for a in range(12, 20):
        identities(random_example(a, 107*a), a)
    print('Cyclic and sampling tests and eleven sets of incidence checks passed.')
