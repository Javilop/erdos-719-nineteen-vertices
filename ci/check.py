"""Integer checker for the rank-three, nineteen-point certificates.

The proof is in paper.pdf. This file constructs the local score tables
directly from the incidence identities. No LP software or LP output
other than the listed integer multipliers is used.
"""
from functools import lru_cache
from itertools import combinations as choose, combinations_with_replacement as multi, permutations
from math import comb, prod
from pathlib import Path
import json

SCALE = 1_200_000_000
CASES = range(12, 20)
ROOT = Path(__file__).resolve().parents[1]
FIVE = tuple(range(5))
TRIPLES = tuple(map(frozenset, choose(FIVE, 3)))
PAIRS = tuple(map(frozenset, choose(FIVE, 2)))


def need(test, message):
    if not test:
        raise ValueError(message)


def masks(a, j, w):
    """G_j. Exhaust labelled five-sets. One bits denote holes."""
    marked = set(range(j))
    for mask in range(1 << 10):
        holes = {t for i, t in enumerate(TRIPLES) if mask >> i & 1}
        counts = [sum(x not in t for t in holes) for x in FIVE]
        if any(not counts[x] and marked - {x} for x in FIVE):
            continue
        score = len(holes) * (SCALE // 120)
        score += counts.count(0) * w('F') - 14 * w('f5', five_class()[mask])
        for x in FIVE:
            c = int(x in marked)
            r = j - c
            score += w('cons', r, counts[x]) * (-(a-4+r) if c else 19-a-r)
            link = [t - {x} for t in holes if x in t]
            for t in link:
                score += w('degree', c, len(t & marked))
            for t, u in choose(link, 2):
                i, l = sorted((len(t & marked), len(u & marked)))
                score += (1 if t & u else 15) * w('stars', c, i, l)
        for p in PAIRS:
            bad = [next(iter(t - p)) for t in holes if p <= t]
            y = len(marked.intersection(bad))
            r = len(p & marked)
            score += w('pair', r, j-r, len(bad)-y, y)
        for t in TRIPLES:
            # At x outside t, only the three triples using x and a pair of t.
            i, l = sorted(sum((t - {v}) | {x} in holes for v in t)
                          for x in set(FIVE) - t)
            score += w('extend', int(t in holes), i, l)
        yield score


def vertices(a, c, w):
    """V_c. Count incident holes by the other two colours."""
    u, v = a-1+c, 19-a-c
    cap = 46 if c == 0 else 68
    for i in range(min(comb(u, 2), cap) + 1):
        for j in range(min(u*v, cap-i) + 1):
            for k in range(min(comb(v, 2), cap-i-j) + 1):
                d = (i, j, k)
                score = 0
                for l in range(3):
                    score -= 120 * w('degree', c, l) * d[l]
                    for r in range(l, 3):
                        number = comb(d[l], 2) if r == l else d[l]*d[r]
                        score -= 15 * w('stars', c, l, r) * number
                yield score


def pairs(a, r, w):
    """P_r. There are u unmarked and v marked outside points."""
    u, v = a-2+r, 19-a-r
    choices = [(l, i, j) for l in range(4) for i in range(4-l)
               for j in range(l+1)]
    for x in range(u+1):
        for y in range(v+1):
            t = x+y
            score = -(184 + 44*r + 15*t) * w('bound', r, t)
            for c, miss, total in ((0, x, u), (1, y, v)):
                score -= (total-miss) * w('pairG', r, t, c)
                score -= miss * w('pairX', r, t, c)
            for i in range(5):
                score -= comb(t, i) * comb(17-t, 4-i) * w('n4', i)
            for l, i, j in choices:
                n = (comb(x, i) * comb(u-x, 3-l-i) *
                     comb(y, j) * comb(v-y, l-j))
                score -= w('pair', r, l, i, j) * n
            yield score


def triples(a, w, spread):
    """T. Colour of vertex i determines the pair opposite it."""
    for j in range(min(3, 19-a)+1):
        colours = [1]*j + [0]*(3-j)
        for hole in (0, 1):
            values = range(hole, 17+hole)
            for left in multi(values, j):
                for right in multi(values, 3-j):
                    t = left + right
                    s = sum(t)
                    code = 'pairX' if hole else 'pairG'
                    score = sum(w(code, j-u, x, u) + s*w('bound', j-u, x)
                                for x, u in zip(t, colours))
                    if hole:
                        yield score + w('star3', 1, -1, s-3)
                        continue
                    top = min(16-max(t), a-3) if j == 0 else 0
                    for c in range(max(0, 16-s), top+1):
                        if c == 1:
                            continue
                        loss = c * sum(k * sum(i <= b for i in t) for b, k in spread[c])
                        yield score + w('star3', 0, c, s) - c*w('C', c) - loss


def profiles(a, w):
    """Y. Each of the sixteen outside points blocks 0, 1, 2 or 3 pairs."""
    for j in (0, 1):
        for x in range(17):
            if not j and (x == 1 or x > a-3):
                continue
            for y in range(17-x):
                for z in range(17-x-y):
                    counts = (x, y, z, 16-x-y-z)
                    total = sum(i*v for i, v in enumerate(counts))
                    score = -w('star3', j, -1 if j else x, total)
                    for length, rule in [(2, 'extend'), (3, 'n3')]:
                        for seq in multi(range(4), length):
                            ways = prod(comb(n, seq.count(i)) for i, n in enumerate(counts))
                            score -= ways * w(rule, j, *seq)
                    yield score


def block_weight(a, profile):
    """Return floor(3 times SCALE times the sampling weight)."""
    if a == 18:
        # 198 selected blocks. Of the others, 2,538, 288 and 36
        # leave respectively zero, one and two faces uncovered.
        den = prod(14-i for i in range(4))
        saved = 0
        for size, count in ((4, 2538), (3, 288), (2, 36)):
            for sub in choose(sorted(profile, reverse=True), size):
                num = prod(max(0, 15-c-i) for i, c in enumerate(sub))
                num *= prod(14-i for i in range(size, 4))
                saved += count // comb(4, size) * num
        return (3*SCALE * 198 * den) // (3060 * den - saved)
    q = 20 if a == 19 else 16
    n = max(a, q)
    num = prod(max(0, n-3-c-j) for j, c in enumerate(sorted(profile, reverse=True)))
    den = prod(n-4-i for i in range(4))
    far = sum(profile)-4
    bottom = ((q-3)*(n-4)+(n-q)*far)*den - (q-4)*(n-4)*num
    return (3*SCALE*(n-4)*den) // bottom


def blocks(a, w, spread):
    """B. Charge each ordered pair of faces by its shared pair."""
    for profile in multi(range(2, a-2), 4):
        score = block_weight(a, profile) - 15*w('F')
        for c in profile:
            score += w('C', c)
            for j, k in spread[c]:
                # j < 16-c, so c itself never passes this test.
                score += k * sum(d >= 16-j for d in profile)
        d = sum(profile)-4
        score += w('rank', d)
        for t in range(1, min(profile)):
            score -= w('mint', d, t)
        for t in range(1, max(profile)):
            score += w('maxt', d, t)
        yield score


def volumes(a, w):
    """Z. Partition the fifteen outside points by the number of faces extended."""
    for k in range(a-3):
        for j in range(a-3-k):
            for i in range(a-3-k-j):
                amounts = {0: 15-i-j-k, 1: i, 2: j, 4: k}
                d = i + 2*j + 4*k
                if not 4 <= d <= 4*(a-4):
                    continue
                score = -w('rank', d)
                for t in range(1, k+1):
                    score += w('mint', d, t)
                for t in range(1, i+j+k+1):
                    score -= w('maxt', d, t)
                for x, y in multi(amounts, 2):
                    ways = comb(amounts[x], 2) if x == y else amounts[x] * amounts[y]
                    score -= w('sig', x, y) * ways
                yield score


@lru_cache(None)
def five_class():
    """Cover all five-point restrictions by explicit relabellings."""
    seen, reps = {}, []
    for mask in range(1 << 10):
        if mask in seen:
            continue
        reps.append(mask)
        holes = [t for i, t in enumerate(TRIPLES) if mask >> i & 1]
        for perm in permutations(FIVE):
            image = [frozenset(perm[v] for v in t) for t in holes]
            seen[sum(1 << TRIPLES.index(t) for t in image)] = mask
    need(set(seen) == set(range(1 << 10)), 'five-point orbit coverage')
    need(len(reps) == 34, 'five-point orbits')
    return seen


@lru_cache(None)
def patterns():
    """U. Relabel only the first five points, then try all 1,024 extensions."""
    points = set(range(6))
    triples = TRIPLES + tuple(p | {5} for p in PAIRS)
    indices = {t: 1 << i for i, t in enumerate(triples)}
    tests = []
    for t in triples:
        probes = [sum(indices[(t - {v}) | {x}] for v in t) for x in points-t]
        tests.append((indices[t], *probes))
    lookup = {(b, x, y, z): ('n3', b, *sorted((x, y, z)))
              for b in (0, 1) for x in range(4) for y in range(4) for z in range(4)}
    omissions = [(i, j, sum(indices[t] for t in triples if i not in t and j not in t))
                 for i, j in choose(range(6), 2)]
    pair_tests = [sum(indices[t] for t in triples if set(p) <= t)
                  for p in choose(range(6), 2)]
    drops = [[indices[frozenset(t)] for t in choose(sorted(points-{x}), 3)]
             for x in range(6)]
    rep = five_class()
    seen = set()
    for first in sorted(set(rep.values())):
        for extension in range(1 << 10):
            mask = first | (extension << 10)
            keys = [lookup[int(bool(t & mask)), (x & mask).bit_count(),
                             (y & mask).bit_count(), (z & mask).bit_count()]
                        for t, x, y, z in tests]
            keys += [('n4', (mask & q).bit_count()) for q in pair_tests]
            for row in drops:
                sub = sum(1 << i for i, b in enumerate(row) if b & mask)
                keys.append(('f5', rep[sub]))
            degrees = [0]*6
            edges = [(i, j) for i, j, f in omissions if not (mask & f)]
            for i, j in edges:
                degrees[i] += 1
                degrees[j] += 1
            for i, j in edges:
                x, y = sorted((degrees[i]-1, degrees[j]-1))
                need(x != 3 and y != 3, 'impossible outside signature')
                keys.append(('sig', x, y))
            seen.add(tuple(sorted(keys)))
    return sorted(seen)


def sixes(w):
    for keys in patterns():
        yield sum(w(*key) for key in keys)


def minima(a, values):
    need(type(a) is int and 12 <= a <= 19, 'active count')
    need(type(values) is dict and all(type(v) is int for v in values.values()),
         'expected integer coefficients')
    used = set()

    @lru_cache(None)
    def w(name, *args):
        key = ':'.join(map(str, (name,) + args))
        if key in values:
            used.add(key)
            return values[key]
        return 0

    for t in range(18):
        for r in range(3):
            need(w('bound', r, t) >= 0, 'negative cap multiplier')
    for name in ('mint', 'maxt'):
        for d in range(4, 4*(a-4)+1):
            for t in range(1, 16):
                need(w(name, d, t) >= 0, 'negative outside multiplier')
    spread = [[] for _ in range(17)]
    for c in range(2, a-2):
        for j in range(16-c):
            k = w('spread', c, j)
            need(k >= 0, 'negative spread multiplier')
            if k:
                spread[c].append((j, k))
    result = {}
    bound = 0
    for name, size, function in [('G', 5, masks), ('V', 1, vertices), ('P', 2, pairs)]:
        for j in range(min(size, 19-a)+1):
            m = min(function(a, j, w))
            result[name+str(j)] = m
            bound += comb(a, size-j) * comb(19-a, j) * m
    result['T'] = min(triples(a, w, spread))
    result['Y'] = min(profiles(a, w))
    result['B'] = min(blocks(a, w, spread))
    bound += 969 * (result['T'] + result['Y'])
    result['U'] = min(sixes(w))
    result['Z'] = min(volumes(a, w))
    bound += 27132 * result['U']
    bound += 3876 * min(0, result['B'] + result['Z'])
    need(used == set(values), 'unexpected keys: ' + str(set(values)-used))
    return result, bound


def target(a):
    return 395 * SCALE


def verify(a, record):
    need(type(record) is dict and set(record) == {'active', 'minima', 'weights', 'lower'},
         'certificate fields')
    need(type(record['active']) is type(a) and record['active'] == a, 'active parameter mismatch')
    need(type(record['lower']) is int and type(record['minima']) is dict and
         all(type(x) is int for x in record['minima'].values()), 'non-integer report')
    m, b = minima(a, record['weights'])
    need(b > target(a), 'insufficient bound')
    need(m == record['minima'] and b == record['lower'], 'incorrect reported data')
    return b


def load(a):
    def unique(items):
        need(len(dict(items)) == len(items), 'duplicate key in input')
        return dict(items)
    name = f'a{a}'
    return json.loads((ROOT / 'data' / f'{name}.json').read_text(encoding='utf-8'),
                      object_pairs_hook=unique)


if __name__ == '__main__':
    for a in CASES:
        b = verify(a, load(a))
        print(f'a={a}: {b} > {target(a)}, surplus = {b-target(a)}')
