"""Finite checks for Part II. Run python -B marking.py or python -B -O marking.py.

All calculations use the standard library and exact arithmetic. Small fields
and artificial parents test local claims. The negative controls concern
intermediate bounds with altered rules. No check proves an asymptotic result.
"""

import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import ceil, comb, factorial, prod


def field(q):
    """Multiplication table in a binary polynomial basis."""
    modulus = {2: 3, 4: 7, 8: 11, 16: 19}[q]

    def multiply(a, b):
        x = 0
        while b:
            if b & 1:
                x ^= a
            a <<= 1
            if a >= q:
                a ^= modulus
            b >>= 1
        return x

    return [[multiply(a, b) for b in range(q)] for a in range(q)]


def norms(q, mul):
    # Adjoin u with u^2 + u + d = 0 and compute every (a+bu)^(q+1).
    d = min(set(range(q)) - {mul[x][x] ^ x for x in range(q)})
    for a, b in product(range(q), repeat=2):
        x, y = 1, 0
        for _ in range(q + 1):
            x, y = mul[x][a] ^ mul[d][mul[y][b]], mul[x][b] ^ mul[y][a ^ b]
        if y:
            raise ArithmeticError('The norm left the base field')
        yield (a, b), x


def subgroups(q):
    groups = {frozenset([0])}
    for x in range(1, q):
        groups |= {g.union(y ^ x for y in g) for g in groups}
    return [g for g in groups if len(g) > 1]


def partitions(n, high):
    if not n:
        yield ()
    for a in range(1, min(n, high) + 1):
        for tail in partitions(n - a, a):
            yield (a,) + tail


class Geometry(unittest.TestCase):
    def test_arcs(self):
        checked = 0
        for q in (2, 4, 8, 16):
            mul = field(q)
            self.assertTrue(all(set(row) == set(range(q)) for row in mul[1:]))
            norm = dict(norms(q, mul))
            self.assertEqual([x for x in norm if not norm[x]], [(0, 0)])
            lines = [{(a, b) for b in range(q)} for a in range(q)]
            lines += [{(x, mul[m][x] ^ b) for x in range(q)} for m, b in product(range(q), repeat=2)]
            for group in subgroups(q):
                t = len(group)
                arc = {p for p, n in norm.items() if n in group}
                self.assertEqual(len(arc), 1 + (q + 1) * (t - 1))
                self.assertEqual({len(line & arc) for line in lines} - {0}, {t})
                checked += 1
        self.assertEqual(checked, 86)

    def test_kernel_and_extension_images(self):
        # q=2, r=4, k=5, four singleton colors.  The kernel 0011
        # satisfies the two weight tests.  Count all 3 x 4 matrices.
        parity = [bin(x).count("1") % 2 for x in range(512)]
        kernels = Counter()
        for rows in product(range(16), repeat=3):
            kernel = [x for x in range(1, 16) if not any(parity[x & y] for y in rows)]
            if len(kernel) == 1:
                kernels[kernel[0]] += 1
                if kernel[0] == 3:
                    base = rows
        self.assertEqual(kernels, Counter(dict.fromkeys(range(1, 16), 168)))
        # Hold one restriction fixed. Exhaust all five added columns
        # up to permutation, including coincidences, and all rows of L.
        preimage = {tuple(parity[x & y] for y in base): x for x in range(16)}
        self.assertEqual(len(preimage), 8)
        for cols in combinations_with_replacement(preimage, 5):
            vectors = [3] + [preimage[c] | (16 << i) for i, c in enumerate(cols)]
            outputs = Counter(tuple(parity[row & v] for v in vectors) for row in range(512))
            self.assertEqual(set(outputs.values()), {8})
        # Three independent rows give independent uniform images.
        passed = sum(c >= 4 and all(v not in (0, c) for v in extra)
                     for c, *extra in product(range(8), repeat=6))
        self.assertEqual(Q(passed, 8**6), Q(4, 8) * Q(3, 4)**5)


def weights(blocks):
    hits = [len(c) for c in blocks if c and c[-1] == 0]
    return sum(hits), sum(a*a for a in hits)


def split(counts, vector):
    blocks = []
    i = 0
    for a in counts:
        blocks.append(vector[i:i+a])
        i += a
    return blocks


class Weights(unittest.TestCase):
    def test_moments(self):
        # Exhaust multinomial profiles with exact multiplicities and
        # all vectors, including the zero vector until conditioning.
        for k, q in ((5, 4), (9, 2)):
            r = k - 1
            mu = Q(r, q)
            law = Counter()
            accepted = Counter()
            for counts in partitions(r, r):
                multis = Counter(counts + (0,) * (k - len(counts)))
                ways = factorial(k) // prod(factorial(n) for n in multis.values())
                ways *= factorial(r) // prod(factorial(a) for a in counts)
                s2 = sum(a**2 for a in counts)
                s4 = sum(a**4 for a in counts)
                for vector in product(range(q), repeat=r):
                    w, v = weights(split(counts, vector))
                    law[s2, s4, w, v] += ways
                    if any(vector) and max(counts)**2 <= mu and 3*mu/4 <= w <= 5*mu/4 and v <= 5*mu:
                        accepted[w] += ways
            total = k**r * q**r
            self.assertEqual(sum(law.values()), total)

            def mean(i, power=1):
                return Q(sum(x[i]**power * n for x, n in law.items()), total)

            s2, s4, w, v = map(mean, range(4))
            var_s2 = mean(0, 2) - s2*s2
            self.assertEqual(s2, r + Q(r*(r-1), k))
            self.assertEqual(var_s2, Q(4 * comb(r, 2) * (k-1), k*k))
            self.assertLessEqual(s4, 15*r)
            self.assertEqual((w, v), (mu, s2/q))
            self.assertEqual(mean(2, 2) - w*w, s2 * (q-1) / q**2)
            var_v = mean(3, 2) - v*v
            conditional_part = s4 * (q-1) / q**2
            self.assertEqual(var_v, conditional_part + var_s2/q**2)
            self.assertGreater(var_v, conditional_part)
            # Condition away zero and include the full rank probability.
            rank = prod(1 - Q(1, q**i) for i in range(2, r+1))
            unit = rank / (k**r * (q**r - 1))
            a = unit * sum(accepted.values())
            self.assertGreater(a, 0)
            self.assertLessEqual(unit * sum(w*n for w, n in accepted.items()), mu)
            coin = unit * sum(n * (3*mu/4) / (w+32) for w, n in accepted.items())
            self.assertGreaterEqual(coin, (3*mu/4)*a*a / (mu+32*a))

    def test_deletion(self):
        # All supports of a nonzero direction, including zeros at both
        # the last and penultimate slots. This does not assume eligibility.
        checks = 0
        for k in range(2, 11):
            for counts in partitions(k, k):
                for v in product(range(2), repeat=k):
                    if not any(v):
                        continue
                    blocks = split(counts, v)
                    w, u = weights(blocks)
                    for i, c in enumerate(blocks):
                        if c[-1]:
                            continue
                        face = blocks[:i] + [c[:-1]] + blocks[i+1:]
                        a = len(c)
                        b = a - 1 if a > 1 and c[-2] == 0 else 0
                        self.assertEqual(weights(face), (w-a+b, u-a*a+b*b))
                        checks += 1
        self.assertEqual(checks, 146566)


def parent(rows, mu=16, t=16, q=512, *, slack=32, skip="", collapse=False):
    """Compressed parents. A row (d,a,m,z) gives m colors of size a with
    final label d. z indicates a penultimate label d, all other labels
    are q-1. Fill unused slots with singleton colors of label q-1.

    In a binary field basis take K spanned by the labels and all ones.
    L sends coefficients (x,y) to (y,0,x), or to (0,0,x) if collapsed.
    The slot test for deletion forces y=dx. On that axis the norm is
    squaring, so D = {d^2 : d<t} admits precisely labels d<t. Take M_0
    with this kernel on the parent and zero outside. L on outside slots
    can always be (0,1,0), independent of every eligible image.
    """
    k = mu*q + 1
    extra = k - sum(a*m for d, a, m, z in rows)
    if not (0 < extra and 2 <= t <= mu < 2*t < q and not (q & (q-1) or t & (t-1))):
        raise ValueError("Invalid parent")
    if not rows or any(not (0 <= d < q-1 and a >= 1 and m >= 1) for d, a, m, z in rows):
        raise ValueError("Invalid parent")
    rows = rows + [(q-1, 1, extra, False)]
    W, V, sizes = Counter(), Counter(), Counter()
    for d, a, m, z in rows:
        W[d] += a*m
        V[d] += a*a*m
        sizes[a] += m
    rates = Counter()
    for d, a, m, z in rows:
        if (collapse and skip != "injection") or (not collapse and d >= t):
            continue
        max_size = max(sizes) - int(a == max(sizes) and sizes[a] == 1)
        if skip != "cap" and max_size**2 > mu:
            continue
        b = a-1 if z else 0
        w, v = W[d]-a+b, V[d]-a*a+b*b
        if skip != "lower" and 4*w < 3*mu:
            continue
        if skip != "upper" and 4*w > 5*mu:
            continue
        if skip != "squares" and v > 5*mu:
            continue
        rates[d, Q(3*mu, 4*(w+slack))] += a*m
    return rates


def law(rates):
    # Direct convolution of independent Bernoulli counts, with a
    # common integer denominator. Different faces get distinct coins.
    groups = Counter()
    for (d, p), n in rates.items():
        groups[p] += n
    counts = [1]
    den = 1
    for p, n in groups.items():
        u, v = p.numerator, p.denominator
        if not 0 <= u <= v:
            raise ValueError("Invalid trial probability")
        updated = [0] * (len(counts) + n)
        for i in range(n+1):
            mass = comb(n, i)*u**i*(v-u)**(n-i)
            for j, value in enumerate(counts):
                updated[i+j] += value*mass
        counts = updated
        den *= v**n
    return counts, den


class Budget(unittest.TestCase):
    # q=512, mu=t=16, k=8193, h=512, lambda=12, P=192.
    repeated = [(d, 4, 6, False) for d in range(16)]
    mixed = [(d, a, m, z) for d in range(16) for a, m, z in
             ((4, 1, True), (4, 2, False), (2, 3, False), (1, 2, False))]

    def test_joint(self):
        for rows in self.repeated, self.mixed:
            rates = parent(rows)
            self.assertEqual(len(set(d for d, p in rates)), 16)
            self.assertEqual(len(set(p for d, p in rates)), 1 if rows == self.repeated else 3)
            for d in range(16):
                hits = [(a, m) for label, a, m, z in rows if label == d]
                w = sum(a*m for a, m in hits)
                v = sum(a*a*m for a, m in hits)
                total = sum(p*n for (label, p), n in rates.items() if label == d)
                x = w + 32
                first = sum(Q(m*a, x-a) for a, m in hits)
                second = Q(w, x) + Q(2*v, x*x)
                self.assertTrue(total/12 <= first <= second <= 1)
            dist, den = law(rates)
            self.assertEqual(sum(dist), den)
            self.assertLessEqual(len(dist)-1, 512)
            for b in range(1, len(dist)):
                # After averaging over permutations both sides are
                # multiplied by 1/binom(k,b) for a specified b-set.
                observed = Q(sum(comb(n, b)*dist[n] for n in range(b, len(dist))), den)
                self.assertLessEqual(observed, comb(512, b)*Q(3, 8)**b)

    def test_shared_coins_and_conditioning(self):
        rates = parent(self.repeated)
        self.assertEqual(rates, Counter({(d, Q(3, 13)): 24 for d in range(16)}))
        # Fixed eligible pairs need not satisfy the unconditional bound.
        self.assertGreater(Q(3, 13)**2, Q(comb(512, 2), comb(8193, 2))*Q(3, 8)**2)
        # One coin per color would let 96 successes mark all 384 faces.
        # This event alone breaks the conditional factorial moment bound.
        bad = Q(3, 13)**96 * comb(384, 300)
        self.assertGreater(bad, 3700 * comb(512, 300)*Q(3, 8)**300)
        unbuffered = parent(self.repeated, slack=0)
        self.assertGreater(sum(p*n for (d, p), n in unbuffered.items()), 192)

    def test_missing_filters(self):
        # Each weakened example fails with all other tests in place.
        for rows, rule, collapse, expected in [
            ([(0, 513, 1, False), (0, 1, 16, False)], "cap", False, 513),
            ([(d, 1, 48, False) for d in range(16)], "upper", False, 768),
            ([(d, 1, 17, False) for d in range(32)], "injection", True, 544),
        ]:
            self.assertFalse(parent(rows, collapse=collapse))
            bad = parent(rows, collapse=collapse, skip=rule)
            self.assertEqual(sum(bad.values()), expected)
            self.assertGreater(expected, 512)
        tiny = dict(rows=[(0, 1, 1, False)], mu=64, t=64, q=8192)
        self.assertFalse(parent(**tiny))
        with self.assertRaises(ValueError):
            law(parent(**tiny, skip="lower"))

    def test_second_weight(self):
        # Two parents have identical W=4096 in each of 4096 directions.
        # The first has blocks of size 4, the second has blocks of size
        # 64, still within the cap. The extra slots are stored implicitly.
        spec = dict(mu=4096, t=4096, q=2**26)
        small = [(d, 4, 1024, False) for d in range(4096)]
        large = [(d, 64, 64, False) for d in range(4096)]
        budget = 4096*3072
        normal = parent(small, **spec)
        self.assertEqual(sum(p*n for (d, p), n in normal.items()), Q(4096, 4124)*budget)
        self.assertFalse(parent(large, **spec))
        bad = parent(large, skip="squares", **spec)
        # W_E=4032 and the total exceeds P by exactly P/127.
        self.assertEqual(sum(p*n for (d, p), n in bad.items()), Q(128, 127)*budget)


class Parameters(unittest.TestCase):
    def test_boundaries(self):
        # Vary k around both dyadic thresholds. Include k/t^3 growing
        # slowly. All bounds below use integers or rational numbers.
        for d, step in product((12, 24, 60), (-1, 0, 1)):
            for center in (d*2**(3*d), 2**(3*d+d//6), 2**(10*d//3)):
                k = center + step
                r = k - 1
                t = 2**d
                if k**3 > t**10:
                    t *= 2
                q = 1 << ((r//t).bit_length() - 1)
                mu = Q(r, q)
                h = t*ceil(2*mu)
                budget = 3*t*mu/4
                self.assertTrue(t**3 <= k and k**3 <= t**10 and t <= mu < 2*t and t <= q)
                self.assertTrue(2*t*t <= h <= 4*t*t and 2*h <= k and k*t <= 8*q*q)
                # Bell(12) bounds the twelfth occupancy moment. Use
                # Var(W)<=2mu, Var(V)<=17mu, and at most a factor two
                # for conditioning away zero. Use a union bound for rank.
                a = 1 - 4213597*k/mu**6 - 68/mu - Q(1, q*(q-1))
                self.assertGreater(a, 0)
                coin = (3*mu/4)*a*a / (mu+32*a)
                lower = k*coin*Q(t-1, q)*(1-Q(k, q*q))
                self.assertGreaterEqual(lower, budget-300*t)
                # For b>=2 use b(b-1)>=b^2/2. Bound the maximum over
                # real b after adding b^2/(64t^2) to the log ratio.
                for A in (1, 500, 1000):
                    ks = budget - A*t
                    self.assertTrue(0 < ks < budget <= 2*t*t)
                    linear = A*t/ks
                    quad = (Q(1, h)-Q(1, k))/4 - Q(1, 64*t*t)
                    self.assertGreater(quad, 0)
                    self.assertLessEqual(linear**2/(4*quad), Q(1024*A*A, 9))


if __name__ == "__main__":
    unittest.main(verbosity=2)
