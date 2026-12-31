"""Exact finite checks for Parts I and IV-VI. Run with python prices.py.

The eight-point example tests the local identities, with two owner counts
and a small clipping level so both price ranges occur. Its rows form a
packing. The local checks do not need that packing to be maximum. The
large star tests a nonempty tail event in one independent group.

These are regression tests. No asymptotic estimate uses a computed value.
Python 3.9+ standard library, including under python -O.
"""

import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def subsets(points, size):
    return tuple(map(frozenset, combinations(points, size)))


def packing(family, k):
    return all(len(U & V) < k - 1 for U, V in combinations(family, 2))


K, H, S, P = 4, 3, Q(2, 3), Q(3, 4)
Y, ALPHA = Q(16, 9), Q(1, 2)
POINTS = range(8)
ROWS = [frozenset(map(int, t)) for t in "2567 0236 0167 2347 0134 1457".split()]
FACES = subsets(POINTS, K - 1)
COST = {f: P if any(f < r for r in ROWS) else Q(1) for f in FACES}
OWN = {}
for B in subsets(POINTS, K):
    owners = frozenset(i for i, r in enumerate(ROWS) if len(B & r) == K - 1)
    if B not in ROWS and 2 <= len(owners) <= H:
        OWN[B] = owners
SMALL = {B for B in OWN if len(OWN[B]) == 2}
WEIGHT = {B: S ** len(OWN[B]) for B in OWN}
STAR = {f: frozenset(B for B in OWN if f < B) for f in FACES}


def schedules(left, prices, cost):
    """Branch at every maximizing face, including ties on the same batch."""
    density = {f: sum(WEIGHT[B] for B in left & STAR[f]) / COST[f] for f in FACES}
    high = max(density.values())
    if high <= 1:
        yield prices | dict.fromkeys(left, Q(1)), cost + sum(WEIGHT[B] for B in left)
        return
    for f, value in density.items():
        if value == high:
            batch = left & STAR[f]
            yield from schedules(left - batch, prices | dict.fromkeys(batch, high), cost + COST[f])


def colors(group, bits):
    """First-fit coloring by intersections of the remaining owner sets."""
    classes = []
    for E in sorted(group, key=sorted):
        for existing in classes:
            if all(bits[E].isdisjoint(bits[F]) for F in existing):
                existing.add(E)
                break
        else:
            classes.append({E})
    return classes


def sample_law(B, nbr, rate):
    """All row samples conditional on B being present."""
    outside = set(range(len(ROWS))) - OWN[B]
    for size in range(len(outside) + 1):
        prob = rate ** size * (1 - rate) ** (len(outside) - size)
        for drawn in subsets(outside, size):
            yield prob, {E for E in nbr if OWN[E] <= (drawn | OWN[B])}


class Prices(unittest.TestCase):
    def test_truncation_samples(self):
        u = Q(1, K ** 6)
        for h, contacts in [(H, set(OWN)), (2, SMALL)]:
            x = K ** (20 * h)
            scale = K ** 3 * u / (1000 * x)
            z = {E: scale * WEIGHT[E] / u ** len(OWN[E]) for E in contacts}
            point_bound = Q(1, K ** (5 * h))
            self.assertLessEqual(max(z.values()), point_bound)
            total = Q(0)
            for n in range(len(ROWS) + 1):
                prob = u ** n * (1 - u) ** (len(ROWS) - n)
                for sample in subsets(range(len(ROWS)), n):
                    total += prob * sum(z[E] for E in contacts if OWN[E] <= sample)
            self.assertEqual(total, scale * sum(WEIGHT[E] for E in contacts))
            for B in contacts:
                # Conditional samples include B, whose contribution is constant.
                samples = list(sample_law(B, contacts, u))
                for f in subsets(B, K - 1):
                    cap = Q(1, 100 if COST[f] == P else 100 * K)
                    law = [(p, sum(z[E] for E in active & STAR[f])) for p, active in samples]
                    mean = sum(p * y for p, y in law)
                    var = sum(p * (y - mean) ** 2 for p, y in law)
                    self.assertLess(mean, cap / 2)
                    self.assertLessEqual(var, (4 * h + 1) * point_bound * (mean - z[B]))

    def test_heavy_faces(self):
        # Proxy caps keep half the minimum cap above every single weight,
        # but are small enough to force omissions on an eight-point family.
        x = K ** 3
        cap = {f: Q(x, K ** 3) if COST[f] == P else Q(x) for f in FACES}
        self.assertLessEqual(max(WEIGHT.values()), min(cap.values()) / 2)
        for order in (list(OWN), list(reversed(OWN))):
            load = dict.fromkeys(FACES, Q(0))
            kept = set()
            for B in order:
                if all(load[f] + WEIGHT[B] <= cap[f] for f in subsets(B, K - 1)):
                    kept.add(B)
                    for f in subsets(B, K - 1):
                        load[f] += WEIGHT[B]
            heavy = {f for f in FACES if 2 * load[f] >= cap[f]}
            self.assertTrue(heavy and len(kept) < len(OWN))
            self.assertTrue(all(any(f < B for f in heavy) for B in set(OWN) - kept))
            w = sum(WEIGHT[B] for B in kept)
            self.assertLessEqual(sum(COST[f] for f in heavy), (2 * K + 2 * P * H * K ** 3) * w / x)

    def check_prices(self, prices, paid):
        self.assertEqual(prices.keys(), OWN.keys())
        self.assertGreaterEqual(min(prices.values()), 1)
        self.assertEqual(sum(WEIGHT[B] / prices[B] for B in OWN), paid)
        clipped = {B: min(Y, d) if B in SMALL else d for B, d in prices.items()}
        a = {B: WEIGHT[B] / clipped[B] for B in OWN}
        self.assertGreaterEqual(sum(a.values()), paid)
        for f, star in STAR.items():
            self.assertLessEqual(sum(WEIGHT[B] for B in star & SMALL), Y * COST[f])

        # A rational lower bound on log(v), via log(v/u) >= 1-u/v.
        # Both prefix sums are constant between the listed breakpoints.
        log_lower = {Q(1): Q(0)}
        for v in sorted(set(prices.values()) | set(clipped.values())):
            u = max(log_lower)
            log_lower[v] = log_lower[u] + 1 - u / v
            for f, star in STAR.items():
                raw = [B for B in star if prices[B] <= v]
                prefix = [B for B in star if clipped[B] <= v]
                self.assertLessEqual(sum(WEIGHT[B] for B in raw), COST[f] * v)
                original = sum(WEIGHT[B] / prices[B] for B in raw)
                revised = sum(a[B] for B in prefix)
                self.assertLessEqual(original, COST[f] * (1 + log_lower[v]))
                self.assertTrue(0 <= revised - original <= COST[f])
                self.assertLessEqual(revised, COST[f] * (2 + log_lower[v]))
        return clipped, a, log_lower

    def check_sampling(self, clipped, a, log_lower):
        target = {B: ALPHA * a[B] / (K * S ** len(OWN[B])) for B in OWN}
        kinds = set()
        dependent = False
        independent_pair = False
        for B in OWN:
            nbr = {E for E in OWN if len(B & E) == K - 1}
            bits = {E: OWN[E] - OWN[B] for E in nbr}
            counts = Counter(i for E in nbr for i in bits[E])
            self.assertLessEqual(max(counts.values(), default=0), 4)
            for f in subsets(B, K - 1):
                if COST[f] == 1:
                    for i in OWN[B]:
                        self.assertLessEqual(sum(i in OWN[E] for E in STAR[f]), 2)
            self.assertLessEqual(sum(len(OWN[E] & OWN[B]) >= 2 for E in OWN),
                                 4 * comb(len(OWN[B]), 2))
            kinds.update((len(OWN[E] & OWN[B]), COST[B & E] == 1) for E in nbr)
            samples = list(sample_law(B, nbr, S))
            self.assertEqual(sum(p for p, _ in samples), 1)
            cliques = [STAR[f] - {B} for f in subsets(B, K - 1)]
            cliques += [{E for E in nbr if E < (B | {x})} for x in set(POINTS) - B]
            self.assertEqual(Counter(E for C in cliques for E in C), Counter(dict.fromkeys(nbr, 2)))

            def moments(group):
                law = [(p, sum(target[E] for E in group & active)) for p, active in samples]
                mean = sum(p * y for p, y in law)
                var = sum(p * (y - mean) ** 2 for p, y in law)
                expected = sum(ALPHA * a[E] / (K * S ** len(OWN[E] & OWN[B])) for E in group)
                self.assertEqual(mean, expected)
                bound = sum((4 * len(OWN[E]) + 1) * target[E] ** 2 * S ** len(bits[E])
                            for E in group)
                self.assertLessEqual(var, bound)
                return mean

            for v, log in log_lower.items():
                prefix = {E for E in nbr if clipped[E] <= v}
                ext = {E for E in prefix if OWN[B].isdisjoint(OWN[E])}
                base = {E for E in prefix if len(OWN[B] & OWN[E]) == 1 and COST[B & E] == P}
                self.assertLessEqual(moments(ext), ALPHA * (K - len(OWN[B])) * (2 + log) / K)
                self.assertLessEqual(moments(base), ALPHA * len(OWN[B]) * P * (2 + log) / (K * S))
                self.assertEqual(sum(moments(C & prefix) for C in cliques), 2 * moments(prefix))
                if v not in (Y, max(clipped.values())):
                    continue
                for C in cliques:
                    self.assertLessEqual(sum(len(OWN[E] & OWN[B]) >= 2 for E in C), 2 * len(OWN[B]))
                    for part in (C & prefix & SMALL, (C & prefix) - SMALL):
                        if not part:
                            continue
                        groups = colors(part, bits)
                        self.assertLessEqual(len(groups), 4 * max(len(OWN[E]) for E in part) + 1)
                        self.assertEqual(Counter(E for g in groups for E in g), Counter(part))
                        if len(groups) > 1:
                            dependent = True
                            E, F = next((E, F) for E, F in combinations(part, 2) if bits[E] & bits[F])
                            joint = sum(p for p, active in samples if {E, F} <= active)
                            self.assertGreater(joint, S ** (len(bits[E]) + len(bits[F])))
                        for g in groups:
                            self.assertTrue(all(not (bits[E] & bits[F]) for E, F in combinations(g, 2)))
                            independent_pair |= sum(bool(bits[E]) for E in g) >= 2
                            # Verify the full joint law, including constant indicators.
                            actual = Counter()
                            for p, active in samples:
                                actual[frozenset(g & active)] += p
                            for j in range(len(g) + 1):
                                for hit in subsets(g, j):
                                    expected = prod(S ** len(bits[E]) if E in hit else
                                                    1 - S ** len(bits[E]) for E in g)
                                    self.assertEqual(actual[hit], expected)
        self.assertTrue({(0, True), (1, True), (1, False), (2, False)} <= kinds)
        self.assertTrue(dependent and independent_pair)

    def test_all_ties_and_clipping(self):
        self.assertTrue(packing(ROWS, K))
        runs = list(schedules(frozenset(OWN), {}, Q(0)))
        distinct = {(frozenset(prices.items()), paid) for prices, paid in runs}
        self.assertEqual((len(OWN), len(runs), len(distinct)), (32, 192, 2))
        for pairs, paid in distinct:
            prices = dict(pairs)
            clipped, a, log_lower = self.check_prices(prices, paid)
            self.assertEqual(sum(clipped[B] < prices[B] for B in OWN), 4)
            self.assertEqual(sum(clipped[B] > Y for B in OWN), 4)
            self.assertEqual((paid, sum(a.values())), (Q(79, 9), Q(799, 90)))
            self.check_sampling(clipped, a, log_lower)

    def test_wrong_prices(self):
        # Pretend every contact was handled individually. The cost identity
        # still holds, but the prefix inequality must detect the error.
        with self.assertRaises(AssertionError):
            self.check_prices(dict.fromkeys(OWN, Q(1)), sum(WEIGHT.values()))

    def test_nonempty_tail(self):
        # A star of 65 contacts, with two distinct owners for each contact.
        # Conditioning on its center leaves 64 independent Bernoulli(1/100)
        # indicators when the sampling probability is 1/10.
        star = [frozenset((0, 1, 2, i + 3)) for i in range(65)]
        rows = [E - {j} | {100 + 2 * i + j} for i, E in enumerate(star) for j in (0, 1)]
        self.assertTrue(packing(rows, K))
        own = {E: {i for i, U in enumerate(rows) if len(U & E) == K - 1} for E in star}
        self.assertTrue(all(len(bits) == 2 for bits in own.values()))
        self.assertEqual(len(colors(star, own)), 1)
        # In units of the common target a, J/a has law Bin(64,1/100).
        # Bound log(4) = 4 sum_{j>=0} 3^(-2j-1)/(2j+1) by a geometric tail.
        lo = 4 * sum(Q(1, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(4))
        hi = lo + 4 * Q(1, 9 * 3 ** 9) * Q(9, 8)
        mean = Q(64, 100)
        self.assertTrue(56 < 2 * mean + 40 * lo < 2 * mean + 40 * hi < 57)
        tail = Q(sum(comb(64, j) * 99 ** (64 - j) for j in range(57, 65)), 100 ** 64)
        self.assertTrue(0 < tail < 4 * mean / K ** 40)


class PrivateMembers(unittest.TestCase):
    def test_private_exchange(self):
        checked = 0
        for k in range(3, 6):
            B = frozenset(range(k))
            for b in range(2, k + 1):
                rows = [B - {i} | {k + i} for i in range(b)]
                tip = k + b
                menus = []
                for i, U in enumerate(rows):
                    for y in set(range(tip + 1)) - U:
                        witness = B - {i} | {y}
                        owners = {j for j, V in enumerate(rows) if len(V & witness) == k - 1}
                        self.assertEqual(owners == {i}, y == tip)
                    # Equal fresh tips maximize intersections. Extra active
                    # directions can only help, so keep two per owner.
                    private = [U - {d} | {tip} for d in B - {i}]
                    menus.append(tuple(combinations(private, 2)))
                for options in product(*menus):
                    self.assertTrue(any(packing((B,) + pick, k) for pick in product(*options)))
                    checked += 1
        self.assertEqual(checked, 9443)

    def test_two_active_faces_do_not_suffice(self):
        B, U, V, *rest = [frozenset(t) for t in "012 123 024 125 025 235 245".split()]
        family = [B, U, V] + rest
        self.assertTrue(packing([U, V], 3))
        self.assertFalse(any(packing(triple, 3) for triple in combinations(family, 3)))
        for row, other in [(U, V), (V, U)]:
            active = {P & row for P in rest if len(P & row) == 2 and len(P & other) < 2}
            self.assertEqual(len(active), 2)
            self.assertIn(B & row, active)


if __name__ == "__main__":
    unittest.main(verbosity=2)
