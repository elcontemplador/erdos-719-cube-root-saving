"""Exact finite checks of Parts III and IV. Run with python -O rounding.py.

The small examples exercise the identities, including exceptional events.
Their parameters do not certify any asymptotic threshold. All probabilities,
target masses and cap comparisons use rational arithmetic.
"""

import unittest
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from typing import NamedTuple


def subsets(items):
    items = tuple(items)
    for r in range(1, len(items) + 1):
        yield from combinations(items, r)


def lift(edges, complement=False):
    sets = [frozenset({6, 7}).union(e) for e in edges]
    return [frozenset(range(8)) - s for s in sets] if complement else sets


def faces(s):
    return {s - {x} for x in s}


class Path(NamedTuple):
    h: tuple
    g: tuple
    weight: F = F(1)
    rates: tuple = ()
    selected: tuple = ()
    updated: tuple = ()


class Process:
    def __init__(self, members, targets, eta, caps=None, split=0):
        self.z, self.eta, self.split = tuple(map(F, targets)), F(eta), split
        self.k, self.n = len(members[0]), len(members)
        if (len(set(members)) != self.n or len(self.z) != self.n
                or any(len(s) != self.k for s in members)
                or not all(0 <= z <= self.eta < F(1, 2) for z in self.z)):
            raise ValueError("Invalid vertices, targets or threshold")
        self.adj = [set() for _ in members]
        self.cliques = defaultdict(set)
        for i, s in enumerate(members):
            for f in faces(s):
                self.cliques['star', f].add(i)
        for i, j in combinations(range(self.n), 2):
            union = members[i] | members[j]
            if len(union) == self.k + 1:
                self.adj[i].add(j)
                self.adj[j].add(i)
                self.cliques['top', union].update((i, j))
        # A top containing just one vertex can never block it.
        self.caps = {}
        for key in self.cliques:
            pair = caps(*key) if caps else None
            if pair is not None:
                a, b = map(F, pair)
                if not 0 <= a <= b:
                    raise ValueError("Caps must be nonnegative and nondecreasing")
                self.caps[key] = (a, b)

    def blocked(self, path):
        i = len(path.rates)
        return {key for key, caps in self.caps.items()
                if i in self.cliques[key] and
                sum(path.rates[a] for a in self.cliques[key] if a < i)
                > caps[i >= self.split]}

    def walk(self, v=None):
        """Enumerate P on full histories or Q_v on the prefix preceding v."""
        end, forced = (self.n, set()) if v is None else (v, self.adj[v])
        paths = [Path(self.z, self.z)]
        for a in range(end):
            following = []
            for r in paths:
                h = r.h[a]
                p = F(0) if h > self.eta or self.blocked(r) else h
                updated = {i for i in self.adj[a] if i > a and r.h[i] <= self.eta}
                take = F(0) if a in forced else p
                for chosen, chance in ((True, take), (False, 1 - take)):
                    if not chance:
                        continue
                    raw, corrected = list(r.h), list(r.g)
                    for i in updated:
                        raw[i] = F(0) if chosen else raw[i] / (1 - p)
                        # Independently evolve the corrected process by skipping
                        # forced updates. Eligibility always uses the raw mass.
                        if a not in forced:
                            corrected[i] = F(0) if chosen else corrected[i] / (1 - p)
                    following.append(Path(tuple(raw), tuple(corrected), r.weight * chance,
                                          r.rates + (p,), r.selected + (chosen,),
                                          r.updated + (updated,)))
            paths = following
        return paths


class Rounding(unittest.TestCase):
    def check_products(self, graph, v, paths):
        """Verify (7) and the normalized product martingale behind (8)."""
        earlier = graph.adj[v].intersection(range(v))
        ordinary = set(range(v)) - earlier
        for r in paths:
            for i in earlier:
                cancel = prod(1 - r.rates[a] for a in earlier if i in r.updated[a])
                self.assertEqual(r.g[i], r.h[i] * cancel)
                boost = prod(1 + 2 * r.rates[a] for a in earlier & graph.adj[i])
                self.assertLessEqual(r.h[i], r.g[i] * boost)
        for indices in subsets(earlier):
            normalized = F(0)
            for r in paths:
                multiplier = envelope = F(1)
                for a in ordinary:
                    count = len(r.updated[a].intersection(indices))
                    multiplier /= (1 - r.rates[a]) ** max(0, count - 1)
                    adjacent = len(graph.adj[a].intersection(indices))
                    pairs = adjacent * (adjacent - 1) // 2
                    envelope *= (1 + 2 * r.rates[a]) ** pairs
                # This rational envelope is at most exp(2 sum d_ij).
                self.assertLessEqual(multiplier, envelope)
                normalized += r.weight * prod(r.g[i] for i in indices) / multiplier
            self.assertEqual(normalized, prod(graph.z[i] for i in indices))

    def check_process(self, graph):
        original = graph.walk()
        self.assertEqual(sum(r.weight for r in original), 1)
        for r in original:
            for i, p in enumerate(r.rates):
                self.assertTrue(0 <= p <= min(graph.eta, r.h[i]))
                self.assertLessEqual(r.h[i], 2 * graph.eta)
                if r.selected[i]:
                    self.assertFalse(any(r.selected[j] for j in graph.adj[i]))
            for key, caps in graph.caps.items():
                load = F(0)
                for i in sorted(graph.cliques[key]):
                    load += r.rates[i]
                    self.assertLessEqual(load, caps[i >= graph.split] + graph.eta)
        inclusion = []
        for v, z in enumerate(graph.z):
            q = graph.walk(v)
            self.assertEqual(sum(r.weight for r in q), 1)
            self.check_products(graph, v, q)
            good = F(0)
            for r in q:
                likelihood = prod(1 - r.rates[a] for a in graph.adj[v] if a < v)
                true_weight = sum(t.weight for t in original if t.selected[:v] == r.selected)
                self.assertEqual(true_weight, r.weight * likelihood)
                if r.h[v] <= graph.eta and not graph.blocked(r):
                    self.assertEqual(r.h[v] * likelihood, z)
                    good += r.weight
            actual = sum(t.weight for t in original if t.selected[v])
            self.assertEqual(actual, z * good)
            inclusion.append(actual)
        return tuple(inclusion)

    def test_raise_cap_and_block_again(self):
        for dual, kind in ((False, 'star'), (True, 'top')):
            members = lift([(0, j) for j in range(1, 6)], dual)
            graph = Process(members, ['.1'] * 5, '.25',
                            lambda *_: (F(1, 10), F(1, 3)), split=3)
            self.assertEqual(self.check_process(graph), (F(1, 10),) * 2 + (0, F(1, 10), 0))
            r, = graph.walk(4)
            self.assertEqual(r.rates, (F(1, 10), F(1, 9), 0, F(1, 8)))
            self.assertEqual(r.g[:4], graph.z[:4])
            self.assertEqual([key[0] for key in graph.blocked(r)], [kind])
            uncapped = Process(members, graph.z, graph.eta)
            self.assertEqual(self.check_process(uncapped), graph.z)

    def test_correction_stops_after_freezing(self):
        graph = Process(lift([(0, j) for j in range(1, 6)]),
                        ['.2', '.2', '.06', '.2', '.05'], '.25')
        self.assertEqual(self.check_process(graph)[3], 0)
        r, = graph.walk(4)
        self.assertEqual(r.rates, (F(1, 5), F(1, 4), F(1, 10), 0))
        self.assertEqual((r.h[3], r.g[3]), (F(1, 3), F(1, 5)))
        self.assertIn(3, r.updated[1])
        self.assertNotIn(3, r.updated[2])
        selected = next(t for t in graph.walk() if t.selected[2])
        self.assertEqual(selected.h[3], F(1, 3))

    def test_partial_loss_under_forcing(self):
        for edges, z, event in (
                ([(2, 4), (3, 5), (0, 2), (1, 3), (0, 1)],
                 ['.35', '.35', '.247', '.247', '.21'], 'freeze'),
                ([(1, 3), (2, 4), (0, 1), (0, 2), (0, 5)],
                 ['.35', '.35', '.247', '.193', '.10'], 'block')):
            graph = Process(lift(edges), z, '.49', lambda *_: ('.84', '.84'))
            self.assertEqual(self.check_process(graph)[4], F(231, 400) * graph.z[4])
            q = graph.walk(4)
            frozen = sum(r.weight for r in q if r.h[4] > graph.eta)
            blocked = sum(r.weight for r in q if graph.blocked(r))
            expected = (F(169, 400), 0) if event == 'freeze' else (0, F(169, 400))
            self.assertEqual((frozen, blocked), expected)

    def test_four_way_product_and_zero_target(self):
        members = lift([(2, 3), (0, 2), (1, 3), (0, 3), (1, 2), (0, 1)])
        graph = Process(members, ['.2'] + ['.02'] * 5, '.25')
        self.assertEqual(self.check_process(graph), graph.z)
        self.assertEqual(len(graph.adj[0] & graph.adj[5]), 4)
        moment = sum(r.weight * prod(r.g[1:5]) for r in graph.walk(5))
        self.assertEqual(moment, F(5, 4) ** 3 * prod(graph.z[1:5]))
        zeros = Process(members, ['.2', 0, '.02', '.03', '.04', 0], '.25')
        self.assertEqual(self.check_process(zeros), zeros.z)

    def test_all_orders(self):
        edges = list(combinations(range(4), 2))
        z = ['.11', '.09', '.08', '.12', '.04', '.06']
        for order in permutations(range(6)):
            with self.subTest(order=order):
                graph = Process(lift([edges[i] for i in order]), [z[i] for i in order],
                                '.2', lambda *_: ('.13', '.23'), split=3)
                self.check_process(graph)

    def test_variance_and_high_moments(self):
        bounds = (F(1, 512), F(1, 128))
        eta = F(1, 2 ** 20)
        graph = Process(lift(combinations(range(4), 2)), [eta / 4] * 6,
                        eta, lambda *_: bounds, split=3)
        self.assertEqual(self.check_process(graph), graph.z)
        for v in range(graph.n):
            delta = bounds[v >= graph.split]
            q = graph.walk(v)
            earlier = graph.adj[v].intersection(range(v))
            z = sum(graph.z[i] for i in earlier)
            variance = sum(r.weight * (sum(r.g[i] for i in earlier) - z) ** 2 for r in q)
            # Here 8*delta <= 1, so exp(8*delta) - 1 <= 16*delta.
            self.assertLessEqual(variance, 2 * eta * z + 16 * eta * z ** 2 + 32 * delta ** 2 * z)
            total = F(0)
            for clique in graph.cliques.values():
                if v not in clique:
                    continue
                indices = clique & earlier
                mass = sum(graph.z[i] for i in indices)
                self.assertLessEqual(mass + graph.z[v], delta / 100)
                total += mass
                for power in (2, 4, 28):
                    moment = sum(r.weight * sum(r.g[i] for i in indices) ** power for r in q)
                    # Check the stronger bound with 1+x in place of exp(x).
                    bound = (1 + 4 * power ** 2 * delta) * mass
                    self.assertLessEqual(moment, bound * (mass + 2 * power * eta) ** (power - 1))
            self.assertEqual(total, 2 * z)

    def test_trim_owner_samples(self):
        # A partial triple system. The first four contacts form an external
        # star. Contacts 0 and 4 have the same two owners.
        packing = list(map(frozenset, [(0, 2, 3), (1, 2, 4), (1, 3, 5), (0, 4, 5)]))
        members = list(map(frozenset, [(0, 1, 2), (0, 1, 3), (0, 1, 4), (0, 1, 5),
                                       (2, 3, 4), (0, 2, 4), (1, 2, 3)]))
        k, limit = 3, 3
        base = set().union(*(faces(s) for s in packing))
        self.assertEqual(len(base), k * len(packing))
        owners = [{j for j, s in enumerate(packing) if len(s & b) == k - 1}
                  for b in members]
        self.assertEqual([len(o) for o in owners], [2, 2, 2, 2, 2, 3, 3])
        self.assertEqual(owners[0], owners[4])
        u, eta, cutoff = F(1, k ** 6), F(1, k ** (2 * limit)), k ** (20 * limit)
        weight = [F(1, 100 ** len(o)) for o in owners]
        mean = [k ** 3 * u * w / (1000 * cutoff) for w in weight]

        def caps(kind, face):
            if kind == 'star':
                value = F(1, 10 if face in base else 10 * k)
                return value, value
            return None

        samples = []
        for bits in product((False, True), repeat=len(packing)):
            sample = {j for j, present in enumerate(bits) if present}
            probability = u ** len(sample) * (1 - u) ** (len(packing) - len(sample))
            z = tuple(m / u ** len(o) if o <= sample else F(0) for o, m in zip(owners, mean))
            self.assertLessEqual(max(z), F(1, k ** (5 * limit)))
            graph = Process(members, z, eta, caps)
            for key, (cap, _) in graph.caps.items():
                self.assertLessEqual(sum(z[i] for i in graph.cliques[key]), cap / 10)
            self.assertEqual(self.check_process(graph), z)
            for r in graph.walk():
                self.assertLessEqual(sum(r.selected), len(sample))
            samples.append((probability, z))

        self.assertEqual(sum(p for p, _ in samples), 1)
        for v, owner_set in enumerate(owners):
            conditional = [(p / u ** len(owner_set), z) for p, z in samples if z[v]]
            self.assertEqual(sum(p for p, _ in conditional), 1)
            for i, other in enumerate(owners):
                overlap = len(owner_set & other)
                self.assertEqual(sum(p * z[i] for p, z in conditional), mean[i] / u ** overlap)
            for f in faces(members[v]):
                indices = [i for i, b in enumerate(members) if i != v and f <= b]
                loads = [(p, sum(z[i] for i in indices)) for p, z in conditional]
                mu = sum(p * x for p, x in loads)
                variance = sum(p * (x - mu) ** 2 for p, x in loads)
                self.assertLessEqual(variance, (4 * limit + 1) * mu / k ** (5 * limit))
                self.assertLess(mu + conditional[0][1][v], caps('star', f)[0] / 20)


if __name__ == '__main__':
    unittest.main(verbosity=2)
