"""Standalone finite audits for the paper. No external data or packages.

Run using OMP_NUM_THREADS=1 python3 -IB -W error verify.py
The analytic theorem does not depend on these finite enumerations.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def subsets(mask):
    sub = mask
    while sub:
        yield sub
        sub = (sub - 1) & mask
    yield 0


def domination(n, edges):
    closed = [1 << v for v in range(n)]
    for v, u in edges:
        closed[v] |= 1 << u
        closed[u] |= 1 << v
    for size in range(n + 1):
        for group in combinations(closed, size):
            reached = 0
            for a in group:
                reached |= a
            if reached == (1 << n) - 1:
                return size
    raise AssertionError("No dominating set")


def star(n, edges):
    degree = [0] * n
    for x, y in edges:
        degree[x] += 1
        degree[y] += 1
    return all(min(degree[x], degree[y]) == 1 for x, y in edges)


def check_small_graphs():
    # DP uses every star subforest containing a fixed pivot of each edge set.
    count = 0
    maxima = [0] * 6
    for n in range(1, 7):
        pairs = list(combinations(range(n), 2))
        size = 1 << len(pairs)
        sa = [0] * size
        biggest = [0] * size
        forest = [False] * size
        for mask in range(size):
            edges = [pairs[i] for i in indices(mask)]
            count += 1
            deg = [0] * n
            for v, u in edges:
                deg[v] += 1
                deg[u] += 1
            forest[mask] = star(n, edges)
            if forest[mask]:
                biggest[mask] = len(edges)
                sa[mask] = int(bool(edges))
            else:
                biggest[mask] = max(biggest[mask ^ (1 << i)] for i in indices(mask))
                pivot = mask & -mask
                rest = mask ^ pivot
                sa[mask] = 1 + min(sa[rest ^ part] for part in subsets(rest)
                                    if forest[part | pivot])
            gamma = domination(n, edges)
            assert biggest[mask] == n - gamma
            assert sa[mask] * (n - gamma) >= len(edges)
            maxima[max(deg)] = max(maxima[max(deg)], sa[mask])
        assert sa[-1] == (0, 1, 2, 3, 4, 4)[n - 1]
    assert count == sum(2 ** comb(n, 2) for n in range(1, 7))
    print("Labeled graphs through six vertices:", count,
          "| maxima by exact degree 0..5:", maxima)


def check_switches():
    # Three perfect matchings on a triple parallel pair, K_3,3 and the
    # incidence graph from the cyclic (7,3,1) difference set.
    n = 11
    base = [[0] + [1 + (i + k) % 3 for i in range(3)] +
            [4 + (i + step) % 7 for i in range(7)]
            for k, step in enumerate((0, 1, 3))]

    def edges(rows):
        assert all(sorted(row) == list(range(n)) for row in rows)
        return [(i, n + j) for row in rows for i, j in enumerate(row)]

    def short_cycles(rows):
        # Parallel pairs and all four-cycles with edge multiplicities.
        a = [[sum(row[i] == j for row in rows) for j in range(n)]
             for i in range(n)]
        two = sum(comb(z, 2) for row in a for z in row)
        four = sum(a[x][u] * a[x][v] * a[y][u] * a[y][v]
                   for x, y in combinations(range(n), 2)
                   for u, v in combinations(range(n), 2))
        return two, four

    before = short_cycles(base)
    assert before == (3, 9)
    tests = 0
    for label, a, x in product(range(3), range(4), range(4, n)):
        rows = [r[:] for r in base]
        b, y = rows[label][a], rows[label][x]
        rows[label][a], rows[label][x] = y, b
        after = short_cycles(rows)
        assert after == ((1, 9) if a == 0 else (3, 5))
        touched = {a, x, n + b, n + y}
        # Vertices not touched retain their closed neighborhoods.
        for i in set(range(2 * n)) - touched:
            assert {e for e in edges(base) if i in e} == {e for e in edges(rows) if i in e}
        tests += 1
    print("Matching-preserving switches at girth threshold 5:", tests)


def check_joint_tails():
    # Every triple of nonempty, possibly identical row neighborhoods on
    # four rows. The three requests use distinct color columns.
    options = [sum(1 << c for c in pair) for pair in combinations(range(4), 2)]
    samples = list(product(options, repeat=4))
    full = (1 << len(samples)) - 1
    tests = 0
    for j in (0, 1):
        fail = {}
        for c, subset in product(range(3), range(1, 16)):
            rows = tuple(indices(subset))
            fail[c, subset] = sum(1 << i for i, sample in enumerate(samples)
                                  if sum((sample[t] >> c) & 1 for t in rows) <= j)
        for sets in product(range(1, 16), repeat=3):
            hits = full
            independent_count = 1
            for c, z in enumerate(sets):
                event = fail[c, z]
                hits &= event
                independent_count *= bin(event).count("1")
            assert bin(hits).count("1") * len(samples) ** 2 <= independent_count
            tests += 1
    # Check (1) with exponent two. Each row creates one conflicting pair
    # of factors, and globally the three pairs form a triangle.
    patterns = ((0, 0, 1), (1, 0, 0), (0, 1, 0))
    factors = []
    for rows in product(options, repeat=3):
        factors.append(tuple(1 + sum(bool(row & (1 << pattern[c]))
                                     for row, pattern in zip(rows, patterns))
                             for c in range(3)))
    lhs = F(sum(prod(z) for z in factors), len(factors)) ** 2
    rhs = prod(F(sum(z[c] ** 2 for z in factors), len(factors)) for c in range(3))
    assert lhs < rhs
    print("Distinct-column lower-tail tests:", tests,
          "| row-dependent Holder classes:", len(factors), "outcomes")


def check_image_coverage():
    # Uniform t-subsets are images of a fixed t-set under uniform matchings.
    # Compare exact full-coverage probabilities to the product bound for
    # every possible number of target vertices, using inclusion-exclusion.
    tests = 0
    for n in range(2, 13):
        for t, d, size in product(range(1, n), range(1, 8), range(1, n + 1)):
            prob = sum((-1) ** i * comb(size, i) *
                       F(comb(n - i, t), comb(n, t)) ** d
                       for i in range(size + 1))
            assert 0 <= prob <= (1 - F(n - t, n) ** d) ** size
            tests += 1
    print("Matching-image coverage tests:", tests)


def check_conditional_singletons():
    # Test the conditional q estimate in Section 7 for every possible
    # fixed prefix of rows in a neighborhood. Row zero supplies candidates.
    tests = 0
    for k, s, d in ((4, 2, 4), (5, 2, 4), (5, 3, 4)):
        colors = tuple(frozenset(z) for z in combinations(range(k), s))
        sample_size = len(colors) ** (d - 1)
        avoid = F(k - s, k)
        for fixed in colors:
            completions = [{} for _ in range(d)]
            for others in product(colors, repeat=d - 1):
                indicator = int(bool(fixed.difference(*others)))
                for t in range(d):
                    key = others[:t]
                    completions[t][key] = completions[t].get(key, 0) + indicator
            q = F(completions[0][()], sample_size)
            for t, data in enumerate(completions):
                for prefix, count in data.items():
                    kept = len(fixed.difference(*prefix))
                    value = F(count, len(colors) ** (d - 1 - t))
                    assert q - (s - kept) * avoid ** (d - 1) <= value
                    assert value <= kept * avoid ** (d - 1 - t)
                    tests += 1
    print("Conditional singleton estimates:", tests)


def check_repair():
    # A pending request with color c can use rows U[c]. Different colors
    # compete on shared rows. Check the exact generating polynomial at 1/2.
    tests = 0
    for eligible in product((0b0011, 0b0110, 0b1100, 0b1111), repeat=3):
        options = [tuple(c for c in range(3) if eligible[c] & (1 << i)) + (3,)
                   for i in range(4)]  # the last color is irrelevant here
        outcomes = list(product(*options))
        for chosen in (set([0, 1]), set([0, 2]), set([1, 2]), set(range(3))):
            probs = [F(len(chosen.intersection(row)), len(row)) for row in options]
            gf = prod(1 - p / 2 for p in probs)
            observed = F(0)
            pending = 0
            for assignment in outcomes:
                hits = [assignment.count(c) for c in chosen]
                observed += F(1, 2 ** sum(hits))
                pending += int(max(hits) < 2)
            assert observed / len(outcomes) == gf
            assert F(pending, len(outcomes)) <= (2 ** len(chosen)) * gf
            tests += 1
    print("Overlapping eligible-set repair tests:", tests)


def certify_matching(n, edges, palettes):
    # Construct an actual edge-to-slot matching, then check the star classes.
    allowed = []
    for x, y in edges:
        allowed.append([(x, c) for c in indices(palettes[y] & ~palettes[x])] +
                       [(y, c) for c in indices(palettes[x] & ~palettes[y])])
    owner = {}

    def augment(i, visited):
        for slot in allowed[i]:
            if slot in visited:
                continue
            visited.add(slot)
            if slot not in owner or augment(owner[slot], visited):
                owner[slot] = i
                return True
        return False

    for i in range(len(edges)):
        assert augment(i, set())
    assert sorted(owner.values()) == list(range(len(edges)))
    by_color = {}
    for (v, c), i in owner.items():
        assert (v, c) in allowed[i]
        by_color.setdefault(c, []).append(edges[i])
    assert all(star(n, e) for e in by_color.values())


def check_signed_hall():
    # K4, every binary flag pattern, independent of palette choices.
    # Scale w by 2d. The local criterion is sufficient, not necessary.
    n, d = 4, 3
    edges = list(combinations(range(n), 2))
    arcs = [(x, y) for x in range(n) for y in range(n) if x != y]
    families = [(3, 5, 10, 12), (1, 2, 4, 8), (3, 6, 12, 24), (1, 1, 2, 4),
                (3, 12, 48, 192), (3, 5, 9, 17)]
    tests = accepted = negative = 0
    for flags in product((0, 1), repeat=len(arcs)):
        f = dict(zip(arcs, flags))
        b = [sum(f[x, y] - f[y, x] for y in range(n) if x != y) for x in range(n)]
        w = {(x, y): d * (1 + f[x, y] - f[y, x]) + b[y] - b[x] for x, y in arcs}
        assert all(w[x, y] + w[y, x] == 2 * d for x, y in edges)
        demands = []
        for x in range(n):
            neigh = ((1 << n) - 1) ^ (1 << x)
            assert sum(w[x, y] for y in indices(neigh)) == d * d + sum(b[y] for y in indices(neigh))
            for sub in subsets(neigh):
                use = tuple(indices(sub))
                demands.append((x, use, sum(w[x, y] for y in use)))
        for palettes in families:
            tests += 1
            for x, use, load in demands:
                colors = 0
                for y in use:
                    colors |= palettes[y]
                if load > 2 * d * bin(colors & ~palettes[x]).count("1"):
                    break
            else:
                accepted += 1
                negative += int(min(w.values()) < 0)
                certify_matching(n, edges, palettes)
    assert 0 < negative < accepted < tests
    print("Signed local Hall tests:", tests, "| passed:", accepted,
          "| passed with negative weights:", negative)


def check_prescriptions():
    # A color class of prescribed arcs can have at most one arc per tail
    # and no head may be a tail. Recursive coloring of the
    # resulting conflict graph gives the exact value on these small cases.
    def minimum(n, arcs):
        closed = [1 << v for v in range(n)]
        for u, v in arcs:
            closed[u] |= 1 << v
        gamma = min(bin(mask).count("1") for mask in range(1 << n)
                    if all(mask & a for a in closed))
        incompatible = [sum(1 << h for h, (s, t) in enumerate(arcs[:i])
                            if s == u or t == u or v == s)
                        for i, (u, v) in enumerate(arcs)]

        def feasible(i, classes, k):
            if i == len(arcs):
                for group in classes:
                    part = [arcs[h] for h in indices(group)]
                    assert star(n, part)
                    tails, heads = zip(*part)
                    assert len(set(tails)) == len(part) and set(tails).isdisjoint(heads)
                return True
            for h, group in enumerate(classes):
                if not (group & incompatible[i]):
                    new = classes[:h] + [group | (1 << i)] + classes[h+1:]
                    if feasible(i+1, new, k):
                        return True
            return len(classes) < k and feasible(i+1, classes + [1 << i], k)

        ans = next(k for k in range(1, len(arcs)+1) if feasible(0, [], k))
        assert ans * (n - gamma) >= len(arcs)
        return ans

    assert minimum(5, [(i, (i+1) % 5) for i in range(5)]) == 3
    tests = 0
    values = set()
    for rows in product(tuple(combinations(range(4), 2)), repeat=4):
        if any(sum(j in row for row in rows) != 2 for j in range(4)):
            continue
        arcs = [(i, j+4) if j in row else (j+4, i)
                for i, row in enumerate(rows) for j in range(4)]
        values.add(minimum(8, arcs))
        tests += 1
    assert tests == 90
    print("Balanced prescriptions on K4,4:", tests, "| exact values:", sorted(values))


def check_constants():
    # e < 3 and e > 2 suffice for these rational checks.
    # For L >= 16, L^2/24 - 1/L is increasing and bounds (exp(L)-L)/L^2.
    assert F(16 ** 2, 24) - F(1, 16) > 10
    assert F(2 * 24, 16 ** 3) <= F(1, 10)
    assert F(9, 10) ** 2 * 16 - 4 >= 8
    assert 3 * (1 + F(1, 16)) <= 4
    assert 16 - 3 * 4 - 1 > 0 and F(7, 8) * 4 > 2
    assert F(39, 25) ** 10 > 3 * F(39, 10)  # (11) at y=3.9
    assert F(13, 11) ** 10 > 3 * F(13, 10)  # directed variant at y=1.3
    assert -40 + F(16, 100) * 80 < -10
    assert 1 - 40 + F(16, 100) * 40 < -10
    assert 120 - 40 - 40 >= 20
    assert 200 >= 40 + 40 + 1 + 2
    assert 2 * 3 * F(1, 2 ** 40) < F(1, 2 ** 20)
    assert 2 ** 20 // (32 * 8) == 4096
    assert 4096 // 2 - 1 >= 2000
    print("Rational constant checks passed")


def main():
    check_constants()
    check_small_graphs()
    check_switches()
    check_image_coverage()
    check_joint_tails()
    check_conditional_singletons()
    check_repair()
    check_signed_hall()
    check_prescriptions()
    print("All finite checks passed. The asymptotic proofs are analytic.")


if __name__ == "__main__":
    main()
