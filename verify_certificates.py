"""Exact finite identities for the Airy critical law.

The symbolic computations use SymPy over the rationals. The finite
distributions and formal power series use fractions.Fraction.
"""

import sys
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, prod

import sympy as sp


# Airy phases and polynomial controls.

def check_phases():
    a, b, r, ell, t = sp.symbols("a b r ell t")
    y, u, v, z = sp.symbols("y u v z")
    third = sp.Rational(1, 3)
    original = (
        2*r**2*ell - 2*third*ell**3 - t*ell
        - b*(r**2-ell**2) - 2*a*r*ell + a**2*b - third*b**3
    )
    target = -b*(r-a)**2 - third*(ell-b)**2*(2*ell+b) - t*ell
    identity = sp.expand(original - target - 2*(r-a)*(r*ell-a*b))
    assert identity == 0, "wrong Gaussian center on the horizontal contour"
    assert sp.expand(third*(u+v)**3 - u**2*(u+v) + 2*third*u**3 - third*v**3 - u*v**2) == 0
    convolution = third*(y+v)**3 - z*(y+v) - third*y**3
    expected = v*y**2 - (z-v**2)*y + third*v**3 - v*z
    assert sp.expand(convolution - expected) == 0
    d = ell-b
    assert sp.expand(b*d**2 + 6*t*d + 9*t**2/b - (b*d+3*t)**2/b) == 0


def check_operators():
    x, a, lam, r = sp.symbols("x a lambda r", nonzero=True)
    eps = a**4
    radius = 1/(2*a**3)
    big_x = radius+a*x
    assert sp.expand(a**2*(big_x**2-radius**2) - x - eps*x**2) == 0
    assert sp.expand(x + eps*x**2 + 1/(4*eps) - eps*(x+1/(2*eps))**2) == 0
    for k in range(11):
        p = sp.expand(big_x**k)
        gaussian = -sp.diff(p, x,2) + 2*a*big_x*sp.diff(p, x) + a**2*(1-big_x**2)*p
        scaled = gaussian + (x+eps*x**2)*p
        lower = k*(k-1)*big_x**(k-2) if k >= 2 else 0
        oscillator = a**2*((2*k+1-radius**2)*p - lower)
        assert sp.expand(scaled-oscillator) == 0

    # In the Airy basis x acts as D. Test the order of D^2 and division.
    def airy_d(poly):
        return sp.diff(poly, r, 2) - r * poly

    separated = 0
    for k in range(9):
        v = r**k
        g = (lam+r)*v
        action = -r*v + eps*airy_d(airy_d(v))
        assert sp.expand(lam*v-action - (g-eps*airy_d(airy_d(v)))) == 0
        commutator = sp.expand(airy_d(airy_d(g))-(lam+r)*airy_d(airy_d(v)))
        assert commutator == sp.expand(4*sp.diff(v, r,3)-4*r*sp.diff(v, r)-2*v)
        assert commutator != 0
        separated += 1
    assert separated == 9


def check_sampling():
    # Divide out the everywhere positive Gaussian factors.
    x = sp.Symbol("x")
    count = 0
    for size in range(2, 8):
        for subset in combinations((-12, -7, -4, -3, -1, 0, 2, 5), size):
            nodes = tuple(reversed(subset))
            omega = sp.Poly(prod(x-s for s in nodes), x, domain=sp.QQ)
            deriv = omega.diff()
            basis = []
            for j, s in enumerate(nodes):
                l = omega.exquo(sp.Poly(x-s, x, domain=sp.QQ)).mul_ground(sp.Rational(1, deriv.eval(s)))
                basis.append(l)
                assert (-1)**j*l.eval(nodes[0]+sp.Rational(1, 3)) > 0
                if j:
                    assert (-1)**j*l.diff().eval(nodes[0]) > 0
                for k, point in enumerate(nodes):
                    assert l.eval(point) == int(j == k)
            for d in range(size):
                interpolant = sum((l.mul_ground(s**d) for s, l in zip(nodes, basis)),
                                  sp.Poly(0, x, domain=sp.QQ))
                assert interpolant == sp.Poly(x**d, x, domain=sp.QQ)
            count += 1
    assert count == 246


# Tables, cylinder cancellation and exact deletion.

def mul(a, b, n):
    """Truncated product of formal power series through degree n."""
    return [sum((a[i] * b[j-i] for i in range(j+1)), Q(0)) for j in range(n+1)]


def quotient(a, b):
    """Coefficient recursion for a/b, where the denominator is a unit."""
    assert b[0] != 0
    z = []
    for j, t in enumerate(a):
        rest = sum((b[i] * z[j-i] for i in range(1, j+1)), Q(0))
        z.append(Q(t - rest, b[0]))
    return z


def formal_log(q):
    assert q[0] == 1
    d = [(i+1)*f for i, f in enumerate(q[1:])]
    return [Q(0)]+[f/(i+1) for i, f in enumerate(quotient(d, q))]


def phase(p, c):
    e = [Q(c**k, factorial(k)) for k in range(6)]
    v = p*(1-p)
    alpha = 1-2*p
    m = formal_log([Q(1)]+[p*u for u in e[1:]])
    assert m[1:4] == [p*c, v*c*c/2, v*alpha*c**3/6]
    r = min(Q(1), p/(1-p))
    alpha = (1-r)/(1+r)
    f = formal_log(quotient([1+r]+e[1:], [1+r]+[r*x for x in e[1:]]))
    assert f[1:5] == [alpha*c, 0, -alpha*(1-alpha*alpha)*c**3/12, 0]
    # Reference factor for the exponential-sum transform.
    a = [Q(1), Q(-c)]+[Q(0)]*4
    b = [Q(1), Q(c)]+[Q(0)]*4
    u = formal_log(quotient(a, b))
    assert u == [0, -2*c, 0, Q(-2*c**3, 3), 0, Q(-2*c**5, 5)]


def check_table(p, c):
    """Test a finite product with biases p and positive integral costs c."""
    n = len(p)
    cells = list(subsets(range(n)))
    allbits = cells[-1]
    total = sum(c)
    mass = {A: prod(p[i] if i in A else 1-p[i] for i in allbits) for A in cells}
    cost = {A: sum(c[i] for i in A) for A in cells}
    assert sum(mass.values()) == 1
    a = mass[cells[0]]
    series = {}
    for A in cells:
        h = [Q(1)]+[Q(0)]*total
        for i in allbits:
            r = min(Q(1), p[i]/(1-p[i]))
            if i in A:
                h = [-r*x for x in h]
            else:
                u = [r]+[Q(0)]*total
                u[c[i]] = 1
                v = [Q(1)]+[Q(0)]*total
                v[c[i]] = r
                h = mul(h, quotient(u, v), total)
        series[A] = h

    # Sum over each cylinder of the form J subset A. All lower orders
    # cancel exactly and the boundary term agrees with the product formula.
    r = {i: min(Q(1), p[i] / (1-p[i])) for i in allbits}
    for J in cells:
        top = total-cost[J]
        row = [sum(series[A][k] for A in cells if J <= A) for k in range(top+1)]
        leading = prod(-r[i] for i in J)*prod(1-r[i]**2 for i in allbits-J)
        assert row == [0]*top+[leading]

    tests = (
        lambda x: Q(int(x <= total // 2)),
        lambda x: Q((-1)**x, x+3),
        lambda x: Q(max(0, total-2*x)),
    )
    for f in tests:
        t = {A: a * sum(f(cost[J])*prod((p[i]-int(i in A))/(1-p[i]) for i in J)
                     for J in cells) for A in cells}
        for J in cells:
            inside = [S for S in cells if S <= J]

            def difference(A):
                base = cost[A-J]
                return sum((-1)**len(S)*f(base+cost[S]) for S in inside)

            assert t[J] == prod(1-p[i] for i in J)*sum(mass[A]*difference(A) for A in cells)
            lhs = sum(mass[A]*t[A]**2 for A in cells if J <= A)
            rhs = a*prod(p[i]*(1-p[i]) for i in J)*sum(mass[A]*difference(A)**2 for A in cells)
            assert lhs == rhs
    for x, y in zip(p, c):
        phase(x, y)
    return cells, mass, cost, series


def check_tables():
    count = 0
    first = check_table(
        [Q(1, 7), Q(1, 2), Q(9, 11), Q(1, 101), Q(50, 101)], [1, 3, 2, 1, 4]
    )
    count += len(first[0])
    count += len(check_table([Q(1, 3), Q(7, 30), Q(2, 5), Q(8, 17)], [1, 4, 2, 5])[0])
    cells, mass, cost, series = check_table([Q(4, 9)]*4, [1]*4)
    count += len(cells)
    assert count == 64

    # The linear coefficient allows exact deletion at budget two.
    factor = mass[cells[0]] / series[cells[0]][1]
    mu = {A: mass[A] - factor * series[A][1] for A in cells}
    assert mu[cells[0]] == 0
    assert all(0 < mu[A] < 2*mass[A] for A in cells[1:]), "positivity away from target"
    for J in cells:
        if cost[J] <= 2:
            for pattern in cells:
                if pattern <= J:
                    assert sum(mu[A]-mass[A] for A in cells if A & J == pattern) == 0

    # The constant term would violate positivity on another even cell.
    bad = mass[cells[0]] / series[cells[0]][0]
    assert any(mass[a] - bad * series[a][0] <= 0 for a in cells[1:])
    # At budget three every admissible difference is a parity multiple.
    assert mass[cells[-1]]/mass[cells[0]] == Q(4, 5)**4 < 1
    assert all(series[A][0] == (-1)**len(A)*series[cells[0]][0] for A in cells)


# Sieve polynomials and arithmetic weights.

def subsets(items):
    items = tuple(items)
    for k in range(len(items) + 1):
        for choice in combinations(items, k):
            yield frozenset(choice)


def mass(p, indices, a):
    return prod((p[i] if i in a else 1 - p[i] for i in indices), start=Q(1))


def mobius(values, s):
    return sum((-1) ** (len(s) - len(a)) * values[a] for a in subsets(s))


def poisson_pullback():
    # Two generic positive sites and the prescribed null site, with one dummy.
    # l, h are formal means. u, v are formal reciprocal nonzero probabilities.
    l, h, u, v, x, t = sp.symbols("l h u v x t")
    limit = 4
    stirling = [[1]]
    for _ in range(limit):
        row = stirling[-1] + [0]
        stirling.append([j * row[j] + row[j - 1] for j in range(len(row))])

    def ordinary(mean, reciprocal):
        return [1] + [reciprocal * sum(a * mean**j for j, a in enumerate(row))
                      for row in stirling[1:]]

    def add_moments(b, c):
        return [sum(comb(k, j) * b[j] * c[k - j] for j in range(k + 1))
                for k in range(limit + 1)]

    pos = (ordinary(l, u), ordinary(h, v), [1] * (limit + 1))
    dummy = ordinary(sp.Rational(1, 2), 1)
    basis = [sp.Poly(prod(x - j for j in range(m)), x) for m in range(limit + 1)]
    values = [{} for _ in basis]
    sites = range(3)
    for a in subsets(sites):
        raw = dummy
        for i in a:
            raw = add_moments(raw, pos[i])
        for m, b in enumerate(basis):
            values[m][a] = sp.Rational(1, factorial(m)) * sum(
                b.nth(j) * raw[j] for j in range(m + 1))

    def exp_poly(rate):
        return sum((rate * t)**j / sp.Integer(factorial(j)) for j in range(limit + 1))

    factors = (u * (exp_poly(l) - 1), v * (exp_poly(h) - 1), t)
    for s in subsets(sites):
        generating = sp.Poly(exp_poly(sp.Rational(1, 2)) * prod(factors[i] for i in s), t)
        for m, vals in enumerate(values):
            coefficient = sp.expand(mobius(vals, s))
            assert sp.expand(coefficient - generating.nth(m)) == 0
            if len(s) > m:
                assert coefficient == 0


def check_cell_correction():
    p = [Q(1, 5), Q(1, 3), Q(1, 4), Q(0), Q(1, 5), Q(2, 7)]
    price = [Q(1), Q(2, 3), Q(1, 2), Q(4, 5), Q(1, 7), Q(3, 4)]
    sites = frozenset(range(len(p)))
    mean = sum(b * c for b, c in zip(p, price))
    step = Q(1, 8)

    def cost(a):
        return sum((price[i] for i in a), Q(0))

    for a in (frozenset({0, 1}), frozenset({2, 3})):
        rest = sites - a
        threshold = sum(p[i] * price[i] for i in rest) - step
        low = [s for s in subsets(rest) if cost(s) <= threshold]
        q = sum(mass(p, rest, s) for s in low)
        assert 0 < q < 1
        bound = cost(a) + 2 * threshold
        assert bound == 2 * mean + sum((1 - 2 * p[i]) * price[i] for i in a) - 2 * step
        vals = {}
        for b in subsets(sites):
            transform = mass(p, rest, set()) * sum(
                prod(((p[i] - int(i in b)) / (1 - p[i]) for i in s), start=Q(1))
                for s in low)
            vals[b] = int(a <= b) * transform**2 / q**2
        assert vals[a] == 1, "unit payment at the exact cell requires q squared"
        assert vals[frozenset()] == 0 and min(vals.values()) >= 0
        assert sum(mass(p, sites, b) * val for b, val in vals.items()) == mass(p, sites, a) / q
        for s in subsets(sites):
            coef = mobius(vals, s)
            if coef:
                assert a <= s and cost(s) <= bound
                assert abs(coef) * q**2 <= 3**len(s - a)
    # Margins for perturbations of the band parameters.
    assert Q(21, 20)**2 * Q(47, 48) > Q(101, 100)
    assert Q(19, 20)**2 < Q(99, 100)


def bonferroni():
    blocks = (frozenset(range(4)), frozenset(range(4, 7)), frozenset({7}))
    cuts = (2, 2, 0)
    up, defect = {}, {}
    for a in subsets(range(8)):
        sizes = [len(a & b) for b in blocks]
        terms = [sum((-1)**j * comb(n, j) for j in range(k + 1))
                 for n, k in zip(sizes, cuts)]
        up[a] = prod(terms)
        defect[a] = sum(comb(n, k + 1) * prod(terms[:i] + terms[i+1:])
                        for i, (n, k) in enumerate(zip(sizes, cuts)))
        assert 0 <= up[a] - int(not a) <= defect[a]
        for x in (0, 1):
            assert up[a] * (1 - 2 * x) - defect[a] <= int(not a and not x)
    for s in subsets(range(8)):
        a, b = mobius(up, s), mobius(defect, s)
        assert abs(a) + abs(b) <= 1
        if b:
            excess = [len(s & block) - k for block, k in zip(blocks, cuts)]
            assert max(excess) == 1 and excess.count(1) == 1


def weighted_examples():
    primes = frozenset({2, 3, 5, 7, 11, 13})
    z = 17
    assert prod(primes) > z**3

    def fair(s):
        return Q(1, 2**len(s))

    def odd_law(indices, a):
        return 2 * fair(indices) * (len(a) % 2)

    def intersection(weights, s):
        return sum((w for a, w in weights.items() if s <= a), Q(0))

    y = z**3
    parity = {a: y * odd_law(primes, a) for a in subsets(primes)}
    deleted = {a: y * fair(primes) * bool(a) for a in subsets(primes)}
    assert parity[frozenset()] == deleted[frozenset()] == 0
    for s in subsets(primes):
        r = intersection(parity, s) - y * fair(s)
        assert abs(r) <= prod(s) * fair(s)
        if prod(s) <= y:
            assert r == 0
        assert intersection(deleted, s) - y * fair(s) == (-y * fair(primes) if not s else 0)

    # Odd subsystem of mass z^3 with the independent reference on even numbers.
    odd = primes - {2}
    assert prod(odd) > y
    full, g2 = z**4, 1 - Q(1, z)
    lifted = {a: (full * g2 * fair(odd) if 2 in a else y * odd_law(odd, a))
              for a in subsets(primes)}
    assert sum(lifted.values()) == full and lifted[frozenset()] == 0
    for s in subsets(primes):
        g = fair(s & odd) * (g2 if 2 in s else 1)
        r = intersection(lifted, s) - full * g
        assert abs(r) <= prod(s) * g
        if 2 in s or prod(s) <= y:
            assert r == 0

    # Exact erasure through the level can still violate a larger divisor.
    prefix = {2, 3, 5, 7, 11}
    weights = {frozenset({5, 7}): 5, frozenset({11}): 15}
    g = {2: Q(0), 3: Q(0), 5: Q(1, 4), 7: Q(1, 4), 11: Q(3, 4)}
    assert frozenset() not in weights
    violations = set()
    for s in subsets(prefix):
        gd = prod((g[i] for i in s), start=Q(1))
        r = intersection(weights, s) - 20 * gd
        if prod(s) <= 20:
            assert r == 0
        if abs(r) > prod(s) * gd:
            violations.add(prod(s))
    assert violations == {35}


# Conditional squares, residues and moving truncation.

def submasks(mask):
    part = mask
    while True:
        yield part
        if not part:
            return
        part = (part - 1) & mask


def check_squares():
    p = tuple(Q(1, d) for d in (5, 6, 8, 9))
    x = (1, 2, 2, 4)
    budget = sum(x) - 1
    full = (1 << len(p)) - 1

    def indices(mask):
        return [i for i in range(len(p)) if mask & (1 << i)]

    def cost(mask):
        return sum(x[i] for i in indices(mask))

    def mass(base, word):
        return prod((p[i] if word & (1 << i) else 1 - p[i])
                    for i in indices(base))

    epsilon = 3 * mass(full, full)
    mu = {w: mass(full, w) + (-1) ** w.bit_count() * epsilon
          for w in submasks(full)}
    assert min(mu.values()) > 0 and sum(mu.values()) == 1
    assert mu[full] == 4 * mass(full, full)
    assert mu[0] != mass(full, 0)
    cases = ties = 0
    for j in submasks(full):
        if cost(j) > budget:
            continue
        base = full ^ j
        normalizer = mass(j, j)
        assert sum(mu[j | w] for w in submasks(base)) == normalizer
        zero = mass(base, 0)
        for t in submasks(base):
            slack = budget - cost(j) - cost(t)
            if slack < 0:
                continue

            def f(y):
                return 1 + y + y * y if 2 * y <= slack else 0

            def transform(w):
                return zero * sum(
                    f(cost(s)) * prod((p[i] - int(bool(w & (1 << i)))) / (1 - p[i])
                                      for i in indices(s))
                    for s in submasks(base)
                )

            rest = base ^ t
            squares = {t | w: transform(t | w) ** 2 for w in submasks(rest)}
            left = sum(mass(base, w) * v for w, v in squares.items()) / zero
            conditional = sum(mu[j | w] * v for w, v in squares.items()) / (normalizer * zero)
            right = prod(p[i] * (1 - p[i]) for i in indices(t)) * sum(
                mass(rest, w) * sum(
                    (-1) ** r.bit_count() * f(cost(w | r)) for r in submasks(t)
                ) ** 2 for w in submasks(rest)
            )
            assert left == conditional == right
            cases += 1
            ties += int(any(2 * cost(w) == slack for w in submasks(base)))
    assert (cases, ties) == (65, 26)
    return cases, ties


def check_contour(mutate):
    # Fix d, take k=0 and set the numerator of the integrand to one.
    # Their horizontal integrals, divided by pi, are computed from sign(c).
    def sign(c):
        assert c != 0
        return 1 if c > 0 else -1

    signs = set()
    cases = 0
    for a in (Q(1, 8), Q(1, 4), Q(1, 2)):
        for z in (Q(0), Q(1, 3), Q(1, 2), Q(3, 4), Q(15, 16)):
            d = (1 + a) * 2 * z / (1 + z * z)
            nu = (1 + a) * (1 - z * z) / (1 + z * z)
            assert nu ** 2 + d ** 2 == (1 + a) ** 2
            q = nu - a
            assert ((a + q) ** 2 + d ** 2) == (1 + a) ** 2
            assert q and q <= 1
            signs.add(sign(q))
            cases += 1

            def integral(height):
                return (sign(a + height - nu) - sign(a + height + nu)) / (2 * nu)

            correction = (Q(-1) if mutate else Q(1)) / nu if q > 0 else Q(0)
            assert integral(2) == integral(0) + correction, "wrong sign of the contour residue"
    assert signs == {-1, 1} and cases == 15


def check_moving_boundary():
    """Check every coefficient of a finite version of the telescoping sum."""
    for end in range(1, 13):
        # S_k(H) = sum_{j >= k} T_j(H); D^k = D^0 + H_1 + ... + H_k.
        # At level j, the surviving input must be exactly D^0.
        for j in range(end + 4):
            top = min(j, end)
            for i in range(end + 1):
                from_square_or_tail = int(i <= top)
                from_change_of_cutoff = int(1 <= i <= j)
                assert from_square_or_tail - from_change_of_cutoff == int(i == 0)


def main():
    if not __debug__:
        raise SystemExit(1)
    if sys.argv[1:] not in ([], ["--mutate"]):
        raise SystemExit(2)

    check_phases()
    check_operators()
    check_sampling()
    check_tables()
    poisson_pullback()
    check_cell_correction()
    bonferroni()
    weighted_examples()
    cases, ties = check_squares()
    check_moving_boundary()
    check_contour(sys.argv[1:] == ["--mutate"])

    print("PASS: contour and cubic phases; 11 oscillator and 9 Airy operator tests")
    print("PASS: interpolation and sign identities on 246 node sets")
    print("PASS: 64 cylinders, 192 square identities, deletion and parity")
    print("PASS: Poisson moments through degree 4; six-site cell corrections")
    print("PASS: eight-bit Bonferroni bounds and six-prime remainder tests")
    print("PASS: sole violating divisor 35 above level 20 in the negative example")
    print(f"PASS: {cases} conditional squares including {ties} budget ties")
    print("PASS: 12 moving cutoffs and 15 signed contour tests")


if __name__ == "__main__":
    main()
