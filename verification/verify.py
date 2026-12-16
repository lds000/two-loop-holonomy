"""Independent exact calculations for the two triangles. Run without arguments for JSON."""

import json
from collections import deque
from functools import cache

import sympy as sp
from sympy.physics.matrices import msigma

I2, I4 = sp.eye(2), sp.eye(4)
BASIS = (I2, *(msigma(i) for i in (1, 2, 3)))
LAMBDA = sp.Symbol("lambda")
S, D = sp.symbols("S D")
UNIT = (1, 1, 1, 1, 1, 1)
DOUBLED = (2, 2, 2, 1, 1, 1)
WORDS = ("A", "B", "BA", "BAA", "BBA", "BABABA")
# Each tuple gives aI + i(bX+cY+dZ), up to a scalar. Order is A, B.
EXAMPLES = {
    "dihedral": ((1, 0, 0, 1), (0, 1, 0, 0)),
    "tetrahedral": ((1, 1, 1, 1), (1, 1, -1, -1)),
    "dense": ((2, 1, 1, 2), (1, 2, 2, -1)),
}


def lift(q):
    """Keep the norm implicit so rational examples stay in the Gaussian rationals."""
    a, b, c, d = q
    return sp.ImmutableMatrix(
        [[a + sp.I * d, c + sp.I * b], [-c + sp.I * b, a - sp.I * d]]
    )


def losses(pair):
    """The determinant of an unnormalized lift is the squared normalization factor."""
    gates = dict(zip("AB", map(lift, pair)))
    results = {}
    for word in WORDS:
        w = I2
        # Matrix order, with the rightmost letter acting first.
        for letter in word:
            w = (w * gates[letter]).applyfunc(sp.expand)
        results[word] = sp.simplify(1 - w.trace() ** 2 / (4 * w.det()))
    return results


def invariants(p):
    x, y, z, r = (p[w] for w in WORDS[:4])
    return x + y, sp.expand(2 * (1 - 2 * x) * (1 - 2 * z) - (1 - 2 * r) - (1 - 2 * y))


@cache
def transport(q):
    """Compute conjugation in the Hermitian basis using the trace pairing."""
    u = lift(q)
    images = [u * e * u.H for e in BASIS]
    return sp.ImmutableMatrix(
        4, 4, lambda i, j: sp.simplify((BASIS[i] * images[j]).trace() / (2 * u.det()))
    )


def network(pair, weights=UNIT):
    """One four-row difference operator per oriented edge. No spectral formulas."""
    a, b = map(transport, pair)
    edges = [(0, 1, I4), (1, 2, I4), (2, 0, a), (0, 3, I4), (3, 4, I4), (4, 0, b)]
    rows = []
    for i, j, r in edges:
        row = sp.zeros(4, 20)
        row[:, 4 * i : 4 * i + 4] = -r
        row[:, 4 * j : 4 * j + 4] = I4
        rows.append(row)
    gradient = sp.Matrix.vstack(*rows)
    return gradient.T * sp.kronecker_product(sp.diag(*weights), I4) * gradient


def predicted_polynomial(s, d):
    """Return det(lambda I - L) in the original unweighted units."""
    z = LAMBDA
    h = z * (3 - z) * (5 - z)
    return sp.Poly(
        ((1 - z) * (3 - z)) ** 4 * h * (h - 4 * s) * (h**2 - 4 * s * h + 4 * d), z
    )


def newton_sums(poly, count):
    """Power sums of the roots, counted with multiplicity, via Newton's identities."""
    if not poly.is_monic or not 1 <= count <= poly.degree():
        raise ValueError("Require a monic polynomial and 1 <= count <= degree")
    c = poly.all_coeffs()
    sums = {}
    for k in range(1, count + 1):
        sums[k] = sp.expand(-k * c[k] - sum(c[i] * sums[k - i] for i in range(1, k)))
    return sums


def finite_closure(pair, limit=120):
    """Enumerate exact spatial rotations. Hitting the guard never implies density."""
    generators = [transport(q)[1:, 1:] for q in pair]
    identity = sp.ImmutableMatrix.eye(3)
    pending = deque([identity])
    seen = {identity}
    while pending:
        rotation = pending.popleft()
        for g in generators:
            product = g * rotation
            if product not in seen:
                if len(seen) >= limit:
                    raise ValueError("Finite closure exceeded search limit")
                seen.add(product)
                pending.append(product)
    return seen


def ordered_interval(poly, index):
    """Certified real-root interval for a one-based index, counting multiplicity."""
    if not 1 <= index <= poly.degree():
        raise ValueError("Index outside polynomial degree")
    intervals = poly.intervals(eps=sp.Rational(1, 10**15))
    if sum(m for _, m in intervals) != poly.degree():
        raise ValueError("A real spectrum is required")
    for interval, multiplicity in intervals:
        index -= multiplicity
        if index <= 0:
            return interval
    raise RuntimeError("Missing root")


def rounded(interval):
    """Only print digits that agree at both rational endpoints."""
    units = {sp.floor(t * 10**10 + sp.Rational(1, 2)) for t in interval}
    if len(units) != 1:
        raise ValueError("Refine the root interval first")
    integer = int(units.pop())
    return f"{integer // 10**10}.{integer % 10**10:010d}"


def report():
    expected = predicted_polynomial(sp.Rational(3, 2), 2)
    cases = {}
    l13 = {}
    for name, pair in EXAMPLES.items():
        p = losses(pair)
        s, d = invariants(p)
        base = network(pair)
        changed = network(pair, DOUBLED)
        poly = sp.Poly(base.charpoly(LAMBDA).as_expr(), LAMBDA)
        if poly != expected or poly != predicted_polynomial(s, d):
            raise ArithmeticError(f"Characteristic polynomial mismatch for {name}")
        entry = {
            "losses": {w: str(v) for w, v in p.items()},
            "S": str(s),
            "D": str(d),
        }
        if name == "dense":
            # A rational nonintegral 2 cos(theta_A) excludes finite order.
            # B must move the unoriented axis of A. See README for the argument.
            twice_cos = 2 * (1 - 2 * p["A"])
            if not (
                twice_cos.is_Rational
                and not twice_cos.is_integer
                and d > 0
                and p["B"] < 1
            ):
                raise ArithmeticError("Density hypotheses not satisfied")
            entry["twice_cos_angle_A"] = str(twice_cos)
        else:
            entry["projective_group_order"] = len(finite_closure(pair))
        l13[name] = ordered_interval(
            sp.Poly(changed.charpoly(LAMBDA).as_expr(), LAMBDA), 13
        )
        entry["left_doubled"] = {
            "trace_L_cubed": str((changed**3).trace()),
            "lambda_13_rounded": rounded(l13[name]),
        }
        cases[name] = entry
    a, b = l13["dense"], l13["tetrahedral"]
    return {
        "common_characteristic_polynomial": str(sp.factor(expected.as_expr())),
        "common_power_sums": newton_sums(expected, 6),
        "networks": cases,
        "left_doubled_lambda_13_dense_minus_tetrahedral_rounded": rounded(
            (a[0] - b[1], a[1] - b[0])
        ),
    }


def render():
    return json.dumps(report(), indent=2, default=str) + "\n"


if __name__ == "__main__":
    print(render(), end="")
