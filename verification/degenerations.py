#!/usr/bin/env python3
"""Exact certificate for the singular members of the cubic pencil.

The pencil is X_t = {P + tQ = 0} in the hyperplane sum z_i = 0, with X_infinity
given by Q = 0.  The certificate proves:

* X_t is smooth unless t = 0, infinity, t^2 = -1/3 or t^2 = 9/5;
* X_0 has exactly ten singular points and X_infinity exactly six, all nodes;
* for t^2 = -1/3 there are exactly five singular points, all of type A_2;
* for t^2 = 9/5 the equation is a multiple of the Hankel determinant, whose
  singular locus is computed in the text.

Smoothness.  In the Fourier coordinates x_0,...,x_4 of the paper, with s = ct
and c^2 = 5, the file degenerations-certificate.json gives an identity

    m(s) x_1^6 = sum_j H_j dF_s/dx_j,   m(s) = const s (s-3)^2 (s+3)^5 (3s^2+5),

with H_j in Z[s][x].  It is checked by expansion.  The substitution
(x_1,x_2,x_3,x_4) -> (x_2,x_4,x_1,x_3) takes F_s to F_{-s}.  So if s is not 0,
3, -3 and 3s^2+5 is not 0, all of x_1,...,x_4 vanish at a singular point, and
then dF_s/dx_0 = -72 x_0^2 forces x_0 = 0.

Singular points.  Let Z be the scheme cut out by the partial derivatives.
Explicit points of Z, for A_2 with one tangent direction each, impose N
independent conditions on forms of degrees 4 and 5.  The derivatives span a
space of codimension N in both degrees.  The Hilbert function h of the
saturated ideal of Z then has h(4) = h(5) = N.  Dividing by a linear nonzero
divisor shows that h is constant from there on, so Z has length N and is what
was written down.  Local length one is a node and local length two is A_2.
The two ranks are computed modulo a prime.  A rank can only drop under
reduction, and both ranks are used only as lower bounds.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

POSITIVE = [
    (0, 1, 2), (0, 1, 4), (0, 2, 5), (0, 3, 4), (0, 3, 5),
    (1, 2, 3), (1, 3, 5), (1, 4, 5), (2, 3, 4), (2, 4, 5),
]
SIGN = {triple: (1 if triple in POSITIVE else -1)
        for triple in combinations(range(6), 3)}
CERTIFICATE = Path(__file__).with_name("degenerations-certificate.json")
PRIME = 31  # contains a primitive cube root of unity


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit("FAIL: " + message)


# Polynomials in one variable: integer lists, constant term first.

def trim(poly):
    poly = list(poly)
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def add(left, right):
    size = max(len(left), len(right))
    return trim((left[i] if i < len(left) else 0)
                + (right[i] if i < len(right) else 0) for i in range(size))


def multiply(left, right):
    result = [0] * (len(left) + len(right))
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return trim(result)


def reduce_cyclic(poly, order):
    """Normal form modulo 1 + w + ... + w^(order-1), order prime."""
    folded = [0] * order
    for i, a in enumerate(poly):
        folded[i % order] += a
    return trim(a - folded[-1] for a in folded[:-1])


# Forms: dictionaries from exponent tuples to polynomials in one variable.

def form_add(left, right):
    result = dict(left)
    for exponent, value in right.items():
        result[exponent] = add(result.get(exponent, []), value)
        if not result[exponent]:
            del result[exponent]
    return result


def form_multiply(left, right):
    result = {}
    for e, a in left.items():
        for f, b in right.items():
            key = tuple(i + j for i, j in zip(e, f))
            result[key] = add(result.get(key, []), multiply(a, b))
    return {key: value for key, value in result.items() if value}


def unit(index, size=5):
    return tuple(int(i == index) for i in range(size))


def derivative(form, index):
    result = {}
    for exponent, value in form.items():
        if exponent[index]:
            key = tuple(e - (i == index) for i, e in enumerate(exponent))
            result[key] = [exponent[index] * a for a in value]
    return result


def permute(form, target):
    """Replace x_i by x_target[i]."""
    result = {}
    for exponent, value in form.items():
        key = [0] * 5
        for i, e in enumerate(exponent):
            key[target[i]] += e
        result[tuple(key)] = value
    return result


def fourier_form():
    """Three times the Fourier equation of the paper, coefficients in Z[s]."""
    return {
        (3, 0, 0, 0, 0): [-24],
        (1, 1, 0, 0, 1): [6, -6], (1, 0, 1, 1, 0): [6, 6],
        (0, 2, 0, 1, 0): [3, 1], (0, 0, 1, 0, 2): [3, 1],
        (0, 1, 2, 0, 0): [3, -1], (0, 0, 0, 2, 1): [3, -1],
    }


def check_fourier(form):
    """Compare P + (s/c)Q with the Fourier form over Z[w], w^5 = 1."""
    coordinates = [
        {unit(m): reduce_cyclic([0] * (m * k % 5) + [1], 5) for m in range(5)}
        for k in range(5)
    ] + [{unit(0): [-5]}]  # five times z_0,...,z_4,z_infinity
    total = {}
    for coordinate in coordinates:
        total = form_add(total, coordinate)
    total = {e: reduce_cyclic(v, 5) for e, v in total.items()}
    require(not any(total.values()), "coordinates do not sum to zero")
    for m in range(5):  # the inverse transform
        for n in range(5):
            value = []
            for k in range(5):
                value = add(value, [0] * ((n - m) * k % 5) + [1])
            require(reduce_cyclic(value, 5) == ([5] if m == n else []),
                    "Fourier matrix is not invertible")
    p_form, q_form = {}, {}
    for coordinate in coordinates:
        cube = form_multiply(coordinate, form_multiply(coordinate, coordinate))
        p_form = form_add(p_form, cube)
    for (i, j, k), sign in SIGN.items():
        term = form_multiply(form_multiply(coordinates[i], coordinates[j]),
                             coordinates[k])
        q_form = form_add(q_form, {e: [sign * a for a in v]
                                   for e, v in term.items()})
    c = [1, 0, 2, 2]
    require(reduce_cyclic(multiply(c, c), 5) == [5], "c^2 is not 5")
    q_form = {e: multiply(c, v) for e, v in q_form.items()}
    for number, (source, scale) in enumerate([(p_form, 5), (q_form, 25)]):
        actual = {e: reduce_cyclic(v, 5) for e, v in source.items()}
        actual = {e: v for e, v in actual.items() if v}
        expected = {e: [scale * v[number]] for e, v in form.items()
                    if len(v) > number}
        require(actual == expected, "Fourier form differs")


def check_smoothness(form):
    data = json.loads(CERTIFICATE.read_text())
    factored = [data["constant"]]
    for factor, power in (([0, 1], 1), ([-3, 1], 2), ([3, 1], 5), ([5, 0, 3], 1)):
        for _ in range(power):
            factored = multiply(factored, factor)
    require(data["constant"] != 0, "multiplier vanishes")
    partials = [derivative(form, index) for index in range(5)]
    total = {}
    for index, exponent, coefficients in data["cofactors"]:
        total = form_add(total, form_multiply(
            {tuple(exponent): coefficients}, partials[index]))
    require(total == {(0, 6, 0, 0, 0): factored}, "cofactor identity fails")
    opposite = {e: trim(a * (-1) ** i for i, a in enumerate(v))
                for e, v in form.items()}
    require(permute(form, (0, 2, 4, 1, 3)) == opposite, "symmetry s -> -s fails")
    pure = {e: v for e, v in partials[0].items() if not any(e[1:])}
    require(pure == {(2, 0, 0, 0, 0): [-72]}, "x_0 derivative differs")


def check_chordal(form):
    """At s = -3 the form is 24 times the Hankel determinant in
    (x_4, i x_2/2, x_0, i x_3/2, x_1).  The symmetry covers s = 3."""
    value = {e: sum(a * (-3) ** i for i, a in enumerate(v)) for e, v in form.items()}
    value = {e: a for e, a in value.items() if a}
    # Hankel determinant a c e + 2 b c d - a d^2 - b^2 e - c^3
    hankel = {(1, 0, 1, 0, 1): 1, (0, 1, 1, 1, 0): 2, (1, 0, 0, 2, 0): -1,
              (0, 2, 0, 0, 1): -1, (0, 0, 3, 0, 0): -1}
    expected = {}
    for (a, b, c, d, e), coefficient in hankel.items():
        # b and d occur together to even order: (i/2)^2 = -1/4
        expected[(c, e, b, d, a)] = coefficient * 24 * Fraction(-1, 4) ** ((b + d) // 2)
    require(value == expected, "chordal member is not the Hankel determinant")


# Members in the six coordinates, over Z[w] with w^2 + w + 1 = 0.

def times(left, right):
    a, b = left
    c, d = right
    return (a * c - b * d, a * d + b * c - b * d)


def plus(left, right):
    return (left[0] + right[0], left[1] + right[1])


def quadrics(p_weight, q_weight):
    """dF/dz_i - dF/dz_5 for i < 5, where F = p P + q Q, as symmetric matrices
    in all six coordinates."""
    gradient = []
    for i in range(6):
        matrix = [[(0, 0)] * 6 for _ in range(6)]
        matrix[i][i] = times((6, 0), p_weight)
        for triple, sign in SIGN.items():
            if i in triple:
                j, k = (n for n in triple if n != i)
                matrix[j][k] = matrix[k][j] = times((sign, 0), q_weight)
        gradient.append(matrix)
    return [
        [[plus(gradient[i][j][k], times((-1, 0), gradient[5][j][k]))
          for k in range(6)] for j in range(6)]
        for i in range(5)
    ]


def bilinear(matrix, left, right):
    total = (0, 0)
    for j in range(6):
        for k in range(6):
            total = plus(total, times(matrix[j][k], times(left[j], right[k])))
    return total


def in_plane(vector):
    total = (0, 0)
    for entry in vector:
        total = plus(total, entry)
    return total == (0, 0)


def rank_modulo(rows):
    pivots = {}
    for row in rows:
        row = [entry % PRIME for entry in row]
        for column in range(len(row)):
            if not row[column]:
                continue
            if column in pivots:
                factor = row[column]
                row = [(a - factor * b) % PRIME for a, b in zip(row, pivots[column])]
            else:
                inverse = pow(row[column], -1, PRIME)
                pivots[column] = [a * inverse % PRIME for a in row]
                break
    return len(pivots)


def exponents(degree):
    return [e for e in product(range(degree + 1), repeat=5) if sum(e) == degree]


def check_scheme(weights, points, tangents):
    """The derivative scheme consists exactly of the points, with the given
    tangent directions."""
    forms = quadrics(*weights)
    for point in points:
        require(in_plane(point) and any(e != (0, 0) for e in point), "bad point")
        require(all(bilinear(q, point, point) == (0, 0) for q in forms),
                "point is not singular")
    for point, tangent in zip(points, tangents):
        require(in_plane(tangent), "tangent leaves the hyperplane")
        require(all(bilinear(q, point, tangent) == (0, 0) for q in forms),
                "direction is not tangent to the singular scheme")
    length = len(points) + len(tangents)
    root = next(n for n in range(2, PRIME) if (n * n + n + 1) % PRIME == 0)

    def reduce(entry):
        return (entry[0] + root * entry[1]) % PRIME

    reduced = []
    for matrix in forms:  # z_5 = -(z_0+...+z_4)
        m = [[reduce(entry) for entry in row] for row in matrix]
        poly = {}
        for j in range(5):
            for k in range(5):
                key = tuple(int(j == i) + int(k == i) for i in range(5))
                poly[key] = poly.get(key, 0) + m[j][k] - m[j][5] - m[5][k] + m[5][5]
        reduced.append(poly)
    for degree in (4, 5):
        monomials = exponents(degree)
        place = {e: i for i, e in enumerate(monomials)}
        rows = []
        for shift in exponents(degree - 2):
            for poly in reduced:
                row = [0] * len(monomials)
                for e, value in poly.items():
                    row[place[tuple(a + b for a, b in zip(e, shift))]] = value
                rows.append(row)
        require(rank_modulo(rows) == len(monomials) - length,
                "derivatives have the wrong rank")
        conditions = []
        for point in points:
            p = [reduce(entry) for entry in point[:5]]
            conditions.append([evaluate(e, p) for e in monomials])
        for point, tangent in zip(points, tangents):
            p = [reduce(entry) for entry in point[:5]]
            v = [reduce(entry) for entry in tangent[:5]]
            conditions.append([
                sum(e[i] * v[i] * evaluate(tuple(a - (n == i) for n, a in enumerate(e)), p)
                    for i in range(5) if e[i])
                for e in monomials])
        require(rank_modulo(conditions) == length, "conditions are dependent")
    return length


def evaluate(exponent, point):
    value = 1
    for coordinate, power in zip(point, exponent):
        value = value * pow(coordinate, power, PRIME) % PRIME
    return value


def integers(vector):
    return tuple((entry, 0) for entry in vector)


def cusps(root):
    """Singular points with cube-root coordinates for 3t = root, and one tangent
    direction at each.  The direction at (z_i) is (conjugate of z_i)."""
    units = ((1, 0), (0, 1), (-1, -1))
    forms = quadrics((3, 0), root)
    points = [
        ((1, 0),) + rest for rest in product(units, repeat=5)
        if in_plane(((1, 0),) + rest)
        and all(bilinear(q, ((1, 0),) + rest, ((1, 0),) + rest) == (0, 0)
                for q in forms)
    ]
    return points, [tuple(times(z, z) for z in point) for point in points]


def main() -> str:
    form = fourier_form()
    check_fourier(form)
    check_smoothness(form)
    check_chordal(form)
    for square, t_square, value in (
        (0, 0, 0), (Fraction(-5, 3), Fraction(-1, 3), -27),
        (9, Fraction(9, 5), Fraction(729, 5)),
    ):
        require(Fraction(square) / 5 == t_square and 81 * t_square == value,
                "T-value differs")

    segre = [integers(1 if i in half else -1 for i in range(6))
             for half in combinations(range(6), 3) if 0 in half]
    six = [integers(5 if i == j else -1 for i in range(6)) for j in range(6)]
    require(check_scheme(((1, 0), (0, 0)), segre, []) == 10, "X_0")
    require(check_scheme(((0, 0), (1, 0)), six, []) == 6, "X_infinity")
    for root in ((1, 2), (-1, -2)):  # the two square roots of -3
        require(times(root, root) == (-3, 0), "square root of -3")
        points, tangents = cusps(root)
        require(len(points) == 5, "number of cusps")
        require(check_scheme(((3, 0), root), points, tangents) == 10, "cusps")

    return (
        "Fourier form of P+tQ verified with s=ct, c^2=5\n"
        "smooth unless t=0, t=infinity, t^2=-1/3 or t^2=9/5\n"
        "t=0, T=0: exactly 10 singular points, all nodes\n"
        "t=infinity, T=infinity: exactly 6 singular points, all nodes\n"
        "t^2=-1/3, T=-27: exactly 5 singular points, all of type A2\n"
        "t^2=9/5, T=729/5: multiple of the Hankel determinant\n"
        "PASS\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", type=Path)
    args = parser.parse_args()
    output = main()
    if args.check is not None and output != args.check.read_text():
        raise SystemExit("degeneration output differs from checked fixture")
    print(output, end="")
