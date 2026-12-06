#!/usr/bin/env python3
"""Exact rational witnesses for degree-six constant-numerator stabilization.

Run with Python 3 and SymPy: python verify_construction.py
Use --full to print every rational coefficient and all Hurwitz minors.
"""
import argparse
from fractions import Fraction

import sympy as sp


S = sp.Symbol("s")
WITNESSES = (
    ("original test point", "0.955", "0.01", "1"),
    ("near the upper bound", "0.9574271", "0.00000001", "4/3"),
)


def hurwitz_minors(poly):
    """Leading principal determinants of the Hurwitz matrix, descending coefficients."""
    coefficients = poly.all_coeffs()
    degree = poly.degree()

    def entry(i, j):
        index = 2*j - i + 1
        return coefficients[index] if 0 <= index <= degree else 0

    matrix = sp.Matrix(degree, degree, entry)
    return [matrix[:i, :i].det(method="bareiss") for i in range(1, degree + 1)]


def routh_first_column(poly):
    """Independent arithmetic via the Routh array."""
    coefficients = [Fraction(int(c.p), int(c.q)) for c in poly.all_coeffs()]
    width = (len(coefficients) + 1)//2
    prev = coefficients[0::2]
    curr = coefficients[1::2] + [Fraction(0)]*(width-len(coefficients[1::2]))
    first_column = [prev[0], curr[0]]
    for _ in range(poly.degree()-1):
        assert curr[0] != 0
        row = [prev[j+1] - prev[0]*curr[j+1]/curr[0] for j in range(width-1)]
        row.append(Fraction(0))
        first_column.append(row[0])
        prev, curr = curr, row
    return first_column


def check(label, d, eps, k, full=False):
    a = sp.Poly(S**2-2*d*S+1, S, domain=sp.QQ)
    b = sp.Poly(S**2-1, S, domain=sp.QQ)
    base = sp.Poly((S+eps)**6, S, domain=sp.QQ)
    top = base*sp.Poly(S**2+2*k*eps*S, S, domain=sp.QQ)

    def functional(poly):
        rem = poly.rem(a)
        return rem.nth(1) + d*rem.nth(0)

    L = -functional(top)/functional(base)
    z = top + L*base
    y = -z.rem(a).nth(0)/2
    x = (z-y*b).exquo(a)
    assert a*x+b*y == z and x.degree() == 6 and x.LC() == 1
    assert eps > 0 and L > 0 and k > 0 and y != 0
    assert d**2 < sp.Rational(11, 12) and 16*d**4-20*d**2+5 > 0 and d > sp.Rational(951,1000)
    print(f"{label}: delta={d}, epsilon={eps}, k={k}")
    print(f"  L={L}, y={y}")
    for name, poly in [("x", x), ("Z", z)]:
        minors = hurwitz_minors(poly)
        first_column = routh_first_column(poly)
        assert all(value > 0 for value in minors)
        assert all(value > 0 for value in first_column)
        print(f"  {name}: {len(minors)} positive Hurwitz minors, "
              f"{len(first_column)} positive Routh first-column entries")
        if full:
            print(f"    descending coefficients = {poly.all_coeffs()}")
            print(f"    minors = {minors}")
    print()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    for title, delta, epsilon, damping in WITNESSES:
        check(title, *map(sp.Rational, (delta, epsilon, damping)), full=args.full)
