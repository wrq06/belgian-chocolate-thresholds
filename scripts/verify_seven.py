"""Exact univariate checks in the order-seven upper bound. Requires SymPy.

Run with python verify_seven.py. No floating point numbers are used.
"""
import sympy as sp

d = sp.symbols("d")
Q = sp.Poly(12*d**2 - 11, d)


def moment(j):
    return sp.chebyshevt(abs(j - 1), d)


def cubic_coordinates(i, k):
    """Return the first three unsigned coefficients of d*E(t) + O(t)."""
    z = [0] * 10
    z[i], z[k] = -moment(k), moment(i)
    x = [0] * 10
    for j in range(7, 0, -1):
        x[j] = sp.expand(z[j+2] + 2*d*x[j+1] - x[j+2])
    x[0] = sp.expand((z[0] + z[2] + 2*d*x[1] - x[2])/2)
    return [sp.expand(d*x[j] + x[j+1]) for j in (0, 2, 4)]


def bounds(a, b):
    return sp.Rational(a, 1000), sp.Rational(b, 1000)


def isolate_largest_root(poly, a, b):
    """Check that the largest real root up to 1 lies strictly in (a,b)/1000."""
    left, right = bounds(a, b)
    poly = sp.Poly(poly, d)
    assert poly.eval(left) * poly.eval(right) < 0
    assert poly.count_roots(left, right) == 1
    assert poly.count_roots(right, 1) == 0


def main():
    isolate_largest_root(Q, 957, 958)
    isolate_largest_root(moment(7), 965, 967)
    isolate_largest_root(moment(8), 974, 976)
    isolate_largest_root(moment(9), 980, 982)

    fields_checked = 0
    for p, lo, hi in [(6, 957, 967), (7, 965, 976), (8, 974, 982)]:
        left, right = bounds(lo, hi)
        for i in range(p + 1):
            for k in range(p + 1, 10):
                f0, f1, f2 = cubic_coordinates(i, k)
                fields = [f0, f2, 3*f0*f2 - f1**2]
                for j, expression in enumerate(fields):
                    poly = sp.Poly(expression, d)
                    quotient, remainder = poly.div(Q)
                    divisible = remainder.is_zero
                    if p == 6:
                        # At the threshold, the three i=6 rays alone
                        # saturate the quadratic inequality.
                        assert divisible == (j == 2 and i == 6)
                    if divisible:
                        poly = quotient
                    assert poly.eval(left) > 0
                    assert poly.count_roots(left, right) == 0
                    fields_checked += 1
    assert fields_checked == 138

    print("PASS: four root brackets, 138 sign checks, and three equality rays.")


if __name__ == "__main__":
    main()
