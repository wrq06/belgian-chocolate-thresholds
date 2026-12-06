"""Exact signs for the sixth-order upper bound and the unique limiting face."""
import sympy as sp


def verify():
    d = sp.Symbol("d")
    weights = [sp.chebyshevt(abs(k - 1), d) for k in range(9)]
    odd = []
    for k in range(9):
        x = [sp.Integer(0)] * 9
        for j in range(8, 2, -1):
            x[j-2] = sp.expand(int(k == j) + 2*d*x[j-1] - x[j])
        odd.append(sp.Matrix([x[1], x[3], x[5]]))

    # Rational enclosure for [sqrt(11/12), cos(pi/14)].
    lo, hi = sp.Rational(957, 1000), sp.Rational(976, 1000)
    assert lo**2 < sp.Rational(11, 12) < hi**2
    # cos(pi/14) is the largest root of T7. The rational hi is above it.
    assert sp.Poly(sp.chebyshevt(7, d), d).count_roots(hi, 1) == 0
    zero_factor = sp.Poly(12*d*d - 11, d)
    d6 = sp.sqrt(33) / 6
    for j in [7, 8]:
        table = []
        for i in range(j):
            p, q, r = weights[i]*odd[j] - weights[j]*odd[i]
            det = sp.Poly(sp.expand(4*p*r - q*q), d)
            # r is tested where the generator is active. For j=7, r=C_i.
            # For j=8, r=2d C_i for i<7 and r=C_6 for i=7.
            expected = weights[i] if j == 7 else (2*d*weights[i] if i < 7 else weights[6])
            assert sp.expand(r - expected) == 0
            if det.rem(zero_factor).is_zero:
                det = det.exquo(zero_factor)
            assert det.eval(lo) > 0 and det.count_roots(lo, hi) == 0
            if i <= 6:
                assert r.subs(d, d6).simplify() > 0
                table.append(sp.simplify((4*p*r - q*q).subs(d, d6)))
                if i == 6:
                    t = sp.Symbol("t")
                    assert sp.simplify((p-q*t+r*t*t-r*(t-3)**2).subs(d, d6)) == 0
        assert all(v > 0 for v in table[:6]) and table[6] == 0
        print(f"j={j}: {table}")
    print("PASS. All 15 determinants and both singular generators checked.")


if __name__ == "__main__":
    verify()
