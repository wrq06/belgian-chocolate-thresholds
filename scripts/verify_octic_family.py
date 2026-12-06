#!/usr/bin/env python3
"""Symbolic identities for the eighth-order lower bound and an exact rational instance.

Run with Python 3 and SymPy: python verify_octic_family.py
The root-crossing and damping arguments are given in the accompanying paper.
"""
import sympy as sp

A, r, t, u, v, k = sp.symbols("A r t u v k", real=True)
B = 4*A**2 - 2*A - 1
C = 2*A - 1
Q = t**3 + B*r*t**2 + C*r*t + r
f = (B*r - 2*A)**2 - 4*(1 + (C - 2*A*B)*r)
V = B*r/2 - A
endpoint = sp.Poly(
    2304*A**8-1536*A**7-896*A**6+1328*A**4+896*A**3-1016*A**2-440*A+89, A
)
base_A = sp.Rational(21, 25)
upper_A = sp.Rational(841, 1000)


def check_family():
    z = t**3*(t + V)**2
    residual = (t**2-2*A*t+1)*Q + r*(t-1) - z
    assert sp.expand(residual + t**3*f/4) == 0
    disc = sp.cancel(sp.discriminant(Q, t)/r**2)
    assert sp.expand(sp.resultant(f, disc, r) - B**4*endpoint.as_expr()) == 0
    assert endpoint.count_roots(sp.Rational(5, 6), base_A) == 0
    assert endpoint.count_roots(base_A, upper_A) == 1
    bounds_d = tuple(map(sp.Rational, ("0.95940993354298", "0.95940993354300")))
    bounds_A = tuple(2*d**2-1 for d in bounds_d)
    assert base_A < bounds_A[0] < bounds_A[1] < upper_A
    assert endpoint.count_roots(*bounds_A) == 1
    lo, hi = sp.Integer(111), sp.Rational(1111,10)
    assert f.subs({A:base_A, r:lo}) < 0 < f.subs({A:base_A, r:hi})
    for R in (lo, hi):
        at_base = {A:base_A, r:R}
        assert 7 < V.subs(at_base) < 8
        checks = [(0,1), (3,-1), (5,1), (8,1), (9,-1)]
        assert all(sign*Q.subs({**at_base, t:-point}) > 0 for point, sign in checks)
    d = sp.Symbol("d")
    c6, c8, c10 = [sp.chebyshevt(n,d) for n in (5,7,9)]
    assert sp.expand(c8**2 - c6*c10 - 4*d**2*(1-d**2)) == 0
    e, s, velocity = sp.symbols("epsilon s velocity", real=True)
    omega = sp.Symbol("omega", real=True)
    closed = (s+e)**6*(s**2+2*k*e*s+v+velocity*e)**2
    speed = sp.diff(closed, e).subs({e:0,s:sp.I*omega})
    expected = 2*omega**5*(v-omega**2)*(3*v-(3+2*k)*omega**2)
    assert sp.expand(sp.im(speed) - expected) == 0
    print("Family identity, resultant, initial root ordering, interpolation")
    print("derivative and root drift polynomial all passed exactly.")
    print("Exact root isolation gives 0.95940993354298 < d_dagger < 0.95940993354300.")


def check_witness():
    d, eps, v0, damping = map(sp.Rational, ("0.9594099","0.00000001","6.8043","1.35"))
    s = sp.Symbol("s")
    a = sp.Poly(s**2-2*d*s+1, s)
    b = sp.Poly(s**2-1, s)
    base = sp.Poly((s+eps)**6*(s**2+2*damping*eps*s+v0),s)
    high = base*sp.Poly(s**2+2*damping*eps*s,s)

    def functional(p):
        rem = p.rem(a)
        return rem.nth(1)+d*rem.nth(0)

    L = -functional(high)/functional(base)
    z = high+L*base
    y = -z.rem(a).nth(0)/2
    x = (z-b*y).exquo(a)
    assert L > 0 and y != 0 and x.degree() == 8 and a*x+b*y == z
    for name, p in [("x", x), ("Z", z)]:
        c = p.all_coeffs()
        n = p.degree()
        h = sp.Matrix(n,n,lambda i,j: c[2*j-i+1] if 0 <= 2*j-i+1 <= n else 0)
        assert all(h[:m,:m].det(method="bareiss") > 0 for m in range(1, n+1))
        print(f"delta={d}, {name}: all {n} Hurwitz determinants strictly positive.")


if __name__ == "__main__":
    check_family()
    check_witness()
