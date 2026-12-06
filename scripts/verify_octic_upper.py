"""Exact finite checks for the eighth-order upper bound (requires SymPy)."""
import sympy as sp

d, H, v = sp.symbols("d H v", real=True)
left, right = sp.Rational(4797,5000), sp.Rational(24,25)


def positive_on_interval(expr):
    poly = sp.Poly(expr, d)
    assert poly.eval(left) > 0
    assert poly.count_roots(left, right) == 0


def generator_bounds():
    for k in range(11):
        weight = sp.chebyshevt(abs(k-1), d)
        positive_on_interval(weight if k <= 6 else -weight)
    checked = 0
    for i in range(7):
        for j in range(7,11):
            z = [0] * 11
            z[i] = -sp.chebyshevt(j-1,d)
            z[j] = sp.chebyshevt(abs(i-1),d)
            x = [0] * 11
            for a in range(8,0,-1):
                x[a] = sp.expand(z[a+2] + 2*d*x[a+1] - x[a+2])
            fields = [x[1], x[5], 3*x[1]-2*x[3],
                      4*x[1]*x[5]-x[3]**2, sp.chebyshevu(j-i-1,d)]
            for f in fields:
                positive_on_interval(f)
                checked += 1
    assert checked == 140
    print("PASS: 11 weight signs and 140 strict generator inequalities.")


def endpoint():
    A, t = sp.symbols("A t")
    b, q = H-1, H**2-H-1
    w = b-2*v
    c = v*v*w
    F = 3*v*v-2*b*v+q
    remainder = sp.rem((t*t+H*t+1)*(1-v*t)**2*(1-w*t)-(1+t)
                       -t**3*(-c*t*t+(q-H*c)*t+H*q-b-c),F,v)
    assert sp.expand(remainder) == 0
    disc = (q-H*c)**2 + 4*c*(H*q-b-c)
    endpoint_poly = sp.Poly(2304*A**8-1536*A**7-896*A**6+1328*A**4
                            +896*A**3-1016*A**2-440*A+89, A)
    resultant = sp.resultant(F,disc,v)
    assert sp.expand(resultant - q**4*endpoint_poly.as_expr().subs(A,H/2)) == 0
    aleft, aright = 2*left**2-1, 2*right**2-1
    assert endpoint_poly.count_roots(aleft,aright) == 1
    for point, sign in [(left,1),(sp.Rational(1919,2000),-1)]:
        h = 4*point**2-2
        radical = -2*h*h+h+4
        assert radical > 0
        V = (h-1+sp.sqrt(radical))/3
        delta = sp.expand(disc.subs({H:h,v:V}))
        assert sp.sign(delta) == sign
    print("PASS: canonical residual identity, endpoint resultant, unique real "
          "root, and signs on the larger-critical-point branch.")


if __name__ == "__main__":
    generator_bounds()
    endpoint()
