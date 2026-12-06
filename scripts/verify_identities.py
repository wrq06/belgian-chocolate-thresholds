"""Symbolic checks of the analytic identities used in the manuscript."""
import sympy as sp


def check_quintic():
    d, t = sp.symbols("d t", nonzero=True)
    h = 4*d**2 - 2
    z = list(sp.symbols("z0:8"))
    x = [sp.Integer(0)] * 8
    for j in range(7, 2, -1):
        x[j-2] = z[j] + 2*d*x[j-1] - x[j]
    z[1] = -sum(sp.chebyshevt(abs(j-1), d)*z[j] for j in range(8) if j != 1)
    x[0] = (x[1] - z[1]) / (2*d)
    E = x[0] - x[2]*t + x[4]*t*t
    O = x[1] - x[3]*t + x[5]*t*t
    claimed_odd = (z[3] + 2*d*z[4] + (h+1-t)*z[5] + 2*d*(h-t)*z[6]
                   + (t*t-(h+1)*t+h*h+h-1)*z[7])
    claimed_even = ((z[0]+z[2])/2+d*z[3]-(h-1)*z[4]/2-d*h*z[5]
                    +(h*h-h-1)*z[6]/2+d*(h*h-1)*z[7])
    claimed_slope = -z[4]-2*d*z[5]+(h-1)*z[6]+2*d*h*z[7]
    assert sp.cancel(O - claimed_odd) == 0
    assert sp.cancel(E.subs(t, h) - claimed_even) == 0
    assert sp.cancel(sp.diff(E, t).subs(t, h) - claimed_slope) == 0


def check_even_family():
    h, t = sp.symbols("h t")
    P = 1/(h*h-h-1)
    H = (h-1)*P
    L = H-h
    assert sp.cancel((t*t-h*t+1)*(t*t+H*t+P) + (t-1)*P - t**3*(t+L)) == 0
    assert sp.cancel(9-3*H+P-(3*h+1)*(3*h-5)*P) == 0
    assert sp.cancel(H-6-(5-3*h)*(2*h+1)*P) == 0


def check_seventh_columns():
    d = sp.Symbol("d", nonzero=True)
    u = d*d
    def coefficient(k, j):
        if k == 0:
            return int(j == 0) + sp.chebyshevu(j-2, d)/2
        return (sp.chebyshevt(k, d)*sp.chebyshevu(j-2, d)
                + (sp.chebyshevu(k-j, d) if j <= k else 0))
    H = d*sp.Matrix([sp.Rational(3, 2), 6*u-4, 24*u*u-28*u+6])
    low = sp.Matrix([sp.Rational(7, 4), 9*u-3, 36*u*u-30*u+4])
    for j in range(10):
        weight = sp.chebyshevt(abs(j-1), d)
        W = sp.Matrix([d*coefficient(k, j)+coefficient(k+1, j) for k in [0, 2, 4]])
        gauged = W + weight*H/(2*d)
        if j <= 3:
            assert all(sp.cancel(gauged[i] - weight*low[i]) == 0 for i in [1, 2])
            expected = [3*d/2, 1, 3*d/2, 3*u]
            assert sp.cancel(W[0] - expected[j]) == 0
        else:
            extra = 3*d if j == 4 else 1 if j == 5 else 0
            residual = W - H*sp.chebyshevu(j-2, d) - sp.Matrix([0, 0, extra])
            assert all(sp.cancel(v) == 0 for v in residual)
    assert sp.expand(3*H[0]*H[2]-H[1]**2-u*(12*u-11)*(6*u-1)) == 0
    assert sp.expand(3*low[0]*low[2]-low[1]**2-108*u*u+207*u/2-12) == 0


def check_quintic_rate():
    g = (1 + sp.sqrt(5))/2
    D = sp.sqrt((g+2)/4)
    S = 1/(2*g)
    k = (g-1)/(2*D)
    coefficient = 4*D*(2*g-1) + 5*(D*g-k)/S**2
    rate = sp.simplify(k*(g+1)/coefficient)
    assert sp.simplify(rate - 1/(20*g**3)) == 0
    assert sp.simplify(1 + 5*rate/S**2 - g) == 0


if __name__ == "__main__":
    check_quintic()
    check_even_family()
    check_seventh_columns()
    check_quintic_rate()
    print("PASS. Quintic identities, sextic construction, septic columns, quintic rate.")
