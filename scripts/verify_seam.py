"""Rational certificate for the sixth-order seam at d=cos(pi/10).

Run with Python 3. The whole rational interval containing d is certified.
All operations (including the final bounds) use fractions.Fraction.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    @classmethod
    def enclose(cls, value):
        if isinstance(value, cls):
            return value
        value = Q(value)
        return cls(value, value)

    def __add__(self, other):
        other = self.enclose(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.enclose(other)

    def __rsub__(self, other):
        return self.enclose(other) + -self

    def __mul__(self, other):
        other = self.enclose(other)
        products = [a * b for a in (self.lo, self.hi)
                    for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.enclose(other)
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def strictly_inside(self, lower, upper):
        return Q(lower) < self.lo <= self.hi < Q(upper)


def verify():
    d = Interval(Q('0.951056516'), Q('0.951056517'))
    # The largest root solves 16d^4-20d^2+5=0. The polynomial
    # is strictly increasing for d>sqrt(5/8), which includes this bracket.
    minimal = lambda x: 16*x**4 - 20*x*x + 5
    assert d.lo**2 > Q(5, 8) and minimal(d.lo) < 0 < minimal(d.hi)
    weights = [d, Interval.enclose(1)]
    for _ in range(2, 9):
        weights.append(2*d*weights[-1] - weights[-2])

    r, c = Q(1, 20), Q(1, 5)
    B = [comb(6, k) * r**(6-k) for k in range(7)]
    F = [sum(B[k]*weights[j+k] for k in range(7)) for j in range(3)]
    L = -(F[2] + c*F[1]) / F[0]
    assert L.strictly_inside('6.32', '6.33')

    # Z = (s+r)^6 (s^2+c*s+L). F(Z)=0 ensures that the
    # quotient by a is exact after subtracting the constant multiple of b.
    z = [sum(B[n-j]*coefficient for j, coefficient in enumerate([L, c, 1])
             if 0 <= n-j <= 6) for n in range(9)]
    x = [Interval.enclose(0) for _ in range(9)]
    for k in range(6, 0, -1):
        x[k] = z[k+2] + 2*d*x[k+1] - x[k+2]
    x[0] = (x[1] - z[1]) / (2*d)
    y = x[0] - z[0]
    assert y.strictly_inside('15.72', '15.74')

    # Routh array. The first column alone decides strict Hurwitz stability.
    above = x[6::-2]
    below = x[5::-2] + [Interval.enclose(0)]
    first = [above[0], below[0]]
    for _ in range(5):
        row = [above[j+1] - above[0]*below[j+1]/below[0] for j in range(3)]
        above, below = below, row + [Interval.enclose(0)]
        first.append(below[0])
    assert first[0] == Interval.enclose(1)
    bounds = [('2.40', '2.41'), ('2.28', '2.29'), ('4.84', '4.86'),
              ('6.68', '6.69'), ('1.97', '1.99'), ('15.72', '15.74')]
    for interval, (lower, upper) in zip(first[1:], bounds):
        assert interval.strictly_inside(lower, upper)
    print("PASS. L and y are positive; all seven Routh entries are positive.")


if __name__ == "__main__":
    verify()
