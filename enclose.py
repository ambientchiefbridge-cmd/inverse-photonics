"""Tiny outward-rounded interval arithmetic. Endpoints are integer multiples of 2**-96."""
from math import isqrt

UNIT = 1 << 96


def ceil_div(n, d):
    return -((-n) // d)


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if type(lo) is not int or type(hi) is not int or lo > hi:
            raise ValueError("invalid integer endpoints")
        self.lo, self.hi = lo, hi

    @staticmethod
    def ratio(p, q=1):
        if q <= 0:
            raise ValueError("positive denominator required")
        return Box((p * UNIT) // q, ceil_div(p * UNIT, q))

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return Box(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Box(min(products) // UNIT, ceil_div(max(products), UNIT))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ValueError("denominator must be strictly positive")
        return self * Box(UNIT**2 // other.hi, ceil_div(UNIT**2, other.lo))

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("negative radicand")
        up = isqrt(self.hi * UNIT)
        return Box(isqrt(self.lo * UNIT), up + (up * up < self.hi * UNIT))

    def approx(self):
        """Display only. No test of theorems uses a floating-point value."""
        return (self.lo + self.hi) / (2 * UNIT)


ZERO, ONE, TWO = [Box.ratio(n) for n in range(3)]


class Jet:
    """Interval value and enclosure of its first derivative."""
    __slots__ = ("v", "d")

    def __init__(self, value, derivative=ZERO):
        self.v, self.d = value, derivative

    def __add__(self, y):
        return Jet(self.v + y.v, self.d + y.d)

    def __neg__(self):
        return Jet(-self.v, -self.d)

    def __sub__(self, y):
        return Jet(self.v - y.v, self.d - y.d)

    def __mul__(self, y):
        return Jet(self.v * y.v, self.d * y.v + self.v * y.d)

    def __truediv__(self, y):
        z = self.v / y.v
        return Jet(z, (self.d - z * y.d) / y.v)

    def sqrt(self):
        z = self.v.sqrt()
        return Jet(z, self.d / (TWO * z))


def log_base_interval(x):
    """Natural log on [1,2], from 36 terms of 2 atanh((x-1)/(x+1))."""
    if x.lo < UNIT or x.hi > 2*UNIT:
        raise ValueError("argument outside reduced range")
    t = (x - ONE) / (x + ONE)
    z = t * t
    term, total = t, ZERO
    for k in range(1, 72, 2):
        total = total + term / Box.ratio(k)
        term = term * z
    # Remaining terms start at exponent 73. Denominators >= 73.
    tail = (TWO * term) / (Box.ratio(73) * (ONE - z))
    return TWO * total + Box(0, tail.hi)


def log_positive(x):
    """Enclose log of a positive interval with independent endpoint reductions."""
    if x.lo <= 0:
        raise ValueError("log argument is not positive")
    log2 = log_base_interval(TWO)

    def endpoint(tick):
        k = tick.bit_length() - UNIT.bit_length()
        mantissa = Box.ratio(tick, 1 << (tick.bit_length()-1))
        return Box.ratio(k) * log2 + log_base_interval(mantissa)

    return Box(endpoint(x.lo).lo, endpoint(x.hi).hi)
