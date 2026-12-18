"""Offline companion checks. Run with python3 -I -B verify_pc14694.py.

Exact polynomial identities and seeded rational tests are separate from
floating-point quadrature. These checks do not certify asymptotic estimates.
"""

from fractions import Fraction as R
from math import cosh, exp, fsum, isclose, sin, sinh, sqrt, pi
from random import Random


def require(condition, message):
    if not condition:
        raise AssertionError(message)


class Poly(dict):
    """Sparse polynomials with sorted variable tuples and rational coefficients."""

    @staticmethod
    def cast(value):
        if isinstance(value, Poly):
            return value
        return Poly({(): R(value)}) if value else Poly()

    def __add__(self, other):
        out = Poly(self)
        for k, v in Poly.cast(other).items():
            out[k] = out.get(k, 0) + v
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = Poly()
        for k, v in self.items():
            for l, w in Poly.cast(other).items():
                m = tuple(sorted(k + l))
                out[m] = out.get(m, 0) + v * w
                if not out[m]:
                    del out[m]
        return out

    __rmul__ = __mul__

    def diff(self, name):
        out = Poly()
        for key, value in self.items():
            if name in key:
                rem = list(key)
                rem.remove(name)
                out[tuple(rem)] = value * key.count(name)
        return out


def symbolic():
    y, z, v, u, w, a, b, k, l, m, n = (
        Poly({(name,): R(1)}) for name in "yzvuwabklmn")
    # Twice v times the incoming and outgoing coordinates.
    up, vp = v*y+z, v*y-z
    require(up*vp+v*v-1 == v*v*(1+y*y)-(1+z*z), "speed identity")
    require(up*up+v*v-1 != v*v*(1+y*y)-(1+z*z), "wrong branch")
    Y, Z = u*a+w*b, v*(u*a-w*b)
    # a=exp(vs), b=exp(-vs) here.
    def deriv(g):
        return v*(a*g.diff("a")-b*g.diff("b"))
    require(deriv(Y) == Z and deriv(Z) == v*v*Y, "flow")
    require(deriv(Z) != v*Y, "wrong speed power")
    require(Z*Z-v*v*Y*Y == -4*v*v*u*w*a*b, "energy invariant")
    # Composition of Weyl translations with frequencies (k,l) and (m,n).
    phase = k*l*R(1, 2)+m*(l+n*R(1, 2))-(k+m)*(l+n)*R(1, 2)
    require(2*phase == m*l-k*n, "Weyl phase")
    require(2*phase != k*n-m*l, "reversed commutator")
    print("PASS  exact polynomial identities and branch, power, sign controls")


def exact_stress():
    rng = Random(14694)
    for _ in range(512):
        # Rational hyperbola parametrization for cosh(q), sinh(q).
        u = R(rng.randint(-100, 100), 1000)
        c, y = (1+u*u)/(1-u*u), 2*u/(1-u*u)
        p, v = -y/c, R(1)
        require(c*c-y*y == 1 and v*v == p*p+1/(c*c), "stable energy")
        up = c*(1/v-p*p/v**3)/2
        uq = (c+y*p/v+p*y/(v**3*c*c))/2
        require(up == 1/(2*c) and uq == up/(c*c), "Jacobian")
        # Derivatives of y exp(-y^2-z^2) with the Gaussian divided out.
        z = c*p
        aq = c*(1-2*y*y)-2*y*z*p*y
        ap = -2*y*z*c
        require(uq*ap-up*aq == -(1-4*y*y)/2, "stable amplitude")
    def sat(x):
        return x/(1+x)
    for i in range(512):
        n = rng.choice((2, 3, 5, 16, 32, 97))
        xs = [R(rng.randrange(1001), 1000*10**(i % 6)) for _ in range(n)]
        cs = [R(rng.randint(20, 40), 80*n) for _ in xs]
        s = sum(xs)
        loss = sat(s)/4 + sum(c*sat(x) for c, x in zip(cs, xs))
        lin = sum((R(1, 4)+c)*x for c, x in zip(cs, xs))
        require(0 <= loss <= R(3, 4), "speed range")
        require(0 <= lin-loss <= s*s/2, "uniform quadratic error")
        require(loss >= min(s, 1)/8, "action tail")
    # Dropping the collective term invalidates the uniform tail estimate.
    require(R(1, 4*97)*sat(R(1)) < R(1, 8), "missing interaction")
    print("PASS  512 stable data and 512 action cubes, exact rational arithmetic")


def simpson(f, lo, hi, count):
    require(count > 0 and count % 2 == 0, "even panel count")
    step = (hi-lo)/count
    return step/3 * (f(lo)+f(hi)+fsum((4 if j % 2 else 2)*f(lo+j*step)
                                    for j in range(1, count)))


def scaled_integrand(q, x, t):
    # Independently differentiate in y,z where the Poisson tensor is cosh(q)^2.
    c, y = cosh(q), sinh(q)
    u = exp(-t)*x
    w = y-u
    v = 1/sqrt(c*c-(2*u-y)**2)
    z = v*(2*u-y)
    require(abs(z/c) <= 0.25, "truncated test rectangle inside initial box")
    ep, em = exp(v*t), exp(-v*t)
    Y, Z = u*ep+w*em, v*(u*ep-w*em)
    def d(dy, dz):
        dv = (z*dz/v-y*v*dy)/(c*c)
        du = (dy+dz/v-z*dv/(v*v))/2
        dw = dy-du
        plus, minus = (du+u*t*dv)*ep, (dw-w*t*dv)*em
        dY, dZ = plus+minus, v*(plus-minus)+dv*Z/v
        return (1-2*Y*Y)*dY-2*Y*Z*dZ
    bracket = c*c*(d(1, 0)*(-2*y*z)-d(0, 1)*(1-2*y*y))
    scaled = exp(-t-y*y-z*z-Y*Y-Z*Z)*bracket
    return scaled*scaled*2*c*v**3


def numerical():
    r = 0.25
    def fp2(x):
        return (1-4*x*x)**2*exp(-4*x*x)
    # Exact Gaussian moment over the full real line.
    moment = 3*sqrt(pi)/8
    D = simpson(fp2, -sinh(r), sinh(r), 128)*moment/(8*r*r)
    ratios = []
    for t in (10, 14, 18, 25):
        value = simpson(lambda q: simpson(
            lambda x: scaled_integrand(q, x, t), -5, 5, 320), -r, r, 80)/(4*r*r)
        ratios.append(value/D)
    require(all(isclose(x, 1, rel_tol=0.001) for x in ratios), "scaled quadrature")
    require(abs(ratios[-1]-1) < 2e-7, "large-time coefficient")
    require(abs(ratios[-1]*2-1) > 0.9, "wrong Jacobian factor")
    print("PASS  truncated scaled quadrature ratios at times 10, 14, 18, 25")
    print("      " + ", ".join(f"{x:.10f}" for x in ratios))
    rng = Random(5014694)
    for _ in range(2000):
        wedge = rng.uniform(-8, 8)
        h = 2**rng.uniform(-8, 0)
        error = abs(2*sin(h*wedge/2)/h-wedge)
        require(error <= h*h*abs(wedge)**3/24 + 3e-15, "Weyl commutator bound")
    print("PASS  2000 Weyl multiplier stress cases")


if __name__ == "__main__":
    symbolic()
    exact_stress()
    numerical()
