from fractions import Fraction as Fr
from math import floor


def pos(x):
    return x if x > 0 else Fr(0)


def binom2(x):
    return Fr(x) * (Fr(x) - 1) / 2


def row_params(k):
    q, rem = divmod(k - 1, 3)
    if rem == 0:
        return q, 1, q, 2 * q + 1, Fr(2 * q)
    if rem == 1:
        return q, 2, q + 1, 2 * q + 1, Fr(2 * q + 1) - Fr(1, 2 * q)
    return q, 3, q + 1, 2 * q + 2, Fr(2 * q) + Fr(3, 2) - Fr(1, 4 * q + 2)


class Level:

    def __init__(self, k, i, s=None, ell=None, beta=None, T=None, Lstar=None,
                 omega=Fr(0), rho_pert=None):
        if s is None:
            q, row, s, ell, beta = row_params(k)
            self.q, self.row = q, row
        else:
            self.q, self.row = None, None
        self.k, self.i, self.s, self.ell = k, i, s, ell
        self.beta0 = Fr(beta)
        self.omega = Fr(omega)
        self.d = Fr(beta) - s - self.omega
        self.beta = Fr(beta) - self.omega
        self.u = s - self.d
        self.n = ell + i
        self.w = self.d + i
        self.j = s - i
        if T is None:
            T = s + i - 3 + (1 if k == 10 else 0)
        self.T = T
        if Lstar is None and self.row is not None:
            Lstar = 2 * s - 1 if self.row == 1 else 2 * s - 3
        self.Lstar = Lstar
        self.g = 2 * i - self.u
        self.H = i + 1 - self.u
        pert = Fr(1, 100 * s ** 3) if rho_pert is None else rho_pert
        self.rho = self.B(i) / (self.n - 3) + pert
        self.J = self.j + self.rho
        self.Y = s - 1 + self.rho
        self.V = self.w - self.Y
        self.F = self.B(i) + self.g
        self._G = {}


    def B(self, v):
        v = Fr(v)
        return v * (self.d - 1) + binom2(v)

    def Delta(self, r):
        r = Fr(r)
        return r * (self.ell - self.d) - binom2(r + 1)

    def y(self, a):
        return self.J + min(a, self.i - 1)


    def G(self, a, b0):
        key = (a, b0)
        if key in self._G:
            return self._G[key]
        if a == 0:
            val = Fr(0)
        elif a == 1:
            val = None
        else:
            best = None
            for c in range(0, a - 1):
                if c == 1:
                    continue
                prev = self.G(c, b0)
                cand = prev + pos(self.y(a - 1) - c - b0)
                if best is None or cand > best:
                    best = cand
            val = best
        self._G[key] = val
        return val

    def P(self, a):
        return self.G(a, 2)

    def Nn(self, a):
        return self.G(a, 0)

    def S(self, a, t, Z):
        tot = self.P(a)
        for v in range(a, t):
            tot += pos(Z - v - 2)
        return tot

    def dat(self, a, t):
        return pos(min(self.rho, (self.w - t) / 2,
                       (self.g - min(t, self.i - 1) - pos(t - self.y(a))) / 2))


def floor100(x):
    return floor(100 * x)


def floor1000(x):
    return floor(1000 * x)
