"""Shared helpers for the verification scripts (Python standard library + numpy).

* Report                 -- pass/fail bookkeeping
* exact q-series         -- products prod (1-q^n)^{e_n} computed exactly from the
                            exponent sequence (logarithmic-derivative recurrence)
* modular q-series       -- truncated arithmetic modulo M (numpy int64 when safe,
                            Python integers otherwise)
* operators              -- U_p, V_p, extraction S_{M,b}
* p-adic valuations      -- of integers, Gaussian integers and series
* Gaussian integers      -- small exact class
"""
from __future__ import annotations

import math
import sys

import numpy as np


class Report:
    def __init__(self, name):
        self.name = name
        self.npass = 0
        self.nfail = 0

    def check(self, cond, msg):
        if cond:
            self.npass += 1
            print(f"  [ok]   {msg}")
        else:
            self.nfail += 1
            print(f"  [FAIL] {msg}")
        return bool(cond)

    def info(self, msg):
        print(f"  [info] {msg}")

    def section(self, msg):
        print(f"\n== {msg}")

    def done(self):
        print(f"\n-- {self.name}: {self.npass} passed, {self.nfail} failed")
        return self.nfail == 0


# ----------------------------------------------------------------- arithmetic

def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def vp(n, p):
    """p-adic valuation of an integer (inf for 0)."""
    if n == 0:
        return math.inf
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_series(coeffs, p):
    return min((vp(int(c), p) for c in coeffs), default=math.inf)


def kronecker_m4(n):
    """(-4/n)."""
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1


# ----------------------------------------------------------------- exact series

def product_series(exps, L):
    """Exact coefficients c(0..L-1) of prod_{n>=1} (1 - q^n)^{exps(n)}.

    exps: function n -> integer exponent.  Uses n c(n) = -sum_{k=1}^n s(k) c(n-k)
    with s(k) = sum_{m | k} m * exps(m)."""
    s = [0] * L
    for m in range(1, L):
        e = exps(m)
        if e:
            for k in range(m, L, m):
                s[k] += m * e
    c = [0] * L
    c[0] = 1
    for n in range(1, L):
        acc = 0
        for k in range(1, n + 1):
            if s[k]:
                acc += s[k] * c[n - k]
        assert acc % n == 0
        c[n] = -acc // n
    return c


def eta_quotient_exps(spec):
    """spec: dict {delta: r_delta} for prod f(q^delta)^{r_delta}; returns exps(n)."""
    def exps(n):
        return sum(r for d, r in spec.items() if n % d == 0)
    return exps


# ----------------------------------------------------------------- modular series

def _mul_mod(a, b, M, L):
    if M < 2 ** 31 and L * (M - 1) ** 2 < 2 ** 63:
        A = np.asarray(a, dtype=np.int64) % M
        B = np.asarray(b, dtype=np.int64) % M
        return (np.convolve(A, B)[:L] % M).astype(np.int64)
    # Python integers
    a = [int(x) % M for x in a[:L]]
    b = [int(x) % M for x in b[:L]]
    out = [0] * L
    for i, x in enumerate(a):
        if x:
            lim = L - i
            for j in range(min(lim, len(b))):
                if b[j]:
                    out[i + j] += x * b[j]
    return [x % M for x in out]


def mul_mod(a, b, M, L):
    return list(int(x) for x in _mul_mod(a, b, M, L))


def inv_mod(a, M, L):
    """inverse of a series with constant term 1 modulo M (truncated to L terms)."""
    a = [int(x) % M for x in a[:L]]
    assert a[0] % M == 1 % M
    out = [0] * L
    out[0] = 1
    # out = 1/a via recurrence (a[0] = 1)
    for n in range(1, L):
        acc = 0
        for k in range(1, min(n, len(a) - 1) + 1):
            if a[k]:
                acc += a[k] * out[n - k]
        out[n] = (-acc) % M
    return out


def pow_mod(a, e, M, L):
    """a^e modulo M, e may be negative (then a must have constant term 1)."""
    if e < 0:
        a = inv_mod(a, M, L)
        e = -e
    res = [1] + [0] * (L - 1)
    base = [int(x) % M for x in a[:L]] + [0] * max(0, L - len(a))
    while e:
        if e & 1:
            res = mul_mod(res, base, M, L)
        e >>= 1
        if e:
            base = mul_mod(base, base, M, L)
    return res


def euler_mod(k, L, M):
    """f(q^k) = prod (1 - q^{kn}) modulo M, via Euler's pentagonal theorem."""
    out = [0] * L
    m = 0
    while True:
        done = True
        for g in (m * (3 * m - 1) // 2, m * (3 * m + 1) // 2) if m else (0,):
            idx = k * g
            if idx < L:
                out[idx] = (out[idx] + (-1) ** m) % M
                done = False
        if done and m > 0:
            break
        m += 1
    return out


# ----------------------------------------------------------------- operators

def extract(c, Mod, b):
    """S_{Mod,b}: coefficients c(Mod n + b)."""
    return [c[Mod * n + b] for n in range((len(c) - 1 - b) // Mod + 1)] if len(c) > b else []


def U(c, p):
    return [c[p * n] for n in range((len(c) - 1) // p + 1)]


def V(c, p, L=None):
    L = L if L is not None else len(c) * p
    out = [0] * L
    for n, x in enumerate(c):
        if p * n < L:
            out[p * n] = x
    return out


# ----------------------------------------------------------------- Gaussian integers

class GI:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = a
        self.b = b

    def __add__(self, o):
        o = _gi(o)
        return GI(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = _gi(o)
        return GI(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return _gi(o) - self

    def __neg__(self):
        return GI(-self.a, -self.b)

    def __mul__(self, o):
        o = _gi(o)
        return GI(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def conj(self):
        return GI(self.a, -self.b)

    def __eq__(self, o):
        o = _gi(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def norm(self):
        return self.a * self.a + self.b * self.b

    def mod(self, m):
        return GI(self.a % m, self.b % m)

    def divisible_by(self, m):
        return self.a % m == 0 and self.b % m == 0

    def __repr__(self):
        return f"({self.a}{'+' if self.b >= 0 else '-'}{abs(self.b)}i)"


def _gi(x):
    return x if isinstance(x, GI) else GI(x, 0)


def vp_gi_rational(z, p):
    """largest e with p^e | z in Z[i] (rational prime p)."""
    if z.a == 0 and z.b == 0:
        return math.inf
    return min(vp(z.a, p), vp(z.b, p))
