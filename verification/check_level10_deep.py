"""Deep coefficient test of the level-10 example (about one minute).

Computes Q*(q) = f(q)^2 f(q^10)^3 theta_4(q) / (q, q^9; q^10)_inf modulo the
prime M = 2^31 - 1 up to q^(53^3), where theta_4 = sum_n (-1)^n q^(5n^2 - n) is
the Jacobi triple product (q^4,q^6;q^10)(q^10;q^10) -- the same series as in
Proposition 8.1 -- and T = q Q*.  It then tests, directly on coefficients,
which Lucas recurrence describes g at p = 53:

  * j = 2:  Re(g|U_53^2)(n) = T(53^2 n).  The correct data (chi(53) = -i)
    predict 53^2 Im a(n); the draft's data (chi(53) = +i) predict
    3 * 53^2 Im a(n).  Checked for 1 <= n <= 52.
  * j = 3:  T(53^3) = Re a(53^3).  Correct data: 0.  Draft: -4 * 53^3.
"""
import sys

import numpy as np

import hslib as H

R = H.Report("check_level10_deep")
M = 2 ** 31 - 1
L = 53 ** 3 + 2


def sparse_mul(x, terms):
    out = np.zeros_like(x)
    for e, c in terms.items():
        if e < len(x):
            out[e:] = (out[e:] + c * x[:len(x) - e]) % M
    return out


def euler(k):
    t = {}
    m = 0
    while True:
        added = False
        for g in ((m * (3 * m - 1) // 2, m * (3 * m + 1) // 2) if m else (0,)):
            if k * g < L:
                t[k * g] = t.get(k * g, 0) + (-1) ** m
                added = True
        if not added and m > 0:
            break
        m += 1
    return t


def theta(a):
    t = {}
    for n in range(-500, 501):
        e = 5 * n * n + (a - 5) * n
        if 0 <= e < L:
            t[e] = t.get(e, 0) + (-1) ** n
    return t


def div_1mq(x, m):
    n = len(x)
    rows = -(-n // m)
    y = np.zeros(rows * m, dtype=np.int64)
    y[:n] = x
    return (y.reshape(rows, m).cumsum(axis=0) % M).reshape(-1)[:n].copy()


x = np.zeros(L, dtype=np.int64)
x[0] = 1
for t in (euler(1), euler(1), euler(10), euler(10), euler(10), theta(4)):
    x = sparse_mul(x, t)
for m in range(1, L):
    if m % 10 in (1, 9):
        x = div_1mq(x, m)


def T(n):  # coefficient of q^n in q Q*, as a symmetric residue mod M
    v = int(x[n - 1])
    return v - M if v > M // 2 else v


small = H.product_series(lambda n: {1: 1, 2: 2, 3: 2, 4: 3, 5: 2, 6: 3, 7: 2, 8: 2, 9: 1, 0: 6}[n % 10], 200)
R.check(all(T(n + 1) == small[n] for n in range(199)), "the fast mod-M product agrees with the exact product for n < 200")
Im = lambda n: T(n) + T(2 * n)  # Im a(n) = T(n) + T(2n)  (from a(2) = -1 - i)
ok_correct = all((T(2809 * n) - 2809 * Im(n)) % M == 0 for n in range(1, 53))
ok_draft = all((T(2809 * n) - 3 * 2809 * Im(n)) % M == 0 for n in range(1, 53))
R.check(ok_correct, "T(53^2 n) = 53^2 Im a(n) for 1 <= n <= 52 (prediction with chi(53) = -i)")
R.check(not ok_draft, "AUDIT: the draft's prediction T(53^2 n) = 3 * 53^2 Im a(n) fails")
R.check(T(53 ** 3) == 0, f"T(53^3) = Re a(53^3) = 0 mod M (correct data); the draft predicts -4*53^3 = {-4 * 53 ** 3}")

sys.exit(0 if R.done() else 1)
