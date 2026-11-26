"""Section 6: Ramanujan's Delta at the small-slope primes 5 and 7.

  * v_5(tau(5)) = v_7(tau(7)) = 1 < 11/2;
  * Theorem 6.1: d_A(p^j n + p^j - 1) = 0 mod p^min(A-j+1, j) for p = 5, 7,
    several k, (B, C), A, j;
  * the renormalized descent d_A(p^j n + p^j - 1)/p^j = u_p^j d_{A-j}(n)
    mod p^min(A-2j+1, 9), u_p = tau(p)/p, and the exact valuation
    v_p(d_A(p^j - 1)) = j;
  * the examples c_{k,125,101}(25n+24) = 0 mod 25 and v_5(c_{k,625,601}(24)) = 2.
"""
import sys

import hslib as H

R = H.Report("check_delta")
tau = {5: 4830, 7: -16744}
R.check(H.vp(tau[5], 5) == 1 and H.vp(tau[7], 7) == 1, "v_5(tau(5)) = v_7(tau(7)) = 1 < 11/2")


def D_mod(k, B, C, A, p, M, L):
    e1 = H.euler_mod(1, L, M)
    ek = H.euler_mod(k, L, M)
    return H.mul_mod(H.pow_mod(e1, 24 - p ** A * C, M, L), H.pow_mod(ek, p ** A * B, M, L), M, L)


R.section("Theorem 6.1: congruences")
for p, Amax in ((5, 4), (7, 3)):
    ok = True
    cnt = 0
    for k in (2, 3, 4):
        for B, C in ((1, 1), (2, 1), (1, 2)):
            for A in range(1, Amax + 1):
                for j in range(1, A + 1):
                    if p ** j > 400:
                        continue
                    m = min(A - j + 1, j)
                    L = p ** j * 10 + p ** j
                    Dc = D_mod(k, B, C, A, p, p ** m, L)
                    ok &= all(x % p ** m == 0 for x in H.extract(Dc, p ** j, p ** j - 1))
                    cnt += 1
    R.check(ok, f"p = {p}: d_A(p^j n + p^j - 1) = 0 mod p^min(A-j+1, j) ({cnt} cases, n < 10)")

R.section("Theorem 6.1: renormalized descent and exact valuation")
for p, j, A in ((5, 1, 2), (5, 1, 3), (5, 1, 4), (5, 2, 4), (5, 2, 5), (7, 1, 2), (7, 1, 3), (7, 2, 4)):
    u = tau[p] // p
    prec = min(A - 2 * j + 1, 9)
    ok = True
    for k in (2, 3):
        N = 8
        L = p ** j * N + p ** j
        M = p ** (j + prec)
        top = D_mod(k, 1, 1, A, p, M, L)
        low = D_mod(k, 1, 1, A - j, p, p ** prec, N)
        ex = H.extract(top, p ** j, p ** j - 1)
        ok &= all(x % p ** j == 0 for x in ex)
        ok &= all((x // p ** j - u ** j * y) % p ** prec == 0 for x, y in zip(ex, low))
        ok &= H.vp(ex[0], p) == j
    R.check(ok, f"p = {p}, j = {j}, A = {A}: d_A(p^j n + p^j - 1)/p^j = u^j d_(A-j)(n) mod p^{prec}, v_p(d_A(p^j - 1)) = {j}")

R.section("Displayed examples")
ok = True
okv = True
for k in range(2, 12):
    L = 25 * 12
    c = D_mod(k, 1, 1, 3, 5, 25, L)  # f(q^k)^125 / f(q)^101
    ok &= all(x % 25 == 0 for x in H.extract(c, 25, 24))
    c4 = D_mod(k, 1, 1, 4, 5, 5 ** 4, 30)  # f(q^k)^625 / f(q)^601
    okv &= H.vp(c4[24], 5) == 2
R.check(ok, "c_(k,125,101)(25n + 24) = 0 mod 25 for 2 <= k <= 11, n < 12")
R.check(okv, "v_5(c_(k,625,601)(24)) = 2 for 2 <= k <= 11")

sys.exit(0 if R.done() else 1)
