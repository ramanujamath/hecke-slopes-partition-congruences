"""Sections 3-4 and Theorem 7.1: the U_p recurrence and the slope regimes.

  * Theorem 3.1: closed formula for P_j against the recurrence (random alpha,
    beta), and the identity G|U_p^j = P_j G - beta P_{j-1} G|V_p on actual
    eigenforms: Delta (p = 5, 7), the weight-2 form eta(t)^2 eta(11t)^2
    (p = 2, 3), eta(6t)^4 (p = 5, 11);
  * Theorem 4.1: the guaranteed exponents e_j bound v_p of both coefficients
    of the recurrence, for all t in {0..7, inf}, s in {1..12}, chi(p) = +-1,
    p in {2,3,5}, j <= 24;
  * Theorems 4.3, 4.4, 4.5 (small, critical, large slope), algebraically for
    all parameters in the same range;
  * real-form instances: Delta at 5 and 7 (small slope: v(tau(p^j)) = j and
    p^{-j} Delta|U_p^j = u^j Delta mod p^9); the level-11 form at p = 2 (large
    slope, kappa = 1); eta(6t)^4 at p = 5 (a(p) = 0);
  * Theorem 7.1 (finite critical cycle) for normalized polynomials whose root
    ratio is a root of unity of order 2, 3, 4, 6.
"""
import cmath
import math
import random
import sys
from math import comb

import hslib as H

R = H.Report("check_local_dynamics")
random.seed(11)


def P_seq(alpha, beta, J):
    P = [1, alpha]
    for j in range(1, J):
        P.append(alpha * P[j] - beta * P[j - 1])
    return P  # P[0..J]


R.section("Theorem 3.1 (closed formula)")
ok = True
for _ in range(50):
    a, b = random.randint(-50, 50), random.randint(-50, 50)
    P = P_seq(a, b, 30)
    for j in range(31):
        closed = sum((-1) ** r * comb(j - r, r) * b ** r * a ** (j - 2 * r) for r in range(j // 2 + 1))
        ok &= closed == P[j]
R.check(ok, "P_j = sum_r (-1)^r C(j-r,r) beta^r alpha^(j-2r) for 50 random (alpha, beta), j <= 30")


def check_two_state(name, c, p, w, chi_p, J):
    """c: coefficients of a normalized eigenform G (c[0] = 0)."""
    alpha = c[p]
    beta = chi_p * p ** (w - 1)
    P = P_seq(alpha, beta, J)
    ok = True
    for j in range(1, J + 1):
        lhs = H.U(c, p ** j)
        n = len(lhs)
        VG = H.V(c, p, n)
        rhs = [P[j] * c[m] - beta * P[j - 1] * VG[m] for m in range(n)]
        ok &= lhs == rhs and n >= 5
    R.check(ok, f"{name}, p = {p}: G|U_p^j = P_j G - beta P_(j-1) G|V_p for j <= {J}")
    return P


R.section("Exact coefficients of the test forms")
L = 3500
delta = [0] + H.product_series(lambda n: 24, L - 1)
R.check(delta[2] == -24 and delta[5] == 4830 and delta[7] == -16744, "tau(2) = -24, tau(5) = 4830, tau(7) = -16744")
f11 = [0] + H.product_series(H.eta_quotient_exps({1: 2, 11: 2}), L - 1)  # eta^2(t) eta^2(11t) = q prod
R.check(f11[2] == -2 and f11[3] == -1 and f11[5] == 1, "level-11 form: a(2) = -2, a(3) = -1, a(5) = 1")
e4 = [0] * L
base = H.product_series(lambda n: 4, L // 6 + 2)
for n, x in enumerate(base):
    if 1 + 6 * n < L:
        e4[1 + 6 * n] = x
R.check(e4[5] == 0 and e4[11] == 0 and e4[7] != 0, "eta(6t)^4: a(5) = a(11) = 0, a(7) != 0")

R.section("Theorem 3.1 on eigenforms")
check_two_state("Delta", delta, 5, 12, 1, 3)
check_two_state("Delta", delta, 7, 12, 1, 2)
check_two_state("eta(t)^2 eta(11t)^2", f11, 2, 2, 1, 6)
check_two_state("eta(t)^2 eta(11t)^2", f11, 3, 2, 1, 4)
check_two_state("eta(6t)^4", e4, 5, 2, 1, 3)
check_two_state("eta(6t)^4", e4, 11, 2, 1, 2)

R.section("Theorems 4.1, 4.3, 4.4, 4.5 (all parameters in range)")
ok41 = ok43 = ok44 = ok45 = True
ncase = 0
for p in (2, 3, 5):
    for s in range(1, 13):
        for t in list(range(0, 8)) + [math.inf]:
            for chi in (1, -1):
                u = random.choice([x for x in range(1, 40) if x % p])
                alpha = 0 if t == math.inf else p ** t * u
                beta = chi * p ** s
                J = 24
                P = P_seq(alpha, beta, J)
                mu = min(2 * t, s)
                nu0 = min(t, s)
                for j in range(0, J + 1):
                    h = j // 2
                    e = h * mu + (nu0 if j % 2 else 0)
                    c1 = H.vp(P[j], p)
                    c2 = H.vp(beta * P[j - 1], p) if j >= 1 else math.inf
                    ok41 &= min(c1, c2) >= e
                ncase += 1
                if 0 < t < s / 2:
                    m = p ** (s - 2 * t)
                    for j in range(J + 1):
                        ok43 &= (P[j] // p ** (j * t) - u ** j) % m == 0 and P[j] % p ** (j * t) == 0
                        if j >= 1:
                            ok43 &= (beta * P[j - 1]) % (p ** (j * t) * m) == 0
                        ok43 &= H.vp(P[j], p) == j * t
                if t != math.inf and 2 * t == s and t >= 1:
                    v = chi
                    Rr = P_seq(u, v, J)
                    for j in range(J + 1):
                        ok44 &= P[j] == p ** (j * t) * Rr[j]
                        if j >= 1:
                            # p^{-jt} beta P_{j-1} = p^t v R_{j-1}
                            ok44 &= beta * P[j - 1] == p ** (j * t) * p ** t * v * Rr[j - 1]
                if 2 * t > s:
                    kappa = min(2 * t - s, t)
                    for hh in range(1, J // 2 + 1):
                        m = p ** kappa if kappa != math.inf else 0
                        x = P[2 * hh]
                        y = beta * P[2 * hh - 1]
                        if kappa == math.inf:
                            ok45 &= x == (-chi) ** hh * p ** (hh * s) and y == 0
                        else:
                            ok45 &= x % p ** (hh * s) == 0 and (x // p ** (hh * s) - (-chi) ** hh) % m == 0
                            ok45 &= y % (p ** (hh * s) * m) == 0
R.check(ok41, f"Theorem 4.1: v_p of both recurrence coefficients >= e_j ({ncase} parameter sets, j <= 24)")
R.check(ok43, "Theorem 4.3 (small slope): p^(-jt) P_j = u^j and p^(-jt) beta P_(j-1) = 0 mod p^(s-2t); v_p(P_j) = jt")
R.check(ok44, "Theorem 4.4 (critical slope): P_j = p^(jt) R_j and the second coefficient is p^t v R_(j-1)")
R.check(ok45, "Theorem 4.5 (large slope): p^(-hs) P_2h = (-chi(p))^h and second coefficient = 0 mod p^kappa")

R.section("Real-form instances")
for p in (5, 7):
    u = delta[p] // p
    P = P_seq(delta[p], p ** 11, 8)
    R.check(all(H.vp(P[j], p) == j for j in range(9)), f"Delta, p = {p}: v_p(tau(p^j)) = j for j <= 8")
    ok = True
    for j in (1, 2, 3):
        lhs = H.U(delta, p ** j)
        if len(lhs) < 4:
            continue
        M = p ** 9
        ok &= all((x // p ** j - u ** j * y) % M == 0 and x % p ** j == 0 for x, y in zip(lhs, delta))
    R.check(ok, f"Delta, p = {p}: p^(-j) Delta|U_p^j = u^j Delta (mod p^9), u = tau(p)/p = {u}, j <= {3 if p == 5 else 2}")
# level 11 at p = 2: large slope (t = 1 > s/2 = 1/2), kappa = 1
M = 2 ** 14
Lb = 2 ** 8 * 40
g11 = [0] + H.mul_mod(H.euler_mod(1, Lb, M), H.euler_mod(1, Lb, M), M, Lb - 1)
g11b = H.mul_mod(H.euler_mod(11, Lb, M), H.euler_mod(11, Lb, M), M, Lb - 1)
g11 = [0] + H.mul_mod(g11[1:], g11b, M, Lb - 1)
ok = True
for hh in range(1, 5):
    x = H.U(g11, 2 ** (2 * hh))
    ok &= all(c % 2 ** hh == 0 for c in x)
    ok &= all(((c // 2 ** hh) - (-1) ** hh * y) % 2 == 0 for c, y in zip(x, g11))
R.check(ok, "level-11 form at p = 2 (large slope): 2^(-h) G|U_2^(2h) = (-1)^h G (mod 2) for h <= 4")
ok = all(c == 0 for c in H.U(e4, 5)[:1]) and H.U(H.U(e4, 5), 5) == [-(5) * x for x in e4[:len(H.U(H.U(e4, 5), 5))]]
R.check(ok, "eta(6t)^4 at p = 5 (a(5) = 0): G|U_5^2 = -5 G exactly")

R.section("Theorem 7.1 (finite critical cycle)")
ok = True
for (u, v, Lord) in ((0, 1, 2), (1, 1, 3), (0, -1, 2), (2, 2, 4), (3, 3, 6), (-1, 1, 3)):
    lam, mu_ = [(u + s_ * cmath.sqrt(u * u - 4 * v)) / 2 for s_ in (1, -1)]
    z = lam / mu_
    order = next(k for k in range(1, 13) if abs(z ** k - 1) < 1e-9)
    ok &= order == Lord
    Rr = P_seq(u, v, 40)
    for hh in range(1, 40 // Lord):
        ok &= Rr[Lord * hh - 1] == 0
        ok &= abs(Rr[Lord * hh] - mu_ ** (Lord * hh)) < 1e-6
        # G|U^(Lh-1) coefficient of G|V is -p^t v R_(Lh-2) (after scaling) = mu^(Lh)
        ok &= abs(-v * Rr[Lord * hh - 2] - mu_ ** (Lord * hh)) < 1e-6
R.check(ok, "R_(Lh-1) = 0, R_(Lh) = mu^(Lh), and -v R_(Lh-2) = mu^(Lh) for root-of-unity ratios of order 2, 3, 4, 6")

sys.exit(0 if R.done() else 1)
