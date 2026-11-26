"""Sections 7-8: the critical-slope example at p = 53 (level 10, weight 3).

The eigenform g is *reconstructed* from the product of Proposition 8.1:
T := q Q*(q) with Q* = f(q)^2 f(q^10)^4 (q^4,q^6;q^10)_inf / (q,q^9;q^10)_inf,
and, using a(2) = -1 - i, g = T + i (T + T|U_2).  We then check:

  * g is a normalized Hecke eigenform; in the embedding with a(2) = -1 - i its
    nebentypus has chi(3) = -i (all Hecke relations for pn < 1500), and the
    draft's pairing chi(3) = +i FAILS (audit finding);
  * a(2) = -1 - i, a(53) = 53(1 - i), Tr a(53) = 106, Tr a(106) = -212
    (the LMFDB data quoted in the paper), and the direct coefficient
    a(53^2) = -53^2 i, which equals a(53)^2 - chi(53) 53^2 only for
    chi(53) = -i (the draft's data would give -3*53^2 i);
  * a(p) = 0 for a good prime p < 1500 only at p = 79 (sporadic, not CM-like);
  * Proposition 8.1's bookkeeping: the exponent pattern e_n, Robins' two
    sums, the cusp orders 1/10, 1/5, 1/2, {1,2}, [SL2(Z):Gamma_1(10)] = 72 and
    the Sturm bound 18;
  * the arithmetic of the draft's recurrence (u, v) = (1-i, i) as printed in
    Proposition 7.3 (period 18 mod 53, zeros at j = 17 mod 18, R_17 = 53*765(1-i),
    z^3, z^6, z^9) -- correct as arithmetic, but it is not the recurrence of g;
  * the correct recurrence (u, v) = (1-i, -i): X^2 - (1-i)X - i = (X-1)(X+i),
    root ratio i of exact order 4, R_j = 1, 1-i, -i, 0 (period 4), R_j = 0
    exactly iff j = 3 mod 4 (Theorem 7.1 with L = 4), a(53^j) = 53^j R_j
    agrees with the directly computed a(53), a(53^2);
  * hence Re a(53^17) = 53^17 (valuation 17, not 18) and the draft's
    Theorem 8.3 example / Corollary 8.4 fail, while the corrected statements
    (j = 3 mod 4) hold;
  * Theorem 8.3's mechanism at the first level: p_A(53n + 52) = 0 mod 53 and
    S_{53,52} P_A = Q^{-53^{A-1}} S_{53,52} Q mod 53^A for A = 1, 2.
"""
import math
import sys
from fractions import Fraction

import hslib as H
from hslib import GI

R = H.Report("check_level10")
L = 3000
E = {1: 1, 2: 2, 3: 2, 4: 3, 5: 2, 6: 3, 7: 2, 8: 2, 9: 1, 0: 6}


def e_n(n):
    return E[n % 10]


R.section("The product Q* and the reconstructed eigenform")
pattern = []
for r in range(1, 11):
    e = 2 + (4 if r % 10 == 0 else 0) + (1 if r % 10 in (4, 6) else 0) - (1 if r % 10 in (1, 9) else 0)
    pattern.append(e)
R.check(pattern == [1, 2, 2, 3, 2, 3, 2, 2, 1, 6], "exponent pattern of Q* modulo 10 is (1,2,2,3,2,3,2,2,1,6)")
Q = H.product_series(e_n, L)
T = [0] + Q[:L - 1]
TU2 = H.U(T, 2)
I = [T[n] + (TU2[n] if n < len(TU2) else 0) for n in range(len(TU2))]
N = len(I)
g = [GI(T[n], I[n]) for n in range(N)]
R.check(g[1] == GI(1, 0) and g[2] == GI(-1, -1), "a(1) = 1, a(2) = -1 - i")


def chi10(n, c3):
    n %= 10
    return {1: GI(1), 3: c3, 9: c3 * c3, 7: c3 * c3 * c3}.get(n, GI(0))


def hecke_ok(g, c3):
    ok = True
    for p in [q for q in range(2, 400) if H.is_prime(q)]:
        ap = g[p]
        for n in range(1, (N - 1) // p + 1):
            lhs = g[p * n]
            if 10 % p == 0:
                rhs = ap * g[n]
            else:
                rhs = ap * g[n] - (chi10(p, c3) * (p * p) * g[n // p] if n % p == 0 else GI(0))
            if not (lhs == rhs):
                return False
    return ok


R.check(hecke_ok(g, GI(0, -1)), f"g is a normalized Hecke eigenform with chi(3) = -i (all relations a(pn), pn < {N})")
R.check(not hecke_ok(g, GI(0, 1)), "AUDIT: with the draft's chi(3) = +i the Hecke relations fail (e.g. a(9) != a(3)^2 - 9 chi(3))")
R.check(g[9] == g[3] * g[3] - GI(9) * GI(0, -1), f"a(3) = {g[3]}, a(9) = {g[9]} = a(3)^2 - 9 chi(3) forces chi(3) = -i")
a53 = g[53]
R.check(a53 == GI(53, -53), "a(53) = 53(1 - i)")
chi53 = chi10(53, GI(0, -1))
R.check(chi53 == GI(0, -1), "chi(53) = chi(3) = -i in this embedding (the draft states +i)")
R.check(2 * a53.a == 106 and 2 * g[106].a == -212, "Tr a(53) = 106, Tr a(106) = -212 (LMFDB trace data)")
zeros_ap = [p for p in range(3, N) if H.is_prime(p) and p != 5 and g[p] == GI(0)]
R.check(zeros_ap == [79], f"a(p) = 0 for good primes p < {N} only at {zeros_ap} (a CM form would vanish at half the primes)")
L2 = 5700
Q2 = H.product_series(e_n, L2)
T2 = [0] + Q2[:L2 - 1]
a2809 = GI(T2[2809], T2[2809] + T2[5618])
R.check(a2809 == GI(0, -2809), f"direct coefficient a(53^2) = {a2809} = -53^2 i")
R.check(a2809 == a53 * a53 - chi53 * GI(2809) and not (a2809 == a53 * a53 - GI(0, 1) * GI(2809)),
        "a(53^2) = a(53)^2 - chi(53) 53^2 holds with chi(53) = -i and fails with +i")
R.check(all(H.vp_gi_rational(GI(1, -1), 53) == 0 for _ in [0]) and GI(1, -1).norm() == 2,
        "1 - i is a unit at the primes above 53 (norm 2), so v(a(53)) = 1 and 2v = w - 1 = 2: critical")

R.section("Proposition 8.1: Robins' criterion and Sturm bound")
P2 = lambda x: x * x - x + Fraction(1, 6)
terms = [(1, 0, 1), (10, 0, 2), (10, 4, 1), (10, 1, -1)]  # (delta, g, r), eta_{delta,0} = eta(delta t)^2
s1 = sum(d * P2(Fraction(gg, d)) * r for d, gg, r in terms)
s2 = sum(Fraction(10, d) * P2(Fraction(0)) * r for d, gg, r in terms)
R.check(s1 == 2 and s2 == 2, "the two sums in Robins' criterion are both 2")


def frac(x):
    return x - math.floor(x)


orders = {}
for c in range(1, 41):
    eps = math.gcd(10, c)
    for a in range(1, 4 * c + 1):
        if math.gcd(a, c) != 1:
            continue
        v = Fraction(1, 12) + Fraction(eps * eps, 60) + Fraction(eps * eps, 20) * (
            P2(frac(Fraction(4 * a, eps))) - P2(frac(Fraction(a, eps))))
        orders.setdefault(eps, set()).add(v)
R.check(orders == {1: {Fraction(1, 10)}, 2: {Fraction(1, 5)}, 5: {Fraction(1, 2)}, 10: {Fraction(1), Fraction(2)}},
        f"cusp orders (per unit width) by eps = gcd(10,c): {dict((k, sorted(str(x) for x in v)) for k, v in orders.items())}")
idx = 10 * 10
for p in (2, 5):
    idx = idx * (p * p - 1) // (p * p)
R.check(idx == 72 and 3 * idx // 12 == 18, "[SL2(Z):Gamma_1(10)] = 72, Sturm bound 3*72/12 = 18")

R.section("Draft Proposition 7.3: arithmetic of the recurrence (u, v) = (1 - i, i)")
u, v = GI(1, -1), GI(0, 1)
Rs = [GI(1), u]
for j in range(1, 420):
    Rs.append(u * Rs[j] - v * Rs[j - 1])
zeros = [j for j in range(400) if Rs[j].divisible_by(53)]
R.check(all(j % 18 == 17 for j in zeros) and zeros[:3] == [17, 35, 53] and len(zeros) == len([j for j in range(400) if j % 18 == 17]),
        "R_j = 0 mod 53 exactly when j = 17 mod 18 (j < 400)")
R.check(all(((Rs[j + 18] + GI(0, 1) * Rs[j]).divisible_by(53)) for j in range(400)), "R_(j+18) = -i R_j mod 53")
R.check(Rs[17] == GI(40545, -40545) and 40545 == 53 * 765 and 765 % 53 != 0, "R_17 = 40545(1 - i) = 53*765(1 - i), v_53 = 1")
R.check(u * u - 2 * v == GI(0, -4) and GI(0, -4) == GI(-4) * v, "z + 1/z = (u^2 - 2v)/v = -4 exactly (z = lambda/mu)")
R.check((u * u - 4 * v) == GI(0, -6), "discriminant u^2 - 4v = -6i, nonzero mod 53 (distinct roots)")
R.check(sorted(x for x in range(53) if (x * x + 1) % 53 == 0) == [23, 30], "the square roots of -1 mod 53 are 23 and 30")


def zmul(a, b):  # elements x + y z of F_53[z]/(z^2 + 4z + 1)
    x1, y1 = a
    x2, y2 = b
    # z^2 = -4z - 1
    c0 = x1 * x2 - y1 * y2
    c1 = x1 * y2 + x2 * y1 - 4 * y1 * y2
    return (c0 % 53, c1 % 53)


def zpow(k):
    r = (1, 0)
    for _ in range(k):
        r = zmul(r, (0, 1))
    return r


R.check(zpow(3) == (4, 15) and zpow(6) == (3, 15) and zpow(9) == (52, 0) and zpow(18) == (1, 0),
        "z^3 = 4 + 15z, z^6 = 3 + 15z, z^9 = -1, z^18 = 1 in F_53[z]/(z^2+4z+1)")
R.check(all(zpow(d) != (1, 0) for d in (1, 2, 3, 6, 9)), "z has exact order 18")
irr = all((x * x + 4 * x + 1) % 53 for x in range(53))
R.check(irr, "z^2 + 4z + 1 is irreducible mod 53 (z lies in F_(53^2))")

R.section("The correct recurrence for g: (u, v) = (1 - i, -i)")
vc = GI(0, -1)
Rc = [GI(1), u]
for j in range(1, 60):
    Rc.append(u * Rc[j] - vc * Rc[j - 1])
R.check(Rc[:8] == [GI(1), GI(1, -1), GI(0, -1), GI(0), GI(1), GI(1, -1), GI(0, -1), GI(0)],
        "R_j = 1, 1 - i, -i, 0, 1, 1 - i, -i, 0, ... (exact period 4)")
R.check(all((Rc[j] == GI(0)) == (j % 4 == 3) for j in range(60)), "R_j = 0 exactly (in Z[i]) iff j = 3 mod 4")
R.check(GI(1) * GI(1) - u * GI(1) + vc == GI(0) and GI(0, -1) * GI(0, -1) - u * GI(0, -1) + vc == GI(0),
        "X^2 - (1-i)X - i = (X - 1)(X + i): roots 1 and -i, ratio i of order 4 (Theorem 7.1 with L = 4)")
R.check(u * u - vc * 2 == GI(0), "z + 1/z = (u^2 - 2v)/v = 0, i.e. z = +-i")
alpha, beta = GI(53, -53), GI(0, -53 * 53)
P = [GI(1), alpha]
for j in range(1, 20):
    P.append(alpha * P[j] - beta * P[j - 1])
R.check(all(P[j] == GI(53 ** j) * Rc[j] for j in range(20)), "a(53^j) = P_j = 53^j R_j for j < 20")
R.check(P[1] == a53 and P[2] == a2809, "P_1, P_2 agree with the directly computed a(53), a(53^2)")
ok = True
for n in range(1, (N - 1) // 53 + 1):
    rhs = GI(53) * (u * g[n] - GI(53) * vc * (g[n // 53] if n % 53 == 0 else GI(0)))
    ok &= g[53 * n] == rhs
R.check(ok, "g|U_53 = 53 (R_1 g - 53 v R_0 g|V_53) on all coefficients in range")
c17 = P[17].a
R.check(c17 == 53 ** 17 and H.vp(c17, 53) == 17,
        "AUDIT: Re a(53^17) = 53^17 (valuation 17); the draft's value 53^17*40545 (valuation 18) is wrong")
c4 = P[4].a
R.check(c4 == 53 ** 4 and P[3] == GI(0) and P[7] == GI(0),
        "a(53^3) = a(53^7) = 0 and a(53^4) = 53^4: exact enhancement at j = 3 mod 4")

R.section("Theorem 8.3 mechanism at the first level (j = 1)")
Ls = 53 * 20 + 53
ok = all(x % 53 == 0 for x in H.extract(Q[:Ls], 53, 52))
R.check(ok, "S_(53,52) Q = 0 mod 53 (gain e_1 = t = 1)")
for A in (1, 2):
    M = 53 ** A
    PA = H.pow_mod(Q[:Ls], 1 - 53 ** A, M, Ls)
    lhs = H.extract(PA, 53, 52)
    n = len(lhs)
    rhs = H.mul_mod(H.pow_mod(Q[:n], -(53 ** (A - 1)), M, n), [x % M for x in H.extract(Q[:Ls], 53, 52)], M, n)
    R.check(all((x - y) % M == 0 for x, y in zip(lhs, rhs)) and all(x % 53 == 0 for x in lhs),
            f"A = {A}: S_(53,52) P_A = Q^(-53^(A-1)) S_(53,52) Q mod 53^{A}, and p_A(53n + 52) = 0 mod 53")
R.check(all(e >= 1 for e in pattern), "all e_n >= 1, so P_A has nonnegative coefficients (periodic colours (53^A - 1) e_n)")

sys.exit(0 if R.done() else 1)
