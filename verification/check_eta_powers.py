"""Section 5: the exceptional eta powers (infinite slope).

  * Table 2: nu = dr/24, w = r/2, and the nebentypus chi = (-4/.) for odd w;
  * Proposition 5.1: G_{r,d} | T_p = 0, i.e. a(pn) = -chi(p) p^{w-1} a(n/p)
    for all n in range, for every admissible prime p < 60 (and the
    annihilation fails at a non-admissible prime, showing the classes matter);
  * Theorem 5.2 for every row, several k, B, C, A and all 1 <= j <= A within
    range, including the three displayed examples (moduli 7^4, 5^6, 11^12);
  * Theorem 5.3 (valuation descent) and the exact valuation
    v_p(c_A(Gamma_h)) = h(w-1), for h = 1, 2.
"""
import math
import sys

import hslib as H

R = H.Report("check_eta_powers")

ROWS = {4: (6, "2mod3"), 6: (4, "3mod4"), 8: (3, "2mod3"), 10: (12, "3mod4"),
        14: (12, "2mod3"), 26: (12, "11mod12")}


def admissible(r, p):
    cls = ROWS[r][1]
    if p < 5 or not H.is_prime(p):
        return False
    return {"2mod3": p % 3 == 2, "3mod4": p % 4 == 3, "11mod12": p % 12 == 11}[cls]


def chi(r, n):
    # nebentypus of eta(d t)^r: ((-1)^w d^r / n) = (-4/n) for odd w, trivial for even w
    return H.kronecker_m4(n) if (r // 2) % 2 else 1


R.section("Table 2 and Proposition 5.1")
for r, (d, cls) in ROWS.items():
    nu = d * r // 24
    w = r // 2
    R.check(d * r % 24 == 0, f"r = {r}: d = {d}, nu = dr/24 = {nu}, w = {w}")
    L = 4000
    base = H.product_series(lambda n, r=r: r, (L - nu) // d + 2)
    a = [0] * L
    for n, x in enumerate(base):
        if nu + d * n < L:
            a[nu + d * n] = x
    ps = [p for p in range(5, 60) if admissible(r, p)]
    ok = True
    for p in ps:
        lam = -chi(r, p) * p ** (w - 1)
        for n in range(1, (L - 1) // p + 1):
            ok &= a[p * n] == lam * (a[n // p] if n % p == 0 else 0)
    R.check(ok, f"r = {r}: G|T_p = 0 for admissible p in {ps} (coefficients < {L})")
    bad = [p for p in range(5, 40) if H.is_prime(p) and not admissible(r, p)]
    fails = 0
    for p in bad:
        lam = -chi(r, p) * p ** (w - 1)
        if any(a[p * n] != lam * (a[n // p] if n % p == 0 else 0) for n in range(1, (L - 1) // p + 1)):
            fails += 1
    R.check(fails == len(bad), f"r = {r}: annihilation fails at every non-admissible prime 5 <= p < 40 ({bad})")


def F_mod(r, k, B, C, A, p, M, L):
    e1 = H.euler_mod(1, L, M)
    ek = H.euler_mod(k, L, M)
    x = H.pow_mod(e1, r - p ** A * C, M, L)
    y = H.pow_mod(ek, p ** A * B, M, L)
    return H.mul_mod(x, y, M, L)


R.section("Theorem 5.2 (universal congruences)")
plan = [(4, 5, 3), (4, 11, 2), (6, 7, 3), (6, 11, 2), (8, 5, 4), (10, 7, 4), (14, 5, 6), (26, 11, 1)]
for r, p, Amax in plan:
    d = ROWS[r][0]
    nu = d * r // 24
    w = r // 2
    ok = True
    cnt = 0
    for k in (2, 3, 5):
        for (B, C) in ((1, 1), (2, 1), (1, 3)):
            for A in range(1, Amax + 1):
                for j in range(1, A + 1):
                    m = min(A - j + 1, (w - 1) * math.ceil(j / 2))
                    if p ** j > 400:
                        continue
                    beta = next(b for b in range(p ** j) if (d * b + nu) % p ** j == 0)
                    N = 12
                    L = p ** j * N + beta + 1
                    Mmod = p ** m
                    Fc = F_mod(r, k, B, C, A, p, Mmod, L)
                    ok &= all(x % Mmod == 0 for x in H.extract(Fc, p ** j, beta))
                    cnt += 1
    R.check(ok, f"r = {r}, p = {p}: c_A(p^j n + beta_j) = 0 mod p^min(A-j+1,(w-1)ceil(j/2)) ({cnt} cases: k in 2,3,5; (B,C); A <= {Amax}; n < 12)")

R.section("The displayed examples")
for (r, p, beta, label) in ((10, 7, 6, "c_(k,2401,2391)(7n+6) = 0 mod 7^4"),
                            (14, 5, 4, "c_(k,15625,15611)(5n+4) = 0 mod 5^6"),
                            (26, 11, 9, "c_(k,11^12,11^12-26)(11n+9) = 0 mod 11^12")):
    w = r // 2
    A = w - 1
    ok = True
    sharp = False
    for k in (2, 3, 4, 7):
        L = p * 25 + beta + 1
        M = p ** (w - 1) * p
        Fc = F_mod(r, k, 1, 1, A, p, M, L)
        ex = H.extract(Fc, p, beta)
        ok &= all(x % p ** (w - 1) == 0 for x in ex)
        sharp |= any(x % M for x in ex)
    R.check(ok, f"{label} for k = 2,3,4,7 and n < 25")
    R.check(sharp, f"  ... and the exponent w-1 = {w - 1} is attained (not all terms divisible by p^{w})")

R.section("Theorem 5.3 (valuation descent)")
tests = [(4, 5, 1, 2), (4, 5, 1, 3), (6, 7, 1, 3), (6, 7, 1, 4), (8, 5, 1, 4), (10, 7, 1, 5), (4, 5, 2, 5), (6, 7, 1, 5)]
for r, p, h, A in tests:
    d = ROWS[r][0]
    w = r // 2
    if not admissible(r, p) or A - h * (w + 1) + 2 <= 0:
        continue
    prec = A - h * (w + 1) + 2
    Gam = r * (p ** (2 * h) - 1) // 24
    u = -chi(r, p)
    for k in (2, 3):
        N = 6
        L = p ** (2 * h) * N + Gam + 1
        M = p ** (h * (w - 1) + prec)
        top = F_mod(r, k, 1, 1, A, p, M, L)
        low = F_mod(r, k, 1, 1, A - 2 * h, p, p ** prec, N + 1)
        ex = H.extract(top, p ** (2 * h), Gam)
        ok = all(x % p ** (h * (w - 1)) == 0 for x in ex)
        ok &= all((x // p ** (h * (w - 1)) - u ** h * y) % p ** prec == 0 for x, y in zip(ex, low))
        ok &= H.vp(ex[0] % M, p) == h * (w - 1)
        R.check(ok, f"r = {r}, p = {p}, h = {h}, A = {A}, k = {k}: c_A(p^2h n + {Gam}) / p^{h * (w - 1)} = ({u})^{h} c_(A-2h)(n) mod p^{prec}; v_p(c_A({Gam})) = {h * (w - 1)}")

sys.exit(0 if R.done() else 1)
