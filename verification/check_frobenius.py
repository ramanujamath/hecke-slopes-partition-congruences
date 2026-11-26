"""Section 2 and Lemma 3.2: the Frobenius lemma, the extraction transfer, and
shifted extraction -- tested on random integral series.

  * Lemma 2.1: H(q)^{p^A} = H(q^{p^j})^{p^{A-j}} (mod p^{A-j+1}) for random
    H in 1 + qZ[[q]], all 1 <= j <= A <= 4, p in {2,3,5,7}, and also for the
    negative power H^{-p^A};
  * the modulus is sharp in general (some coefficient fails modulo p^{A-j+2});
  * Theorem 2.2 for random Q, H_l, signed b_l and every residue beta mod p^j;
  * Lemma 3.2: (q^nu Q(q^d)) | U_{p^j} = q^{rho_j} (S_{p^j,beta_j} Q)(q^d).
"""
import random
import sys

import hslib as H

R = H.Report("check_frobenius")
random.seed(2026)
L = 400


def rand_unit_series(L, amp=5):
    return [1] + [random.randint(-amp, amp) for _ in range(L - 1)]


R.section("Lemma 2.1")
ok = True
sharp_seen = 0
cases = 0
for p in (2, 3, 5, 7):
    for A in range(1, 5):
        if p ** A > 400:
            continue
        for trial in range(2):
            Hs = rand_unit_series(L)
            for sign in (1, -1):
                M = p ** (A + 2)
                lhs = H.pow_mod(Hs, sign * p ** A, M, L)
                for j in range(1, A + 1):
                    Hq = H.V(Hs, p ** j, L)
                    rhs = H.pow_mod(Hq, sign * p ** (A - j), M, L)
                    mod = p ** (A - j + 1)
                    ok &= all((x - y) % mod == 0 for x, y in zip(lhs, rhs))
                    if any((x - y) % (mod * p) for x, y in zip(lhs, rhs)):
                        sharp_seen += 1
                    cases += 1
R.check(ok, f"H(q)^(+-p^A) = H(q^(p^j))^(+-p^(A-j)) (mod p^(A-j+1)): {cases} cases, {L} coefficients each")
R.check(sharp_seen > 0.9 * cases, f"the modulus is attained (fails mod p^(A-j+2)) in {sharp_seen}/{cases} random cases")

R.section("Theorem 2.2 (extraction transfer)")
ok = True
cases = 0
for p in (2, 3, 5):
    for A in (2, 3):
        Q = [random.randint(-9, 9) for _ in range(L)]
        Hs = [rand_unit_series(L, 3) for _ in range(3)]
        bs = [random.choice([-2, -1, 1, 2, 3]) for _ in range(3)]
        M = p ** (A + 1)
        F = Q[:]
        for h_, b in zip(Hs, bs):
            F = H.mul_mod(F, H.pow_mod(h_, p ** A * b, M, L), M, L)
        for j in range(1, A + 1):
            Uj = [1] + [0] * (L - 1)
            for h_, b in zip(Hs, bs):
                Uj = H.mul_mod(Uj, H.pow_mod(h_, p ** (A - j) * b, M, L), M, L)
            mod = p ** (A - j + 1)
            for beta in range(p ** j):
                SF = H.extract(F, p ** j, beta)
                SQ = H.extract(Q, p ** j, beta)
                n = len(SF)
                rhs = H.mul_mod(Uj[:n], SQ, M, n)
                ok &= all((x - y) % mod == 0 for x, y in zip(SF, rhs))
                cases += 1
R.check(ok, f"S_(p^j,beta) F_A = U_(A-j) S_(p^j,beta) Q (mod p^(A-j+1)) in {cases} cases")

R.section("Lemma 3.2 (shifted extraction)")
ok = True
for p, d, nu in ((5, 1, 1), (7, 12, 5), (5, 12, 7), (11, 12, 13), (3, 4, 1), (7, 6, 1)):
    Q = [1] + [random.randint(-9, 9) for _ in range(299)]
    Hser = [0] * (nu + d * len(Q))
    for n, x in enumerate(Q):
        Hser[nu + d * n] = x
    for j in (1, 2):
        b = next(b for b in range(p ** j) if (d * b + nu) % p ** j == 0)
        rho = (d * b + nu) // p ** j
        lhs = H.U(Hser, p ** j)
        SQ = H.extract(Q, p ** j, b)
        rhs = [0] * len(lhs)
        for m, x in enumerate(SQ):
            if rho + d * m < len(rhs):
                rhs[rho + d * m] = x
        ok &= lhs == rhs
R.check(ok, "(q^nu Q(q^d)) | U_(p^j) = q^(rho_j) (S_(p^j,beta_j) Q)(q^d) for six (p,d,nu) and j = 1,2")

sys.exit(0 if R.done() else 1)
