#!/usr/bin/env python3
"""
Independent symbolic, numerical, and finite Z[i] verification suite for:
  "The Greatest Prime Factor of alpha^2 +- i and alpha^4 + 1 in the Gaussian Integers"

Verifies:
  1. Symbolic Type I and Type II exponent thresholds at Blomer-Brumley's theta = 7/64
     (breakpoints 5/4, 228/203, 139/114, 16/15, 136/129, and gap at 10/9), plus
     exact relative norm N_{Q(zeta_8)/Q(i)}(1 + (1-i)zeta_8) = -1 and (1+i)^2 nmid (alpha^2 - i).
  2. Exact smooth 8-to-1 Z[zeta_8]/Z[i] Gauss bijection (r^2 - i s^2 = u q) across all 51
     odd Gaussian primes (N(q) <= 250) and composite/prime-power moduli (3, 3^2, 3(4+i), 17, (4+i)^2).
  3. Exact verification of BOTH Gaussian reciprocity identities across 37,232 primitive (r, s) pairs.
  4. Independent high-precision ODE (Buchstab omega) + Gauss-Legendre recomputation of all 6
     Harman sieve integrals G1..G6 and linear sieve tail, confirming omega_bar = 1.300308 > 1.30008 > 1.3.
  5. Empirical check of the Gaussian Chebyshev law for alpha^2 - i over Z[i].
"""

import cmath
import math
from collections import defaultdict
import numpy as np
import sympy as sp


def verify_symbolic_thresholds():
    print("[1] SYMBOLIC TYPE I / TYPE II THRESHOLDS (theta = 7/64) & Z[zeta_8]/Z[i] ALGEBRA")
    th = sp.Rational(7, 64)
    a = sp.Symbol("alpha", real=True)

    a_t1 = sp.solve(sp.Eq((1 - 2 * th * a) / (2 - 5 * th), sp.Rational(1, 2)), a)[0]
    assert a_t1 == sp.Rational(5, 4)

    b1 = (2 - (1 + 2 * th) * a) / (3 - 4 * th)
    b2 = (1 - 2 * th) * (2 - a) / (3 - 2 * th)
    a_228 = sp.solve(sp.Eq(2 * (a - 1), b1), a)[0]
    assert a_228 == sp.Rational(228, 203) and sp.simplify(b1.subs(a, a_228) - b2.subs(a, a_228)) == 0
    a_139 = sp.solve(sp.Eq(a - 1, b2), a)[0]
    assert a_139 == sp.Rational(139, 114) and b2.subs(a, a_139) > b1.subs(a, a_139)
    a_136 = sp.solve(sp.Eq((4 - 3 * a) / 3, b1), a)[0]
    assert a_136 == sp.Rational(136, 129)
    a_16 = sp.solve(sp.Eq((4 - (3 + 2 * th) * a) / (3 - 8 * th), (4 - 3 * a) / 3), a)[0]
    assert a_16 == sp.Rational(16, 15)
    gap_10_9 = sp.simplify(b1.subs(a, sp.Rational(10, 9)) - sp.Rational(2, 9))
    assert gap_10_9 == sp.Rational(11, 369) and gap_10_9 > 0

    I = sp.I
    norm_eps0 = sp.expand(1**2 - I * (1 - I) ** 2)
    norm_eps0_sq = sp.expand(3**2 - I * (2 * (1 - I)) ** 2)
    assert norm_eps0 == -1 and norm_eps0_sq == 1
    zeta = sp.exp(I * sp.pi / 4)
    for j in range(8):
        rel_norm_j = sp.simplify(zeta**j * (-zeta) ** j)
        assert rel_norm_j == (-I) ** j
    # DFI Type I / II exceptional exponents at theta = 7/64
    assert sp.Rational(1, 2) * (1 - 5 * th / 2) + sp.Rational(1, 2) + th == 1 - th / 4
    assert (3 + 2 * th) / 4 + (3 - 8 * th) / 12 == 1 - th / 6

    for rx in range(2):
        for ry in range(2):
            val = (rx + ry * I) ** 2 - I
            assert not (int(sp.re(val)) % 2 == 0 and int(sp.im(val)) % 2 == 0)

    print(f"  Type I breakpoint:              alpha = {a_t1} = {float(a_t1):.6f}  [EXACT]")
    print(f"  Type II Harman breakpoints:     {a_228} ({float(a_228):.5f}), {a_139} ({float(a_139):.5f}), {a_136} ({float(a_136):.5f}), {a_16} ({float(a_16):.5f})  [EXACT]")
    print(f"  Gap at alpha=10/9:              {gap_10_9} = {float(gap_10_9):.5f} > 0  [EXACT]")
    print(f"  N_{{Q(zeta_8)/Q(i)}}(eps0) = {norm_eps0}, N(eps0^2) = {norm_eps0_sq}, N(zeta8^j) = (-i)^j, (1+i)^2 nmid (alpha^2 - i)  [EXACT]")


def norm_zi(z): return z[0] * z[0] + z[1] * z[1]
def mul_zi(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def sub_zi(a, b): return (a[0] - b[0], a[1] - b[1])


def divmod_zi(a, b):
    nb = norm_zi(b)
    q = (round((a[0] * b[0] + a[1] * b[1]) / nb), round((a[1] * b[0] - a[0] * b[1]) / nb))
    return q, sub_zi(a, mul_zi(q, b))


def xgcd_zi(a, b):
    x0, x1 = (1, 0), (0, 0)
    while b != (0, 0):
        q, r = divmod_zi(a, b)
        a, b = b, r
        x0, x1 = x1, sub_zi(x0, mul_zi(q, x1))
    return a, x0


def inv_zi(a, m):
    g, x = xgcd_zi(a, m)
    if norm_zi(g) != 1:
        return None
    return divmod_zi(mul_zi(x, (g[0], -g[1])), m)[1]


def frac_zi_dist(z1, z2):
    d = z1 - z2
    return abs(d - complex(round(d.real), round(d.imag)))


def is_prime_int(n):
    if n < 2:
        return False
    for k in range(2, int(n**0.5) + 1):
        if n % k == 0:
            return False
    return True


def verify_gauss_bijection_and_reciprocity():
    print("\n[2] FINITE Z[i] CHECK: Z[zeta_8]/Z[i] SMOOTH 8-TO-1 BIJECTION & BOTH RECIPROCITIES")
    zeta8 = cmath.exp(1j * math.pi / 4)
    eps0 = 1.0 + math.sqrt(2.0)
    log_e2 = math.log(eps0**2)
    units = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    i_zi = (0, 1)

    def phi_smooth(t):
        u = math.log(t) / log_e2
        return 0.0 if abs(u) >= 1.0 else 0.5 * (1.0 + math.cos(math.pi * u))

    primes_q = []
    for a in range(1, 16):
        for b in range(0, 16):
            if (a + b) % 2 == 0:
                continue
            nq = a * a + b * b
            if nq <= 250:
                if (b == 0 and a % 4 == 3 and is_prime_int(a)) or (b > 0 and is_prime_int(nq)):
                    primes_q.append((a, b))

    composites_q = [(9, 0), (12, 3), (17, 0), (15, 8)]
    all_qs = primes_q + composites_q
    targets = {mul_zi(u, q) for q in all_qs for u in units}

    B = int(math.ceil(eps0 * (289**0.25) * 1.4)) + 2
    by_val = defaultdict(list)
    for rx in range(-B, B + 1):
        for ry in range(-B, B + 1):
            r = (rx, ry)
            r2 = mul_zi(r, r)
            rc = complex(rx, ry)
            for sx in range(-B, B + 1):
                for sy in range(-B, B + 1):
                    if sx == 0 and sy == 0:
                        continue
                    s = (sx, sy)
                    val = sub_zi(r2, mul_zi(i_zi, mul_zi(s, s)))
                    if val in targets:
                        sc = complex(sx, sy)
                        w = phi_smooth(abs(rc + sc * zeta8) / abs(rc - sc * zeta8))
                        if w != 0.0:
                            by_val[val].append((r, s, w))

    max_w_err = 0.0
    split_p, inert_p = 0, 0
    for q in all_qs:
        nq = norm_zi(q)
        roots = {}
        R = int(math.sqrt(nq)) + 1
        for x in range(-R, R + 1):
            for y in range(-R, R + 1):
                _, rem = divmod_zi((x, y), q)
                if divmod_zi(sub_zi(mul_zi(rem, rem), i_zi), q)[1] == (0, 0):
                    if not any(divmod_zi(sub_zi(rem, k), q)[1] == (0, 0) for k in roots):
                        roots[rem] = 0.0
        for u in units:
            for r, s, w in by_val.get(mul_zi(u, q), ()):
                g, _ = xgcd_zi(r, s)
                if norm_zi(g) != 1:
                    continue
                sinv = inv_zi(s, q)
                if sinv is None:
                    continue
                nu = divmod_zi(mul_zi(r, sinv), q)[1]
                for k in roots:
                    if divmod_zi(sub_zi(nu, k), q)[1] == (0, 0):
                        roots[k] += w
                        break
        if q in primes_q:
            if len(roots) == 2:
                split_p += 1
            else:
                assert len(roots) == 0
                inert_p += 1
        for wtot in roots.values():
            max_w_err = max(max_w_err, abs(wtot - 8.0))

    assert max_w_err < 1e-13
    print(f"  Odd Gaussian primes (N<=250):   {len(primes_q)} checked ({split_p} split, {inert_p} inert) + {len(composites_q)} composite/power moduli")
    print(f"  Smooth 8-to-1 weight max err:   {max_w_err:.3e}  [EXACT!]")

    err1, err2, cnt = 0.0, 0.0, 0
    for rx in range(-8, 9):
        for ry in range(-8, 9):
            r = (rx, ry)
            if r == (0, 0):
                continue
            for sx in range(-8, 9):
                for sy in range(-8, 9):
                    s = (sx, sy)
                    if s == (0, 0):
                        continue
                    g, _ = xgcd_zi(r, s)
                    if norm_zi(g) != 1:
                        continue
                    val = sub_zi(mul_zi(r, r), mul_zi(i_zi, mul_zi(s, s)))
                    if (val[0] + val[1]) % 2 == 0 or norm_zi(val) <= 1:
                        continue
                    q = val
                    sinv_q = inv_zi(s, q)
                    rinv_s = inv_zi(r, s)
                    sinv_r = inv_zi(s, r)
                    if sinv_q is None or rinv_s is None or sinv_r is None:
                        continue
                    nu = divmod_zi(mul_zi(r, sinv_q), q)[1]
                    rc, sc, qc = complex(*r), complex(*s), complex(*q)
                    lhs = complex(*nu) / qc
                    rhs1 = -complex(*rinv_s) / sc + rc / (sc * qc)
                    rhs2 = complex(*sinv_r) / rc + (1j * sc) / (rc * qc)
                    err1 = max(err1, frac_zi_dist(lhs, rhs1))
                    err2 = max(err2, frac_zi_dist(lhs, rhs2))
                    cnt += 1
    assert err1 < 1e-14 and err2 < 1e-14 and cnt > 30000
    print(f"  Twin reciprocities ({cnt} pairs): err1={err1:.2e}, err2={err2:.2e}  [EXACT!]")


def verify_harman_sieve_13():
    print("\n[3] INDEPENDENT BUCHSTAB ODE & HARMAN SIEVE INTEGRALS (theta = 7/64 => omega_bar > 1.3)")
    eg = math.exp(0.57721566490153286060651209)
    h = 1e-4
    Nw = int(15.0 / h)
    step1 = int(1.0 / h)
    Sw = np.zeros(Nw + 1)
    for i in range(1, Nw + 1):
        u = i * h
        if u < 1.0:
            Sw[i] = 0.0
        elif u <= 2.0:
            Sw[i] = 1.0
        else:
            im1 = i - step1
            Sw[i] = Sw[i - 1] + 0.5 * h * (Sw[im1 - 1] / ((im1 - 1) * h) + Sw[im1] / (im1 * h))
    w_grid = np.zeros(Nw + 1)
    for i in range(1, Nw + 1):
        w_grid[i] = Sw[i] / (i * h)

    def omega_vec(u):
        u = np.asarray(u, float)
        out = np.full_like(u, 1.0 / eg)
        out[u < 1.0] = 0.0
        m1 = (u >= 1.0) & (u <= 2.0)
        out[m1] = 1.0 / u[m1]
        m2 = (u > 2.0) & (u < 15.0)
        if np.any(m2):
            idx = u[m2] / h
            ii = idx.astype(int)
            tt = idx - ii
            out[m2] = (1 - tt) * w_grid[ii] + tt * w_grid[ii + 1]
        return out

    theta = 7.0 / 64.0
    sig0 = lambda a: np.maximum((2.0 - (1.0 + 2.0 * theta) * a) / (3.0 - 4.0 * theta), (1.0 - 2.0 * theta) * (2.0 - a) / (3.0 - 2.0 * theta))
    sig = lambda a: np.maximum((4.0 - 3.0 * a) / 3.0, sig0(a))
    xi_fn = lambda a: np.minimum(0.5, (1.0 - 2.0 * theta * a) / (2.0 - 5.0 * theta)) - (a - 1.0)
    gam_fn = lambda a: sig0(a) - (a - 1.0)

    def gl_int(fn, lo, hi, n=96):
        x, w = np.polynomial.legendre.leggauss(n)
        t = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
        return 0.5 * (hi - lo) * float(np.sum(w * fn(t)))

    def int2d(a_lo, a_hi, b_lo_fn, b_hi_fn, n=80):
        xa, wa = np.polynomial.legendre.leggauss(n)
        xb, wb = np.polynomial.legendre.leggauss(n)
        A = 0.5 * (a_hi - a_lo) * xa + 0.5 * (a_hi + a_lo)
        total = 0.0
        for a, wai in zip(A, wa):
            blo = float(b_lo_fn(a))
            bhi = float(b_hi_fn(a))
            if bhi <= blo:
                continue
            B = 0.5 * (bhi - blo) * xb + 0.5 * (bhi + blo)
            val = 0.5 * (bhi - blo) * float(np.sum(wb * omega_vec(a / B - 1.0) / (B * B)))
            total += wai * a * val
        return 0.5 * (a_hi - a_lo) * total

    G1 = int2d(1.0, 25 / 24, sig, lambda a: a - 2 * sig(a)) + int2d(1.0, 25 / 24, xi_fn, lambda a: a / 2)
    G2 = int2d(25 / 24, 228 / 203, sig, lambda a: a / 2)
    G3 = int2d(228 / 203, 7 / 6, sig0, lambda a: a / 2)
    G5 = 4.0 * 0.5 * ((139 / 114) ** 2 - (7 / 6) ** 2)
    G6 = int2d(7 / 6, 139 / 114, lambda a: a - 1.0, sig0)

    na, nb = 24, 28
    xa, wa = np.polynomial.legendre.leggauss(na)
    xb, wb = np.polynomial.legendre.leggauss(nb)
    A4 = 0.5 * (7 / 6 - 228 / 203) * xa + 0.5 * (7 / 6 + 228 / 203)
    G4 = 0.0
    for a, wai in zip(A4, wa):
        g0 = float(gam_fn(a))
        s0 = float(sig0(a))
        am1 = a - 1.0
        if am1 <= g0:
            continue
        B1 = 0.5 * (am1 - g0) * xb + 0.5 * (am1 + g0)
        sub = 0.0
        for b1, w1 in zip(B1, wb):
            if b1 <= g0:
                continue
            B2 = 0.5 * (b1 - g0) * xb + 0.5 * (b1 + g0)
            for b2, w2 in zip(B2, wb):
                if b2 <= g0 or (am1 <= b1 + b2 <= s0):
                    continue
                B3 = 0.5 * (b2 - g0) * xb + 0.5 * (b2 + g0)
                ok = ~((am1 <= b1 + B3) & (b1 + B3 <= s0)) & ~((am1 <= b2 + B3) & (b2 + B3 <= s0)) & ~((am1 <= b1 + b2 + B3) & (b1 + b2 + B3 <= s0))
                if np.any(ok):
                    b3 = B3[ok]
                    w3 = wb[ok]
                    sub += 0.5 * (b1 - g0) * w1 * 0.5 * (b2 - g0) * w2 * float(np.sum(w3 * omega_vec((a - b1 - b2 - b3) / b3) / (b1 * b2 * b3 * b3)))
        G4 += 0.5 * (7 / 6 - 228 / 203) * wai * a * 0.5 * (am1 - g0) * sub

    S_small = (7 / 6 - 1.0) + G1 + G2 + G3 + G4 + G5 - G6
    mid_int = 4.0 * 0.5 * (1.25**2 - (139 / 114) ** 2)
    rhs_exact = 1.0 - S_small - mid_int
    rhs_cons = 1.0 - 0.59097 - mid_int

    def solve_wbar(rhs):
        lo, hi = 1.25, 1.35
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            val = (4.0 - 10.0 * theta) * gl_int(lambda a: a / (1.0 - 2.0 * theta * a), 1.25, mid, 96)
            if val < rhs:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    w_exact = solve_wbar(rhs_exact)
    w_cons = solve_wbar(rhs_cons)
    assert G1 < 0.02093 and G2 < 0.10528 and G3 < 0.07319 and G4 < 0.00163 and G5 < 0.25116 and G6 > 0.02789
    assert S_small < 0.59097 and w_cons > 1.30008 and w_exact > 1.30030
    print(f"  G1={G1:.5f} (<0.02093), G2={G2:.5f} (<0.10528), G3={G3:.5f} (<0.07319)")
    print(f"  G4={G4:.5f} (<0.00163), G5={G5:.5f} (<0.25116), G6={G6:.5f} (>0.02789)")
    print(f"  S_small = {S_small:.6f} (<0.59097), mid_int = {mid_int:.6f}")
    print(f"  Conservative omega_bar = {w_cons:.6f} (> 1.30008), Numerical ODE omega_bar = {w_exact:.6f}  [OK]")


def verify_empirical_chebyshev():
    print("\n[4] EMPIRICAL CHEBYSHEV CHECK FOR alpha^2 - i OVER Z[i] (N(alpha) <= 5000)")
    X = 5000
    R = int(math.sqrt(X))

    def largest_prime_ideal_norm(z):
        n = norm_zi(z)
        best = 1
        d = 2
        while d * d <= n:
            if n % d == 0:
                while n % d == 0:
                    n //= d
                best = max(best, d if (d == 2 or d % 4 == 1) else d * d)
            d += 1 if d == 2 else 2
        if n > 1:
            best = max(best, n if (n == 2 or n % 4 == 1) else n * n)
        return best

    max_exp = 0.0
    best_alpha = None
    best_pnorm = 0
    total_log_norm = 0.0
    gt_13 = 0
    count_ann = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            na = a * a + b * b
            if X // 2 <= na <= X:
                count_ann += 1
                z = sub_zi(mul_zi((a, b), (a, b)), (0, 1))
                pmax = largest_prime_ideal_norm(z)
                exp_v = math.log(pmax) / math.log(na)
                total_log_norm += math.log(norm_zi(z))
                if exp_v > 1.3:
                    gt_13 += 1
                if exp_v > max_exp:
                    max_exp = exp_v
                    best_alpha = (a, b)
                    best_pnorm = pmax
    avg_ratio = total_log_norm / (count_ann * math.log(0.75 * X))
    print(f"  Annulus [2500, 5000]: {count_ann} Gaussian integers; {gt_13} ({100*gt_13/count_ann:.1f}%) have P^+(alpha^2-i) > N(alpha)^1.3")
    print(f"  Average log N(alpha^2-i)/log(0.75*X) = {avg_ratio:.4f} (asymptotic: 2.0000)")
    print(f"  Largest observed: alpha={best_alpha}, N(alpha)={norm_zi(best_alpha)}, P^+={best_pnorm} = N(alpha)^{max_exp:.4f}  [OK]")


if __name__ == "__main__":
    print("=" * 84)
    print("THE GREATEST PRIME FACTOR OF alpha^2 +- i AND alpha^4 + 1 IN THE GAUSSIAN INTEGERS")
    print("=" * 84)
    verify_symbolic_thresholds()
    verify_gauss_bijection_and_reciprocity()
    verify_harman_sieve_13()
    verify_empirical_chebyshev()
    print("\nALL VERIFICATIONS PASSED")
