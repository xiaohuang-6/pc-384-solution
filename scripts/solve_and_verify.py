#!/usr/bin/env python3
"""Derive and independently certify the optimal PC-384 one-use probe.

Pure Python 3 standard library only.
Solves the exact single-use thermal-replacer vs. identity Helstrom optimization
for (eta0, eta1) = (0, 1), bath mean n_bar = 0.01 (q_j = 100 / 101^(j+1)),
equal priors, and expected signal photon budget E <= 1.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import json
import math
from pathlib import Path
import random


SIGNAL_CUTOFF = 8
COMPONENT_LIMIT = 10**12
RECORD_EXACT = Fraction(50, 10201)
RECORD_DISPLAY = 0.004901480247034605


def upper_float(value: Fraction) -> float:
    result = float(value)
    if Fraction(result) < value:
        result = math.nextafter(result, math.inf)
    return result


def solve_exact_kkt():
    """Solve the M=2 KKT system in 120-digit Decimal arithmetic.

    With q_j = 100 / 101^(j+1), the optimal signal marginal satisfies:
        lambda / (q_j p_j + lambda)^2 = (a + b j) / lambda   (active j = 0, 1, 2)
        1 / lambda                    <= (a + b j) / lambda  (inactive j >= 3)
    Setting u_j = sqrt(a + b j) = lambda / (q_j p_j + lambda) and t_j = 1/u_j - 1:
        sum_{j=0}^2 (1 - u_j) / q_j = 1,
        sum_{j=0}^2 (j - 1) t_j / q_j = 0  <=>  t_2 / q_2 = t_0 / q_0.
    Since q_2 = q_0 / 101^2 = q_0 / 10201, we get t_2 = t_0 / 10201, hence
        u_2 = 10201 * u_0 / (10200 * u_0 + 1),
        u_1 = sqrt((u_0^2 + u_2^2) / 2).
    """
    q = [Decimal(100) / (Decimal(101) ** (j + 1)) for j in range(SIGNAL_CUTOFF + 1)]

    def residual(u0: Decimal):
        u2 = Decimal(10201) * u0 / (Decimal(10200) * u0 + 1)
        u1 = ((u0 * u0 + u2 * u2) / 2).sqrt()
        e1 = (1 - u0) / q[0] + (1 - u1) / q[1] + (1 - u2) / q[2] - 1
        return e1, u1, u2

    lo, hi = Decimal("0.9"), Decimal("1.0")
    for _ in range(420):
        mid = (lo + hi) / 2
        if residual(mid)[0] > 0:
            lo = mid
        else:
            hi = mid

    u0 = (lo + hi) / 2
    e1, u1, u2 = residual(u0)
    t0, t1, t2 = 1 / u0 - 1, 1 / u1 - 1, 1 / u2 - 1
    a = u0 * u0
    b = u1 * u1 - u0 * u0
    lam = 1 / (t0 / q[0] + t1 / q[1] + t2 / q[2])
    probs = [lam * t0 / q[0], lam * t1 / q[1], lam * t2 / q[2]]
    p_star = (1 - lam) / 2

    # Certify KKT stationarity and strict dual feasibility for all j >= 3.
    assert abs(e1) < Decimal("1e-110"), f"KKT residual too large: {e1}"
    assert b > 0, f"Energy multiplier must be positive, got {b}"
    assert a + 3 * b > 1, f"Inactive constraint violated at j=3: {a + 3 * b}"
    for j in range(3):
        grad_times_lam = (lam / (q[j] * probs[j] + lam)) ** 2
        assert abs(grad_times_lam - (a + b * j)) < Decimal("1e-110")
    assert abs(sum(probs) - 1) < Decimal("1e-110")
    assert abs(sum(j * probs[j] for j in range(3)) - 1) < Decimal("1e-110")

    return q, a, b, lam, probs, p_star, e1


def best_rational_approx(x: Decimal, limit: int):
    """Best rational approximation p/q to x with 1 <= p, q <= limit via continued fractions."""
    cf = []
    rem = x
    for _ in range(80):
        ai = int(rem)
        cf.append(ai)
        rem -= ai
        if rem == 0:
            break
        rem = 1 / rem

    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    best = (1, 1)
    for ai in cf:
        p_next = ai * p_curr + p_prev
        q_next = ai * q_curr + q_prev
        if p_next > limit or q_next > limit:
            k_p = (limit - p_prev) // p_curr if p_curr else 0
            k_q = (limit - q_prev) // q_curr if q_curr else 0
            k = min(k_p, k_q)
            if k > 0:
                sp, sq = k * p_curr + p_prev, k * q_curr + q_prev
                if sp >= 1 and sq >= 1:
                    if abs(Decimal(sp) / Decimal(sq) - x) < abs(Decimal(best[0]) / Decimal(best[1]) - x):
                        best = (sp, sq)
            break
        best = (p_next, q_next)
        p_prev, p_curr = p_curr, p_next
        q_prev, q_curr = q_curr, q_next
    return best


def det3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def solve_hermitian(mat, rhs):
    n = len(rhs)
    aug = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(aug[i][k]))
        aug[k], aug[piv] = aug[piv], aug[k]
        pk = aug[k][k]
        for i in range(k + 1, n):
            fac = aug[i][k] / pk
            for j in range(k, n + 1):
                aug[i][j] -= fac * aug[k][j]
    sol = [0j] * n
    for i in range(n - 1, -1, -1):
        sol[i] = (aug[i][n] - sum(aug[i][j] * sol[j] for j in range(i + 1, n))) / aug[i][i]
    return sol


def main():
    getcontext().prec = 120
    repo_root = Path(__file__).resolve().parents[1]
    probe_path = repo_root / "submission" / "probe.json"
    verdict_path = repo_root / "check_output.txt"

    q, a, b, lam_star, probs, p_star, e1 = solve_exact_kkt()
    rho = (probs[0] / probs[1]).sqrt()
    A, B = best_rational_approx(rho, COMPONENT_LIMIT)

    # Verify submission/probe.json matches the derived optimal rational ray.
    raw = probe_path.read_bytes()
    assert len(raw) <= 16_384
    probe = json.loads(raw.decode("utf-8"))
    assert list(probe.keys()) == ["amplitudes"]
    rows = probe["amplitudes"]
    assert len(rows) == SIGNAL_CUTOFF + 1
    assert all(len(r) == 3 for r in rows)
    expected_rows = [
        [[A, 0], [0, 0], [0, 0]],
        [[0, 0], [B, 0], [0, 0]],
        [[0, 0], [0, 0], [A, 0]],
    ] + [[[0, 0], [0, 0], [0, 0]] for _ in range(6)]
    assert rows == expected_rows, "submission/probe.json does not match derived (A, B)"

    norm2 = 2 * A * A + B * B
    energy_num = 0 * A * A + 1 * B * B + 2 * A * A
    assert energy_num == norm2

    # Compute exact error of this rational probe to 120 digits.
    p_frac = [Fraction(A * A, norm2), Fraction(B * B, norm2), Fraction(A * A, norm2)]
    q_frac = [Fraction(100, 101 ** (j + 1)) for j in range(3)]
    d_frac = [q_frac[j] * p_frac[j] for j in range(3)]
    p_dec = [Decimal(x.numerator) / Decimal(x.denominator) for x in p_frac]
    d_dec = [Decimal(x.numerator) / Decimal(x.denominator) for x in d_frac]
    lo_d, hi_d = Decimal(0), Decimal(1)
    for _ in range(420):
        mid = (lo_d + hi_d) / 2
        if sum(p_dec[j] / (d_dec[j] + mid) for j in range(3)) > 1:
            lo_d = mid
        else:
            hi_d = mid
    p_probe = (1 - (lo_d + hi_d) / 2) / 2

    # Independent exact-rational 3x3 determinant check of check_output.txt interval.
    verdict = json.loads(verdict_path.read_text(encoding="utf-8").strip().splitlines()[-1])
    assert verdict["valid"] is True and verdict["improves_record"] is True
    lo_p, hi_p = (Fraction(s) for s in verdict["error_interval"])
    lam_lo, lam_hi = 1 - 2 * hi_p, 1 - 2 * lo_p

    def block_det(lam: Fraction) -> Fraction:
        vals = [A, B, A]
        mat = [[Fraction(vals[i] * vals[j], norm2) for j in range(3)] for i in range(3)]
        for i in range(3):
            mat[i][i] -= d_frac[i] + lam
        return det3(mat)

    assert block_det(Fraction(0)) > 0
    assert block_det(lam_lo) > 0
    assert block_det(lam_hi) < 0
    # Confirm 2x2 leading principal minor at lam=0 is negative (so eigenvalues have signature +, -, -).
    m01 = d_frac[0] * d_frac[1] - p_frac[0] * d_frac[1] - p_frac[1] * d_frac[0]
    assert m01 < 0

    # Check exact bisection upper_float for the true continuous optimum p_star itself.
    thresh = 1 - 2 * RECORD_EXACT
    lo_c, hi_c = thresh, Fraction(1)
    for _ in range(52):
        mid = (lo_c + hi_c) / 2
        if Decimal(mid.numerator) / Decimal(mid.denominator) < lam_star:
            lo_c = mid
        else:
            hi_c = mid
    opt_checker_obj = upper_float((1 - lo_c) / 2)
    assert opt_checker_obj == verdict["objective"]

    # Stress-test 500 random feasible non-orthogonal complex probes (d in {2,3,4,9}).
    rng = random.Random(20261225)
    qf = [float(x) for x in q]
    lam_f = float(lam_star)
    max_global = -1.0
    max_near = -1.0
    for trial in range(500):
        d_dim = rng.choice([2, 3, 4, 9])
        if trial < 250 or d_dim < 3:
            vs = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(d_dim)] for _ in range(9)]
            scale = [math.exp(-rng.uniform(0.3, 2.5) * j) for j in range(9)]
            vs = [[c * scale[j] for c in vs[j]] for j in range(9)]
            pops = [sum(abs(c) ** 2 for c in v) for v in vs]
            n2 = sum(pops)
            en = sum(j * pops[j] for j in range(9)) / n2
            if en > 1.0:
                vs[0][0] += math.sqrt((en - 1.0) * n2)
                pops = [sum(abs(c) ** 2 for c in v) for v in vs]
                n2 = sum(pops)
            vs = [[c / math.sqrt(n2) for c in v] for v in vs]
            group = "global"
        else:
            eps = 10.0 ** rng.uniform(-4, -1)
            vs = [[0j] * d_dim for _ in range(9)]
            vs[0][0] = math.sqrt(float(p_dec[0]))
            vs[1][1] = math.sqrt(float(p_dec[1]))
            vs[2][2] = math.sqrt(float(p_dec[2]))
            for j in range(9):
                for k in range(d_dim):
                    vs[j][k] += eps * complex(rng.gauss(0, 1), rng.gauss(0, 1))
            pops = [sum(abs(c) ** 2 for c in v) for v in vs]
            n2 = sum(pops)
            en = sum(j * pops[j] for j in range(9)) / n2
            if en > 1.0:
                extra = (en - 1.0) * n2
                sc = math.sqrt((pops[0] + extra) / pops[0])
                vs[0] = [c * sc for c in vs[0]]
                pops = [sum(abs(c) ** 2 for c in v) for v in vs]
                n2 = sum(pops)
            vs = [[c / math.sqrt(n2) for c in v] for v in vs]
            group = "near"
        red = [[sum(vs[j][r] * vs[j][c].conjugate() for j in range(9)) for c in range(d_dim)] for r in range(d_dim)]
        fval = 0.0
        for j in range(9):
            if sum(abs(c) ** 2 for c in vs[j]) == 0:
                continue
            mat = [[qf[j] * red[r][c] + (lam_f if r == c else 0.0) for c in range(d_dim)] for r in range(d_dim)]
            sol = solve_hermitian(mat, vs[j])
            fval += sum((vs[j][r].conjugate() * sol[r]).real for r in range(d_dim))
        if group == "global":
            max_global = max(max_global, fval)
        else:
            max_near = max(max_near, fval)
    assert max_global <= 1.0 + 1e-12 and max_near <= 1.0 + 1e-12

    rec_dec = Decimal(RECORD_EXACT.numerator) / Decimal(RECORD_EXACT.denominator)
    abs_gain = rec_dec - p_probe
    rel_gain = float(abs_gain / rec_dec) * 100.0

    print("=== PC-384 Exact KKT & Probe Certification ===")
    print(f"probe.json bytes      : {len(raw)}")
    print(f"A, B                  : {A}, {B}")
    print(f"norm2 (= energy_num)  : {norm2}")
    print(f"signal energy         : {Fraction(energy_num, norm2)}")
    print(f"KKT residual e1       : {e1:.3e}")
    print(f"a, b                  : {a:.24f}, {b:.24f}")
    print(f"a + 3b (j=3 dual)     : {a + 3 * b:.24f} (> 1 => all j>=3 inactive)")
    print(f"p0 = p2               : {probs[0]:.30f}")
    print(f"p1                    : {probs[1]:.30f}")
    print(f"lambda*               : {lam_star:.30f}")
    print(f"p* (global infimum)   : {p_star:.35f}")
    print(f"p_probe (exact ray)   : {p_probe:.35f}")
    print(f"p_probe - p*          : {p_probe - p_star:.6e}")
    print(f"record (50/10201)     : {rec_dec:.35f}")
    print(f"abs improvement       : {abs_gain:.30f}")
    print(f"rel improvement       : {rel_gain:.8f}%")
    print(f"checker objective     : {verdict['objective']!r} (record: {RECORD_DISPLAY!r})")
    print(f"opt p* checker obj    : {opt_checker_obj!r} (exact match: {opt_checker_obj == verdict['objective']})")
    print(f"3x3 det(M(0)) > 0     : {block_det(Fraction(0)) > 0}")
    print(f"3x3 det(M(lam_lo)) >0 : {block_det(lam_lo) > 0}")
    print(f"3x3 det(M(lam_hi)) <0 : {block_det(lam_hi) < 0}")
    print(f"2x2 minor m01 < 0     : {m01 < 0} (signature +, -, -)")
    print(f"500 random probes     : max_global={max_global:.12f}, max_near={max_near:.12f} (all <= 1)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
