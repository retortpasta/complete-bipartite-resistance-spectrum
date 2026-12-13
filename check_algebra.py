"""Exact algebra and parameter regressions for the resistance-spectrum proof.

The polynomial identities below have individual degree at most three in
each independent variable. Equality on a four-point grid in each variable
suffices by repeated univariate interpolation. The parameter sweep is an
additional finite regression check, not the proof of the infinite range.
"""
from fractions import Fraction
from itertools import product


def check_twin_count():
    """Multiply the proposed lower bound minus C(m,2) by 2 beta."""
    for n, d, r in product(range(4), repeat=3):
        m = n + d
        alpha, beta = d - 1, d + 1
        curvature = 2*n - alpha*r
        scaled = 2*n*(beta*m - curvature) + r*alpha*(r + 1) - beta*m*(m - 1)
        expanded = ((d - 3)*n*n + beta*n - beta*d*alpha
                    + 2*alpha*n*r + alpha*r*(r + 1))
        assert scaled == expanded


def check_mixed_blocks():
    """Compare the local sums with the entries of the matrix equations."""
    for n, d, k, r, t, h in product(range(4), repeat=6):
        m = n + d
        a, b, c = 2*n, m + n - 1, 2*m
        alpha, beta = b - a, c - b
        eta = 2*m*n - b*k
        curvature = eta + alpha*r
        # F is the W-to-P short incidence matrix. In the WW block,
        # t counts common middle partners and h is the entry of F F^T.
        # In the WQ block the same identities specialize to h = 0.
        common = beta*t + alpha*h
        long_sum = c*k - (a*h + b*(r - h) + b*t + c*(k - r - t))
        middle_sum = b*k - (a*h + b*(r - h) + b*t + c*(k - r - t - 1))
        residual = common - (eta - 2*r)
        assert long_sum - curvature == residual
        assert middle_sum - curvature == residual - (beta*k - c)
        assert beta*(k - r) + alpha*r == (beta*k - eta) + (eta - 2*r)

        # For a P column of F, t now denotes its entry after applying A.
        assert a - alpha*(k - r - t) - curvature == alpha*t - eta - (alpha*k - a)
        assert alpha*(r + t) - curvature == alpha*t - eta

        def f(x):
            return beta*x*x - (beta*k - c)*x - beta*k + eta

        assert f(-1) == eta - b
        assert f(-2) == 2*((n - 1)*(m - 1 - k) + beta)


def check_parameters():
    """Test degree thresholds and trace bounds with exact fractions."""
    exceptions = set()
    count = 0
    for n in range(3, 151):
        for d in range(3, 2*n):
            m = n + d
            alpha, beta = d - 1, d + 1
            k, eta = divmod(2*m*n, m + n - 1)
            delta = k - Fraction(2*n, alpha)
            gamma = k - Fraction(2*m, beta)
            assert n + 1 <= k <= m - 2 and gamma > 0
            count += 1
            if d == 3:
                assert (k, eta, delta) == (n + 1, 2*n - 2, 1)
                assert (2*n - eta)//alpha == 1
                assert delta + Fraction(eta, alpha) == k - 1
                continue

            lower_delta = 3*n + 8 - d - Fraction(8*n, d - 1)
            lower_gamma = 3*n - d - Fraction(8*(n - 1), d + 1)
            assert lower_delta > 0 and lower_gamma > 0
            if d == 4:
                assert lower_delta == Fraction(n + 12, 3)
                assert lower_gamma == Fraction(7*n - 12, 5)
            if d == 2*n - 1:
                assert lower_delta == n + 9 - Fraction(4*n, n - 1)
                assert lower_gamma == n - 3 + Fraction(4, n)
            assert (k >= n + 2) == (n*(d - 3) >= 2*(d - 1))
            if k < n + 2:
                exceptions.add((n, d))
                assert eta + alpha > 2*n
                continue
            assert 4*delta - m >= lower_delta
            assert 4*gamma - m >= lower_gamma
            assert 16*delta*gamma > m*m
    assert exceptions == {(3, 4), (4, 4), (5, 4), (3, 5)}
    print(f"Checked {count:,} parameter pairs, including all four small exceptions.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_twin_count()
    check_mixed_blocks()
    check_parameters()
    print("Twin counts, block equations and trace estimates passed.")
