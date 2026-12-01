"""High-precision checks for simultaneous periodic restart of a Brownian team."""

import mpmath as mp


def survival(t, n):
    """No-reset probability that all n particles have missed, in x0^2/(4D) units."""
    return mp.erf(1 / mp.sqrt(t)) ** n if t else mp.mpf(1)


def jfun(z):
    return mp.sqrt(mp.pi) * mp.erf(mp.sqrt(z)) / (2 * mp.sqrt(z)) if z else mp.mpf(1)


def inv_hazard(t, n):
    z = 1 / t
    return 2 * t * mp.exp(z) * jfun(z) / n


def inv_hazard_slope(z, n):
    return (2 * (mp.mpf("1.5") - z) * mp.exp(z) * jfun(z) - 1) / n


def unreset_mean(n):
    # The inverse of the first team hitting time is the maximum of n
    # Gamma(1/2,1) variables. Integrate its density weighted by 1/z.
    if n <= 2:
        return mp.inf
    def integrand(y):
        if y == 0:
            return 4 / mp.pi if n == 3 else 0
        return mp.exp(-y*y) * mp.erf(y) ** (n-1) / y**2
    peak = mp.sqrt(mp.log(n))
    return 2 * n / mp.sqrt(mp.pi) * mp.quad(integrand, [0, 1, peak, peak+2, mp.inf])


def attempt_mean(t, n):
    # Direct renewal quadrature, independent of the inverse-Gamma mean.
    split = sorted({mp.mpf(0), t, *(x for x in (1/mp.log(n+1), mp.mpf(1)) if x < t)})
    return mp.quad(lambda u: survival(u, n), split)


def tail_scaled(t, n, slope=False):
    """Return integral_t^infty S_N(u) [or S_N(u)L'(u)] du divided by S_N(t)."""
    alpha = mp.mpf(n) / 2 - 1
    z = 1 / t
    denom = jfun(z)
    def integrand(w):
        v = z * w ** (1 / alpha)
        ratio = (jfun(v) / denom) ** n
        return ratio * inv_hazard_slope(v, n) if slope else ratio
    return t / alpha * mp.quad(integrand, [0, 1])


def optimal_period(n, mu):
    zmode = mp.findroot(lambda z: inv_hazard_slope(z, 1), (1, mp.mpf("1.5")))
    lo = 1 / zmode
    hi = max(mp.mpf(4), n * mu) if mp.isfinite(mu) else mp.mpf(4)
    def balance(t):
        s = survival(t, n)
        ell = inv_hazard(t, n)
        if n <= 2:
            return ell * (1-s) - attempt_mean(t, n)
        return ell - mu + s * (tail_scaled(t, n) - ell)
    while balance(hi) <= 0:
        hi *= 2
    t = (lo + hi) / 2
    for _ in range(90):
        f = balance(t)
        if abs(f) < mp.mpf("1e-32"):
            return t
        if f > 0:
            hi = t
        else:
            lo = t
        step = f / (inv_hazard_slope(1/t, n) * (1-survival(t, n)))
        proposal = t - step
        t = proposal if lo < proposal < hi else (lo + hi) / 2
    raise ArithmeticError("optimal-period solver did not converge")


def main():
    mp.mp.dps = 48
    print("Units: x0^2/(4D).  Gain is a fraction of the unreset team mean.")
    print(" N      unreset mean        optimal t           gain       gain / asymptotic")
    offsets, gain_ratios = [], []
    for n in (1, 2, 3, 5, 10, 20, 50, 100, 300, 1000):
        mu = unreset_mean(n)
        t = optimal_period(n, mu)
        ell = inv_hazard(t, n)
        direct = attempt_mean(t, n) / (1-survival(t, n))
        assert mp.almosteq(ell, direct, rel_eps=mp.mpf("2e-30"))
        if not mp.isfinite(mu):
            if n == 1:
                assert abs(t/4 - mp.mpf(".458")) < mp.mpf(".001")
                assert abs(direct/4 - mp.mpf("1.336")) < mp.mpf(".002")
            print(f"{n:4d}           infinite    {mp.nstr(t, 10):>12}              -                  -")
            continue
        s = survival(t, n)
        gain = s * tail_scaled(t, n, slope=True) / mu
        second_method = s * (tail_scaled(t, n)-ell) / mu
        assert gain > 0 and abs(gain/second_method - 1) < mp.mpf("1e-28")
        if n <= 20:
            # Independent direct subtraction is still resolved at 48 digits.
            assert abs((mu-direct)/(mu*gain) - 1) < mp.mpf("1e-22")
        if n == 100:
            # At this population ordinary 48-digit subtraction loses the gain.
            # Recompute by direct subtraction at substantially higher precision.
            with mp.workdps(105):
                high_mu = unreset_mean(n)
                high_mean = attempt_mean(t, n) / (1-survival(t, n))
                assert abs((high_mu-high_mean)/(high_mu*gain)-1) < mp.mpf("1e-27")
        t0 = n*mu/2
        approx = mp.mpf(2)/n * (4/(mp.pi*t0)) ** (mp.mpf(n)/2)
        offsets.append(t-t0)
        gain_ratios.append(gain/approx)
        print(f"{n:4d}   {mp.nstr(mu, 10):>14}    {mp.nstr(t, 10):>12}   "
              f"{mp.nstr(gain, 6):>13}   {mp.nstr(gain/approx, 8):>16}")
    assert abs(offsets[-1]+mp.mpf(2)/3) < mp.mpf(".005")
    assert abs(gain_ratios[-1]-1) < mp.mpf(".04")
    correction = mp.mpf(n)/(n-2) * mp.exp(n/(15*t0**2))
    assert abs(gain_ratios[-1]/correction - 1) < mp.mpf(".00012")
    print("All checks passed.")


if __name__ == "__main__":
    main()
