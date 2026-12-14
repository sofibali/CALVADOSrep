"""Statistics helpers shared by every panel in make_all_figures.py.

Conventions fixed by the campaign and not to be changed per-figure:

  * The unit of replication is the REPLICATE, never the frame. Frames inside
    one trajectory are correlated; pooling them inflates n and shrinks every
    interval. Each function here takes one value per replicate.
  * Intervals are mean +- t(0.975, df=n-1) * SEM. For the usual n=5 that is
    2.776 * SEM.
  * Permutation tests are EXACT when the number of splits is small enough and
    Monte Carlo otherwise. Blind enumeration is a trap here: C(50,25) is
    1.26e14 and has already hung this analysis once.
  * For 5 vs 5 the exact two-sided p has a floor of 2/252 = 0.0079365. A
    "p < 0.001" from a 5 v 5 permutation test is impossible; report the floor.
"""
import numpy as np
from math import comb
from scipy import stats as _st

MC_LIMIT = 200_000      # enumerate at or below this many splits, else sample
MC_DRAWS = 100_000
RNG = np.random.default_rng(20261213)


def ci(x, conf=0.95):
    """mean, sd, sem, lo, hi, n for one array of per-replicate values."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = x.size
    if n == 0:
        return dict(mean=np.nan, sd=np.nan, sem=np.nan, lo=np.nan, hi=np.nan, n=0, t=np.nan)
    m = x.mean()
    if n == 1:
        return dict(mean=m, sd=np.nan, sem=np.nan, lo=np.nan, hi=np.nan, n=1, t=np.nan)
    sd = x.std(ddof=1)
    sem = sd / np.sqrt(n)
    t = _st.t.ppf(0.5 + conf / 2.0, n - 1)
    return dict(mean=m, sd=sd, sem=sem, lo=m - t * sem, hi=m + t * sem, n=n, t=t)


def perm(a, b, n_mc=MC_DRAWS):
    """Two-sided permutation test on the difference of means.

    Returns (p, diff, mode, n_splits). mode is 'exact' or 'mc'.
    The exact p includes the observed split, so its floor is 2/C(n,na).
    """
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    b = np.asarray(b, float); b = b[np.isfinite(b)]
    na, nb = a.size, b.size
    if na == 0 or nb == 0:
        return np.nan, np.nan, 'none', 0
    pooled = np.concatenate([a, b])
    n = na + nb
    obs = a.mean() - b.mean()
    nsplit = comb(n, na)
    if nsplit <= MC_LIMIT:
        from itertools import combinations
        idx = np.arange(n)
        cnt = 0
        for sel in combinations(idx, na):
            m = np.zeros(n, bool); m[list(sel)] = True
            d = pooled[m].mean() - pooled[~m].mean()
            if abs(d) >= abs(obs) - 1e-12:
                cnt += 1
        return cnt / nsplit, obs, 'exact', nsplit
    cnt = 0
    for _ in range(n_mc):
        p = RNG.permutation(pooled)
        d = p[:na].mean() - p[na:].mean()
        if abs(d) >= abs(obs) - 1e-12:
            cnt += 1
    return (cnt + 1) / (n_mc + 1), obs, 'mc', nsplit


def perm_floor(na, nb):
    """Smallest two-sided p an exact permutation test on these n's can return.

    The enumeration assigns na of the n = na + nb values to group A, so the
    observed split is always one of the C(n, na) assignments. Its mirror -- the
    one that swaps the two groups -- is in the enumeration ONLY when na == nb;
    for unequal groups the mirror has a different group size and is never
    enumerated. So the floor is 2/C(n, na) for equal groups and 1/C(n, na)
    otherwise. Using 2/C(n, na) throughout overstates the floor for unequal
    designs and makes a legitimate p look impossible (10 vs 2 returns 1/66 =
    0.0152 against a claimed floor of 0.0303).
    """
    ns = comb(na + nb, na)
    if ns > MC_LIMIT:
        return 1.0 / (MC_DRAWS + 1)
    return (2.0 if na == nb else 1.0) / ns


def paired_perm(d, n_mc=MC_DRAWS):
    """Two-sided sign-flip test on paired differences. Returns (p, mean, mode)."""
    d = np.asarray(d, float); d = d[np.isfinite(d)]
    n = d.size
    if n == 0:
        return np.nan, np.nan, 'none'
    obs = d.mean()
    if 2 ** n <= MC_LIMIT:
        cnt = 0
        for k in range(2 ** n):
            s = np.array([1 if (k >> i) & 1 else -1 for i in range(n)], float)
            if abs((d * s).mean()) >= abs(obs) - 1e-12:
                cnt += 1
        return cnt / 2 ** n, obs, 'exact'
    cnt = 0
    for _ in range(n_mc):
        s = RNG.choice([-1.0, 1.0], n)
        if abs((d * s).mean()) >= abs(obs) - 1e-12:
            cnt += 1
    return (cnt + 1) / (n_mc + 1), obs, 'mc'


def fmt_p(p, na=None, nb=None):
    if not np.isfinite(p):
        return 'n/a'
    if na is not None and nb is not None:
        fl = perm_floor(na, nb)
        if p <= fl + 1e-12:
            return f'= {fl:.4f} (floor)'
    return f'= {p:.4g}'
