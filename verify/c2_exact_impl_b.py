# Independent re-implementation B of the C2 mid-p exact CI,
# written blind and cross-checked against the main pipeline and implementation A.
try:
    from scipy.stats import nchypergeom_fisher
    from scipy.optimize import brentq
except Exception as e:
    print("SCIPY_MISSING:", repr(e)); raise SystemExit(2)

a = 41
b = 8467
c = 1
d = 3940
OR = a * d / (b * c * 1.0)
M = a + b + c + d
n = a + b
r = a + c
obs = a
target = 0.025

def f_mid_lower(odds):
    pmf = nchypergeom_fisher.pmf(obs, M, n, r, odds)
    sf = nchypergeom_fisher.sf(obs, M, n, r, odds)
    return sf + 0.5 * pmf - target

def f_mid_upper(odds):
    cdf = nchypergeom_fisher.cdf(obs - 1, M, n, r, odds)
    pmf = nchypergeom_fisher.pmf(obs, M, n, r, odds)
    return cdf + 0.5 * pmf - target

def f_fisher_lower(odds):
    return nchypergeom_fisher.sf(obs - 1, M, n, r, odds) - target

def f_fisher_upper(odds):
    return nchypergeom_fisher.cdf(obs, M, n, r, odds) - target

lower_mid = brentq(f_mid_lower, 1e-5, 1e6)
upper_mid = brentq(f_mid_upper, 1e-5, 1e6)
lower_f = brentq(f_fisher_lower, 1e-5, 1e6)
upper_f = brentq(f_fisher_upper, 1e-5, 1e6)

print(f"IMPL-B OR = {OR:.4f}")
print(f"IMPL-B mid-p exact 95% CI = [{lower_mid:.4f}, {upper_mid:.4f}]")
print(f"IMPL-B Fisher exact 95% CI = [{lower_f:.4f}, {upper_f:.4f}]")
