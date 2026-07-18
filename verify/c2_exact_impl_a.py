# Independent re-implementation A of the C2 mid-p exact CI,
# written blind and cross-checked against the main pipeline and implementation B.
# 2x2: a=41 b=8467 c=1 d=3940  (donepezil row1, memantine row2; events col1)
a, b, c, d = 41, 8467, 1, 3940
OR = (a * d) / (b * c)

try:
    from scipy.stats import nchypergeom_fisher
    from scipy.optimize import brentq
except Exception as e:
    print("SCIPY_MISSING:", repr(e)); raise SystemExit(2)

M = a + b + c + d        # total
n = a + c                # total events (condition target marginal)
N = a + b                # donepezil arm (drawn)
x = a                    # observed events in donepezil arm

def upper_tail(psi):     # P(X>=x) - 0.5 P(X=x)
    rv = nchypergeom_fisher(M, n, N, psi)
    return rv.sf(x - 1) - 0.5 * rv.pmf(x)

def lower_tail(psi):     # P(X<=x) - 0.5 P(X=x)
    rv = nchypergeom_fisher(M, n, N, psi)
    return rv.cdf(x) - 0.5 * rv.pmf(x)

alpha = 0.05
# lower CI limit: upper_tail(psi)=alpha/2  ; upper CI limit: lower_tail(psi)=alpha/2
lo = brentq(lambda p: upper_tail(p) - alpha/2, 1e-6, OR)
hi = brentq(lambda p: lower_tail(p) - alpha/2, OR, 1e6)

# ordinary Fisher exact (no mid-p) for comparison
def upper_tail_f(psi):
    rv = nchypergeom_fisher(M, n, N, psi); return rv.sf(x - 1)
def lower_tail_f(psi):
    rv = nchypergeom_fisher(M, n, N, psi); return rv.cdf(x)
lo_f = brentq(lambda p: upper_tail_f(p) - alpha/2, 1e-6, OR)
hi_f = brentq(lambda p: lower_tail_f(p) - alpha/2, OR, 1e6)

print(f"IMPL-A OR={OR:.4f}")
print(f"IMPL-A mid-p exact 95% CI = [{lo:.4f}, {hi:.4f}]")
print(f"IMPL-A Fisher exact 95% CI = [{lo_f:.4f}, {hi_f:.4f}]")
print(f"pipeline target: mid-p [3.69, 390.4] / Fisher [3.24, 772]")
