"""Adding scans to an experiment in steps must give the same odds as one long measurement with all the scans. python test_add_scans.py"""
import numpy as np
import design_multi as dm
import selexp

r = np.random.default_rng(1)
mu, s1, ma, mr, N = r.normal(size=(500, 6)), 0.2, 0.05, 0.15, [2, 8, 32]
y = [r.normal(size=6) * 0.3 for _ in N]
l, mean, n = 0.0, 0.0, 0
for q, k in zip(y, N):
    f, v = dm.next_average(mu, ma, mr, s1 ** 2, mean, n)
    l = l + dm.loglik_var(q[None], f, v + s1 ** 2 / k)
    mean, n = (n * mean + k * q) / (n + k), n + k
worst = np.ptp(l - selexp.loglik(mean[None], mu, s1 / np.sqrt(n), ma, mr))        # a constant does not change the odds
print(f"2 + 8 + 32 scans against 42 at once: largest difference of the log likelihood {worst:.1e}")
assert worst < 1e-9

mu, logW = r.normal(size=(2, 200, 6)), np.full((2, 200), -np.log(400.0))
idx, z = r.integers(400, size=100), r.standard_normal((100, 6))
a, b = dm.eig(logW, mu, 0.1, ma, mr, idx, z), dm.eig_more(logW, mu, 0.1, ma, mr, s1 ** 2, 0.0, 0, idx, z)
print(f"expected information without earlier scans: {a:.6f} and {b:.6f} bit")
assert abs(a - b) < 1e-9
