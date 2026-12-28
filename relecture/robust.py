#!/usr/bin/env python3
"""Robustness of the witness (information only, floating point: numpy double, base case
cross-checked against the exact values of check.py).  Usage: python3 robust.py witness.json"""
import json, sys, numpy as np
d = json.load(open(sys.argv[1])); n = d['n']; E = d['edges']
base = np.array([[a, b] for _, _, a, b in E], float).ravel()          # 24 rates
def stats(r):
    k = np.zeros((n, n))
    for t, (i, j, _, _) in enumerate(E): k[i-1, j-1] = r[2*t]; k[j-1, i-1] = r[2*t+1]
    Q = k - np.diag(k.sum(1))
    w, v = np.linalg.eig(Q.T); i0 = np.argmin(abs(w)); pi = np.real(v[:, i0]); pi /= pi.sum()
    J = pi[:, None] * k; m = k > 0
    sigma = float((J[m] * np.log(J[m] / J.T[m])).sum())
    nz = np.delete(w, i0); nz = nz[np.argsort(-nz.real)]
    top = nz[0]; g, om = -top.real, abs(top.imag)
    pair = om > 1e-6 * abs(g) and abs(nz[1] - np.conj(top)) < 1e-7 * abs(top)
    gap = top.real - nz[2].real if pair else -1.0          # >0 : dominant simple non-real pair
    R = sigma * g / om**2 if om > 0 else np.inf
    return R, om / g if g > 0 else np.inf, gap, g, om, sigma
def ok(s): return s[2] > 0 and s[1] >= 1 and s[0] < 1
s0 = stats(base)
print("base (double): R=%.12f omega/gamma=%.12f gap=%.6f gamma=%.6f omega=%.6f sigma=%.6f" % s0)
print("   exact      : R=0.996277854409 omega/gamma=1.000500513206 gap=707.949866 gamma=405812.803748 omega=406015.918415 sigma=404707.127983")

def report(name, pert_list):
    res = [stats(p) for p in pert_list]
    nok = sum(ok(s) for s in res)
    print(f"{name}: {nok}/{len(res)} keep all conditions and R<1 | fail pair-dominance: {sum(s[2] <= 0 for s in res)}, "
          f"fail omega>=gamma: {sum(s[2] > 0 and s[1] < 1 for s in res)}, fail R<1 only: {sum(s[2] > 0 and s[1] >= 1 and s[0] >= 1 for s in res)}"
          f" | min omega/gamma-1={min(s[1] for s in res)-1:+.3e} max R={max(s[0] for s in res):.6f} min gap={min(s[2] for s in res):.3f}")
singles = lambda f: [f(base.copy(), t, sgn) for t in range(len(base)) for sgn in (+1, -1)]
def plus1(r, t, s): r[t] += s; return r
def rel(e):
    def f(r, t, s): r[t] *= 1 + s * e; return r
    return f
print("-- one rate at a time (48 cases each) --")
report("  +-1 unit        ", singles(plus1))
for e in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2): report(f"  +-{100*e:g}% of rate", singles(rel(e)))
print("-- all 24 rates at once, random independent signs (2000 draws each) --")
rng = np.random.default_rng(0)
report("  +-1 unit        ", [base + rng.choice([-1.0, 1.0], len(base)) for _ in range(2000)])
for e in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3): report(f"  +-{100*e:g}%         ", [base * (1 + e * rng.choice([-1.0, 1.0], len(base))) for _ in range(2000)])
print("-- all rates times the same constant (pure change of time unit) --")
report("  x 1e-6, x 7, x 1e3", [base * c for c in (1e-6, 7.0, 1e3)])
# first-order sensitivities and worst-case uniform relative perturbation
h = 1e-6
grad = np.array([[ (np.array(stats(base * (1 + h * (np.arange(len(base)) == t)))[:3]) - np.array(stats(base * (1 - h * (np.arange(len(base)) == t)))[:3])) / (2 * h)] for t in range(len(base))]).reshape(len(base), 3)
names = ["R", "omega/gamma", "gap"]; margins = [1 - s0[0], s0[1] - 1, s0[2]]
print("-- first-order worst case: smallest relative change of every rate (adversarial signs) that breaks a condition --")
for c in range(3):
    l1 = abs(grad[:, c]).sum()
    t = int(np.argmax(abs(grad[:, c]))); e = E[t // 2]
    print(f"  {names[c]:12s} margin {margins[c]:.6g}; sum|d/dln k| = {l1:.6g} -> breaks at about {100*margins[c]/l1:.4f}% ; most sensitive rate: "
          f"{e[0]}->{e[1]}" if t % 2 == 0 else f"  {names[c]:12s} margin {margins[c]:.6g}; sum|d/dln k| = {l1:.6g} -> breaks at about {100*margins[c]/l1:.4f}% ; most sensitive rate: {e[1]}->{e[0]}",
          f"(alone: {100*margins[c]/abs(grad[t, c]):.4f}%)")
# verify the worst case numerically for omega/gamma by bisection along the adversarial sign pattern
sg = -np.sign(grad[:, 1]); lo, hi = 0.0, 1e-2
for _ in range(60):
    mid = (lo + hi) / 2
    if ok(stats(base * (1 + mid * sg))): lo = mid
    else: hi = mid
print(f"  adversarial sign pattern for omega/gamma: witness survives up to {100*lo:.5f}% on every rate (bisection)")
# rounding of the witness
print("-- rounding every rate to s significant digits --")
for sdig in (6, 5, 4, 3, 2):
    r = np.array([float(f"%.{sdig-1}e" % x) for x in base]); s = stats(r)
    print(f"  {sdig} digits: ok={ok(s)} R={s[0]:.6f} omega/gamma={s[1]:.6f} gap={s[2]:.2f}")
