#!/usr/bin/env python3
"""Exact check of an 11-state Markov oscillator with R = sigma*gamma/omega^2 < 1.
Usage: python3 verify.py witness11.json     (needs python-flint)
Rates are integers; the stationary law is solved over Q; all eigenvalues are isolated
in certified complex balls (Arb); the entropy production is enclosed with Arb."""
import json, sys
from flint import fmpq, fmpq_mat, fmpz_mat, arb, acb, ctx
ctx.prec = 400
d = json.load(open(sys.argv[1])); n = d['n']
k = [[0]*n for _ in range(n)]
for i, j, a, b in d['edges']:
    assert 1 <= i <= n and 1 <= j <= n and i != j and a > 0 and b > 0 and k[i-1][j-1] == 0
    k[i-1][j-1] = a; k[j-1][i-1] = b            # two-way support by construction
assert n <= 11
# irreducible: the support graph is connected (support is symmetric)
seen = {0}; st = [0]
while st:
    u = st.pop()
    for v in range(n):
        if k[u][v] > 0 and v not in seen: seen.add(v); st.append(v)
assert len(seen) == n
Q = [[k[i][j] if i != j else -sum(k[i]) for j in range(n)] for i in range(n)]
# stationary law: pi Q = 0, sum pi = 1, solved exactly
A = fmpq_mat(n, n, [fmpq(Q[j][i]) if i < n-1 else fmpq(1) for i in range(n) for j in range(n)])
rhs = fmpq_mat(n, 1, [fmpq(0)]*(n-1) + [fmpq(1)])
pi = [x for x in A.solve(rhs).entries()]
assert all(p > 0 for p in pi) and sum(pi) == 1
for j in range(n): assert sum(pi[i]*Q[i][j] for i in range(n)) == 0
# dissipation, enclosed
sigma = arb(0)
for i in range(n):
    for j in range(n):
        if i != j and k[i][j] > 0:
            f = pi[i]*k[i][j]; r = pi[j]*k[j][i]
            sigma += arb(f.p)/arb(f.q) * (arb((f/r).p)/arb((f/r).q)).log()
# spectrum: exact characteristic polynomial, certified isolated roots
cp = fmpz_mat(n, n, [Q[i][j] for i in range(n) for j in range(n)]).charpoly()
roots = cp.complex_roots()
assert sum(m for _, m in roots) == n and all(m == 1 for _, m in roots)
zero = [r for r, _ in roots if r.contains(0)]
assert len(zero) == 1 and cp[0] == 0 and cp[1] != 0          # 0 is a simple eigenvalue
nz = [r for r, _ in roots if not r.contains(0)]
nz.sort(key=lambda z: -float(z.real.mid()))
top, second = nz[0], nz[1]
assert top.imag != 0 and second.imag != 0                      # non-real
# the polynomial is real, so the conjugate of top is a root; it must be `second`
assert second.overlaps(top.conjugate())
for z in nz[2:]:
    assert z.real < top.real                                   # strict, certified by balls
gamma = -top.real; omega = abs(top.imag)
assert gamma > 0 and omega > gamma
R = sigma*gamma/omega**2
assert R < 1
print('states', n, ' links', len(d['edges']))
print('gamma =', gamma.str(20)); print('omega =', omega.str(20))
print('omega/gamma =', (omega/gamma).str(12))
print('next real part - top real part =', (max(z.real.mid() for z in nz[2:]) - top.real).str(12))
print('sigma =', sigma.str(20)); print('R = sigma*gamma/omega^2 =', R.str(20))
print('OK: R < 1 certified')
