#!/usr/bin/env python3
"""Second cross-check with sympy only (exact charpoly, squarefree test, Sturm real-root
count, Collins-Krandick complex root counting).  Usage: python3 cross_sympy.py witness.json"""
import json, sys
from sympy import Matrix, Poly, symbols, Rational, I, gcd, sturm
x = symbols('x')
d = json.load(open(sys.argv[1])); n = d['n']
k = [[0]*n for _ in range(n)]
for i, j, a, b in d['edges']: k[i-1][j-1] = a; k[j-1][i-1] = b
Q = Matrix(n, n, lambda i, j: k[i][j] if i != j else -sum(k[i]))
p = Poly(Q.charpoly(x).as_expr(), x)
f = Poly(p.as_expr() / x, x)
assert p.eval(0) == 0 and f.eval(0) != 0
print("squarefree (gcd(f,f')=1):", gcd(f, f.diff()).degree() == 0)
print("real roots of f (Sturm, all of R):", f.count_roots())
print("real roots of f in (-405813, 0]:", f.count_roots(-405813, 0))
print("real roots of f in (-406520, 0]:", f.count_roots(-406520, 0), " in (-406521, 0]:", f.count_roots(-406521, 0))
B = 2100631
print("complex count [-B,1]x[-B,B]:", f.count_roots(-B - B*I, 1 + B*I))
print("complex count [-405813,1]x[-B,B]:", f.count_roots(-405813 - B*I, 1 + B*I))
print("complex count [-406520,1]x[-B,B]:", f.count_roots(-406520 - B*I, 1 + B*I))
print("complex count [-406521,1]x[-B,B]:", f.count_roots(-406521 - B*I, 1 + B*I))
g0 = Rational('405812.8037479661391157'); w0 = Rational('406015.9184153140243734'); e = Rational(1, 10**15)
print("complex count in 2e-15 box round (-gamma, omega):", f.count_roots(-g0 - e + (w0 - e)*I, -g0 + e + (w0 + e)*I))
print("omega_lo - gamma_hi =", float(w0 - e - g0 - e))
