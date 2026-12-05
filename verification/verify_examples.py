"""Checks for 'Second-order asymptotics and discrepancy for finite-type tree factorials'.

Computes the logarithmic tree factorials w_s(n) from the merge rule (2.1) for a finite type graph,
then checks, with exact integer/rational arithmetic where possible:
  * the merge rule agrees with the energy recurrence (2.2), computed independently by DP;
  * capacities (3.1) and the bound 0 <= c_s n - w_s(n) = O(log n) of Lemma 3.2;
  * Section 8.1 (Fibonacci digit set): c = sqrt 2, recurrence (8.1), b = 1/(sqrt2 h);
  * Section 8.2 (lengths 1,3,3): Proposition 8.1, formulas (8.4)-(8.6) and the boundary values;
  * Section 8.3 (two-type example): c = (6,6), P, pi, g, h-bar, b and det(I - B(z));
  * Section 8.4 (binary tree): w(n) = n - s_2(n), A(2^k) = -1/2, A(3*2^k) = -7/6 + (1/2) log_2 3.
Usage: python3 verify_examples.py
"""
import heapq, math
from fractions import Fraction as Fr
import sympy as sp

def tree_factorials(graph, N):
    """graph: {type: [(target, length), ...]}; returns {type: [w_s(0..N-1)]} via the merge rule (2.1)."""
    types = list(graph)
    w = {s: [] for s in types}
    heaps = {s: [] for s in types}
    cnt = {s: [0] * len(graph[s]) for s in types}
    pend = {s: list(range(len(graph[s]))) for s in types}
    for n in range(N):
        for s in types:                       # push stream entries whose child value is known
            rest = []
            for i in pend[s]:
                t, r = graph[s][i]; k = cnt[s][i]
                if k == 0: heapq.heappush(heaps[s], (0, i))          # w_t(0) = 0
                elif k < len(w[t]): heapq.heappush(heaps[s], (w[t][k] + r * k, i))
                else: rest.append(i)
            pend[s] = rest
        for s in types:
            v, i = heapq.heappop(heaps[s]); w[s].append(v); cnt[s][i] += 1; pend[s].append(i)
    return w

def energy_dp(graph, N):
    """F_s(N) from the allocation recurrence (2.2), by dynamic programming over branches."""
    F = {s: [0, 0] for s in graph}
    for M in range(2, N + 1):
        for s in graph:
            best = {0: 0}                     # min cost with a given number of points placed so far
            for (t, r) in graph[s]:
                nb = {}
                for used, cost in best.items():
                    for k in range(0, M - used + 1):
                        c = cost + F[t][k] + r * k * (k - 1) // 2 if k < len(F[t]) else None
                        if c is None: break
                        if used + k not in nb or c < nb[used + k]: nb[used + k] = c
                best = nb
            F[s].append(best[M])
    return F

def check_merge_vs_dp(graph, N):
    w = tree_factorials(graph, N + 1)
    F = energy_dp(graph, N)
    return all(sum(w[s][:M]) == F[s][M] for s in graph for M in range(N + 1))

# ---- 8.1 Fibonacci digit set: one type, lengths 1 and 2
fib = {0: [(0, 1), (0, 2)]}
assert check_merge_vs_dp(fib, 120)
w = tree_factorials(fib, 3000)[0]
F = [0, 0]
for M in range(2, 400):
    F.append(min(F[i] + F[M - i] + i * (i - 1) // 2 + (M - i) * (M - i - 1) for i in range(1, M)))
assert all(sum(w[:M]) == F[M] for M in range(400))
c = math.sqrt(2); assert abs(1 / c - 1 / (c + 1) - 1 / (c + 2)) < 1e-15
gap = [c * n - w[n] for n in range(1, 3000)]
assert min(gap) >= 0 and max(g / math.log(n + 1) for n, g in enumerate(gap, 1)) < 3
a, b_ = 2 - math.sqrt(2), math.sqrt(2) - 1
h = -a * math.log(a) - b_ * math.log(b_); phi = (1 + math.sqrt(5)) / 2
assert 1 / (math.sqrt(2) * h) > 1 / (2 * math.log(phi))
print("8.1 Fibonacci: merge = DP (N<=120), recurrence (8.1) (N<400), c=sqrt2, Lemma 3.2 gap/log < 3; b=%.6f > 1/(2 log phi)=%.6f"
      % (1 / (math.sqrt(2) * h), 1 / (2 * math.log(phi))))

# ---- 8.2 lengths 1,3,3
g133 = {0: [(0, 1), (0, 3), (0, 3)]}
assert check_merge_vs_dp(g133, 80)
K = 13
w = tree_factorials(g133, 3 * 2**K + 1)[0]
Fs = lambda N: sum(w[:N])
for k in range(K + 1):
    assert Fs(2**k) == Fr(4**k, 2) - Fr(2, 3) * k * 2**k - Fr(7, 18) * 2**k - Fr(1, 9) * (-1)**k
    assert Fs(3 * 2**k) == Fr(9, 2) * 4**k - 2 * k * 2**k - Fr(25, 6) * 2**k - Fr(1, 3) * (-1)**k
for k in range(1, K + 1):
    assert w[2**k - 1] == 2**k - k - 1 and w[2**k] == 2**k - 2
    assert w[3 * 2**k - 1] == 3 * 2**k - k - 2 and w[3 * 2**k] == 3 * 2**k - 3
z = sp.symbols('z')
assert sp.simplify(1 / (1 - z / 2 - z**2 / 2) - (sp.Rational(2, 3) / (1 - z) + sp.Rational(1, 3) / (1 + z / 2))) == 0
psi = lambda N: Fs(N) / N - N / 2 + 2 * math.log(N) / (3 * math.log(2))
print("8.2 lengths 1,3,3: merge = DP (N<=80), (8.4), (8.5), boundary values, (8.2) for k<=%d;" % K,
      "Psi(0)~%.6f (-7/18=%.6f), Psi(log3)~%.6f (%.6f)"
      % (psi(2**K), -7 / 18, psi(3 * 2**K), -25 / 18 + 2 / 3 * math.log2(3)))

# ---- 8.3 two-type example
two = {1: [(1, 18), (2, 2)], 2: [(1, 12), (1, 3)]}
assert check_merge_vs_dp(two, 60)
c1 = c2 = Fr(6)
assert 1 / c1 == 1 / (18 + c1) + 1 / (2 + c2) and 1 / c2 == 1 / (12 + c1) + 1 / (3 + c1)
al = {(1, 0): c1 / (18 + c1), (1, 1): c1 / (2 + c2), (2, 0): c2 / (12 + c1), (2, 1): c2 / (3 + c1)}
assert [al[(1, 0)], al[(1, 1)], al[(2, 0)], al[(2, 1)]] == [Fr(1, 4), Fr(3, 4), Fr(1, 3), Fr(2, 3)]
pi = (Fr(4, 7), Fr(3, 7))
assert pi[0] * Fr(1, 4) + pi[1] * 1 == pi[0] and pi[0] * Fr(3, 4) == pi[1]
g1 = Fr(1, 2) * (18 * al[(1, 0)] + 2 * al[(1, 1)]); g2 = Fr(1, 2) * (12 * al[(2, 0)] + 3 * al[(2, 1)])
assert g1 == g2 == 3
hb = float(pi[0]) * (-.25 * math.log(.25) - .75 * math.log(.75)) + float(pi[1]) * (-(1/3) * math.log(1/3) - (2/3) * math.log(2/3))
assert abs(hb - 6 / 7 * math.log(2)) < 1e-14
Bz = sp.Matrix([[z**2 / 4, sp.Rational(3, 4)], [z**2 / 3 + 2 * z / 3, 0]])
assert sp.expand((sp.eye(2) - Bz).det() - (1 - z / 2 - z**2 / 2)) == 0
ww = tree_factorials(two, 4000)
for s in (1, 2):
    gap = [6 * n - ww[s][n] for n in range(1, 4000)]
    assert min(gap) >= 0
print("8.3 two-type: merge = DP (N<=60), c=(6,6), alpha, pi=(4/7,3/7), g=(3,3), h-bar=(6/7)log2, det(I-B(z)) verified;",
      "max (6n-w_s(n))/log(n+1) = %.3f" % max((6 * n - ww[s][n]) / math.log(n + 1) for s in (1, 2) for n in range(1, 4000)))

# ---- 8.4 binary tree
bt = {0: [(0, 1), (0, 1)]}
w = tree_factorials(bt, 3 * 2**12 + 1)[0]
assert all(w[n] == n - bin(n).count('1') for n in range(len(w)))
A = lambda N: sum(w[:N]) / N - N / 2 + math.log(N) / (2 * math.log(2))
assert all(abs(A(2**k) + 0.5) < 1e-9 for k in range(1, 13))
assert all(abs(A(3 * 2**k) - (-7 / 6 + 0.5 * math.log2(3))) < 1e-9 for k in range(1, 13))
print("8.4 binary: w(n)=n-s2(n), A(2^k)=-1/2, A(3*2^k)=-7/6+(1/2)log2(3): OK")
print("ALL CHECKS PASSED")
