"""Separate check: stratified Cox hazard ratios (Efron ties), written from the formula.
Usage: check_hr.py data.csv   -> one line per active arm"""
import sys, numpy as np, pandas as pd
def cox(t, e, g, s):
    b = 0.0
    for _ in range(50):
        U = I = 0.0
        for k in np.unique(s):
            m = s == k; T, E, G = t[m], e[m], g[m]; w = np.exp(b*G)
            for u in np.unique(T[E == 1]):
                r = T >= u; d = (T == u) & (E == 1); n = d.sum()
                a0, a1, d0, d1 = w[r].sum(), (w*G)[r].sum(), w[d].sum(), (w*G)[d].sum()
                for j in range(n):
                    p = (a1 - j/n*d1) / (a0 - j/n*d0); U -= p; I += p*(1-p)
                U += G[d].sum()
        b += U/I
        if abs(U/I) < 1e-10: return np.exp(b)
    raise RuntimeError("no convergence")
if __name__ == "__main__":
    x = pd.read_csv(sys.argv[1])
    for a in (1, 2, 3):
        y = x[x.arms.isin([0, a])]
        print(a, round(cox(y.days.values, y.cens.values, (y.arms == a).values*1.0, y.strat.values), 8))
