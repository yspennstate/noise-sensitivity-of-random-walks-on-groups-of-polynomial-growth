"""Exact joint law of (X_n, Y_n) on the infinite dihedral group.

Elements are numbered by the integers along the Cayley line of {s1, s2}: right
multiplication by s1 moves an even k to k+1 and an odd k to k-1; s2 does the opposite.
Prints the l1 distance between the joint law and the product of its marginals, the
normalised value n*rho/(1-rho)*distance, and the mutual information of X_n and Y_n.
Usage: dihedral_exact.py NMAX
"""
import ctypes
import sys
import numpy as np

SETS = {
    "lazy": ["", "1", "2"],              # period 1, noise sensitive
    "four": ["1", "2", "12", "21"],      # period 1, noise sensitive
    "nonsym": ["1", "2", "12"],          # period 1, not symmetric, noise sensitive
    "simple": ["1", "2"],                # period 2, H = Z, not noise sensitive
}


def times(k, c):
    up = (k % 2 == 0) == (c == "1")
    return np.where(up, k + 1, k - 1)


def run(name, rho, nmax, marks):
    words = SETS[name]
    q = 1.0 / len(words)
    w = max(len(x) for x in words)
    p = np.ones((1, 1))
    R = 0
    for n in range(1, nmax + 1):
        # sources of the new window: p_new(j) = sum over words of p(j * word^-1)
        R2 = R + w
        big = np.zeros((2 * R2 + 3, 2 * R2 + 3))      # last row and column stay zero
        big[w:w + 2 * R + 1, w:w + 2 * R + 1] = p
        k = np.arange(-R2, R2 + 1)
        idx = []
        for x in words:
            j = k.copy()
            for c in reversed(x):
                j = times(j, c)
            j = j + R2
            j[(j < 0) | (j > 2 * R2)] = 2 * R2 + 1
            idx.append(j)
        cols = [big[:, j] for j in idx]
        avg = q * sum(cols)
        new = np.zeros((2 * R2 + 1, 2 * R2 + 1))
        for j, c in zip(idx, cols):
            new += q * ((1 - rho) * c[j] + rho * avg[j])
        p, R = new, R2
        if n in marks:
            m = p.sum(1)
            prod = np.outer(m, m)
            d = np.abs(p - prod).sum()
            pos = p > 1e-300
            mi = float((p[pos] * np.log(p[pos] / prod[pos])).sum())
            print(f"{name:7s} rho={rho:<5g} n={n:4d} mass-1={p.sum()-1:.1e} l1={d:.6f} "
                  f"n*rho/(1-rho)*l1={n*rho/(1-rho)*d:.4f} MI={mi:.5f}", flush=True)


if __name__ == "__main__":
    if sys.platform == "win32":
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
    nmax = int(sys.argv[1])
    marks = {nmax // 4, nmax // 2, nmax}
    for name in SETS:
        for rho in (0.5, 0.1, 0.05):
            run(name, rho, nmax, marks)
