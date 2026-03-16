#!/usr/bin/env python3
"""LLL algorithm — lattice basis reduction."""
from fractions import Fraction

def lll_reduce(basis, delta=Fraction(3,4)):
    n = len(basis); d = len(basis[0])
    B = [[Fraction(x) for x in v] for v in basis]
    def dot(u, v): return sum(u[i]*v[i] for i in range(d))
    def proj_coeff(u, v): return dot(v, u) / dot(u, u) if dot(u, u) != 0 else Fraction(0)
    def gram_schmidt():
        gs = [list(B[0])]; mu = [[Fraction(0)]*n for _ in range(n)]
        for i in range(1, n):
            gs.append(list(B[i]))
            for j in range(i):
                mu[i][j] = proj_coeff(gs[j], B[i])
                gs[i] = [gs[i][k]-mu[i][j]*gs[j][k] for k in range(d)]
        return gs, mu
    k = 1
    while k < n:
        gs, mu = gram_schmidt()
        for j in range(k-1, -1, -1):
            if abs(mu[k][j]) > Fraction(1,2):
                r = round(mu[k][j])
                B[k] = [B[k][i]-r*B[j][i] for i in range(d)]
                gs, mu = gram_schmidt()
        gs_norm_k = dot(gs[k], gs[k]); gs_norm_k1 = dot(gs[k-1], gs[k-1])
        if gs_norm_k >= (delta - mu[k][k-1]**2) * gs_norm_k1:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; k = max(k-1, 1)
    return [[int(x) for x in v] for v in B]

def main():
    basis = [[1,1,1],[-1,0,2],[3,5,6]]
    reduced = lll_reduce(basis)
    print(f"Reduced: {reduced}")

if __name__ == "__main__": main()
