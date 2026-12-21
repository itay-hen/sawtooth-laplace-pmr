"""Checks of the explicit numbers in the section on other lattices, at 50-digit precision (mpmath).

Kernels are built from exact eigendecompositions. Eigenvalue groups whose compressed
projector onto the ports vanishes (modes with no weight on the emitter leg) are removed
before evaluation, since their rounding residues would otherwise grow at long times.
Nonnegativity is tested on a logarithmic grid x in [1e-3, 1e3] and in the limit x -> infinity.
Run: python3 -I catalog_checks.py
"""
import mpmath as mp
mp.mp.dps = 50
TOL = mp.mpf(10) ** -30

def ladder(L, t, tb, r, D):
    n = 2 * L; h = mp.zeros(n, n)
    for i in range(L):
        j = (i + 1) % L
        h[i, j] = h[j, i] = -t
        h[L + i, L + j] = h[L + j, L + i] = tb
        h[L + i, L + i] = D
        h[i, L + i] = h[L + i, i] = -r
    return h

def creutz(L, K, Kd, dE):
    n = 2 * L; h = mp.zeros(n, n)
    for i in range(L):
        j = (i + 1) % L
        h[j, i] += -K * 1j; h[i, j] += K * 1j            # leg A, -K e^{+i pi/2}
        h[L + j, L + i] += K * 1j; h[L + i, L + j] += -K * 1j
        for (p, q) in ((j, L + i), (L + j, i)):
            h[p, q] += -Kd; h[q, p] += -Kd
        h[L + i, L + i] = dE
    return h

def spectral(h, ports, gauge):
    E, U = mp.eighe(h) if any(mp.im(v) != 0 for v in h) else mp.eigsy(h)
    n = len(E); order = sorted(range(n), key=lambda k: E[k]); groups = []
    for k in order:
        if groups and abs(E[k] - groups[-1][0]) < mp.mpf(10) ** -25: groups[-1][1].append(k)
        else: groups.append([E[k], [k]])
    out = []
    m = len(ports)
    for e, ks in groups:
        C = mp.matrix(m, m)
        for a in range(m):
            for b in range(m):
                C[a, b] = mp.conj(gauge[a]) * sum(U[ports[a], k] * mp.conj(U[ports[b], k]) for k in ks) * gauge[b]
        if max(abs(v) for v in C) > TOL: out.append((e, C))
    return out

def min_ratio(h, ports, gauge, xs=None):
    """Smallest real part and largest imaginary part of K_{0j}(x)/K_{00}(x), port 0 against all."""
    sp = spectral(h, ports, gauge); e0 = sp[0][0]
    xs = xs or [mp.mpf(10) ** (mp.mpf(k) / 20) for k in range(-60, 61)]
    worst, imag = mp.mpf(1), mp.mpf(0)
    for x in list(xs) + [mp.inf]:
        row = [sum((C[0, j] * (mp.exp(-x * (e - e0)) if x != mp.inf else (1 if e == e0 else 0))) for e, C in sp)
               for j in range(len(ports))]
        for v in row:
            worst = min(worst, mp.re(v) / mp.re(row[0])); imag = max(imag, abs(mp.im(v)) / mp.re(row[0]))
    return worst, imag

# pi-flux ladder, t=1, t_b=3, r=6
E = mp.expm(-ladder(16, 1, 3, 6, 8.1))
print("ladder L=16, Delta=8.1: K_{0,5}(1) = %s, K_{0,7}(1) = %s" % (mp.nstr(E[0, 5], 6), mp.nstr(E[0, 7], 6)))
for D, Ls in ((8.1, (8, 10)), (20, (12, 14))):
    for L in Ls:
        w, _ = min_ratio(ladder(L, 1, 3, 6, D), list(range(L)), [1] * L)
        print("ladder Delta=%g L=%d: min K_{0j}/K_{00} = %s" % (D, L, mp.nstr(w, 4)))

# Creutz ladder, theta=pi/2, K=1, K_d=1/2, J=0: finite rings below eps_A
for dE, Ls in ((-1, (4, 8, 16)), (-0.2, (4, 8, 12, 16))):
    for L in Ls:
        w, im = min_ratio(creutz(L, 1, mp.mpf(1) / 2, dE), list(range(L)), [1j ** j for j in range(L)])
        print("Creutz eB-eA=%g L=%d: min %s, max |imag| %s" % (dE, L, mp.nstr(w, 4), mp.nstr(im, 3)))

# sigma^x correlator on an 8-cell Creutz ring (eps_A=eps_B=2.5, K=1, K_d=1/2, beta=2), gauge i^j
h = creutz(8, 1, mp.mpf(1) / 2, 0) + 2.5 * mp.eye(16); beta = 2
def corr(tau, nmax=40):
    tot = mp.zeros(16, 16)
    for k in range(nmax):
        tot += mp.expm(-(tau + k * beta) * h) + mp.expm(-((k + 1) * beta - tau) * h).T
    return tot
for tau in (0.1, 1.9):
    G = corr(tau); v = mp.conj(1j ** 1) * G[1, 0] * (1j ** 0)
    print("sigma^x correlator, gauged (1,0) at tau=%g: %s" % (tau, mp.nstr(v, 5)))
