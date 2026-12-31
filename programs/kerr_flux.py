#!/usr/bin/env python3
"""Fluxes of energy and angular momentum of a massless scalar field in Unruh's state on Kerr metrics (m = 1), floating point, no error bounds.

e = sum (1/2 pi) int omega P d omega,  j = sum (1/2 pi) int q P d omega,  P = Gamma/(exp(2 pi k/kappa) - 1),  k = omega - q Omega.
Gamma is computed from the solution of the radial equation that is regular at the future horizon (ingoing coordinates, integrated outwards)
and an asymptotic series at infinity. This is another method than the one of kerr_interval.py. Not used in any proof.
The program compares with Table I of Taylor, Chambers and Hiscock (gr-qc/9801044; they state an accuracy of about one per cent), with the
sign change near J/m^2 = 0.555, and with the negative sign of e - Omega j near extremality. The last checks are controls that must fail."""
import numpy as np
from scipy.integrate import solve_ivp
def eig(l, q, c):               # eigenvalues of -Lap - 2 c q + c^2 sin^2(theta)
    m = abs(q); n = 14+l-m; L = np.arange(m, m+n+2); x = np.sqrt(((L[1:])**2-m*m)/(4.0*L[1:]**2-1)); X = np.diag(x, 1)+np.diag(x, -1)
    A = np.diag(L*(L+1.0))+c*c*(np.eye(n+2)-X@X); return np.linalg.eigvalsh(A[:n, :n])[l-m]-2*c*q
def gammas(a, l, q, om):
    s = np.sqrt(1-a*a); rp = 1+s; pp = 2*rp; Om = a/pp; n = len(om); L = np.array([eig(l, q, a*w) for w in om]); k = om-q*Om
    z0 = np.log(1e-6*s); z1 = np.log((34.0+7*l)/om+20)
    def rhs(t, y):              # R'' and R' with respect to r, variable z = ln(r - r_+) = z0 + t (z1 - z0)
        x = np.exp(z0+t*(z1-z0)); r = rp+x; D = x*(x+2*s); K = om*(r*r+a*a)-a*q; R = y[:n]; Q = y[n:]
        return np.concatenate([x*Q, -x*((2*r-2-2j*K)*Q-(2j*om*r+L)*R)/D])*np.concatenate([z1-z0, z1-z0])
    x0 = np.exp(z0); Q0 = (2j*om*rp+L)/(2*s-2j*k*pp)
    y = solve_ivp(rhs, [0, 1], np.concatenate([1+Q0*x0, Q0]).astype(complex), method='DOP853', rtol=1e-9, atol=1e-13).y[:, -1]
    r = rp+np.exp(z1); R = y[:n]; Q = y[n:]; D = r*r-2*r+a*a; K = om*(r*r+a*a)-a*q; c = [np.ones(n, complex)]
    for N in range(1, 15):      # ingoing part: sum c_N r^(-1-N)
        t = (N*(N-1)-L)*c[N-1]
        if N >= 2: t = t+(-2*(N-1)**2+2j*(N-1)*(om*a*a-a*q))*c[N-2]
        if N >= 3: t = t+a*a*(N-2)*(N-1)*c[N-3]
        c.append(-t/(2j*om*N))
    Ri = sum(c[j]*r**(-1.0-j) for j in range(15)); Pi = sum(-(1+j)*c[j]*r**(-2.0-j) for j in range(15)); Ro = np.conj(Ri); Po = np.conj(Pi)+2j*K/D*Ro
    Z = (R*Po-Q*Ro)/(Ri*Po-Pi*Ro); return k*pp/(om*abs(Z)**2), k
X, W = np.polynomial.legendre.leggauss(16)
def fluxes(a, lm, factor=1.0):  # factor: control, a wrong temperature
    s = np.sqrt(1-a*a); Om = a/(2*(1+s)); kap = s/(2*(1+s))*factor; e = j = pos = neg = 0.0
    for q in range(-lm, lm+1):
        if q*Om < -5*kap: continue                                                          # smaller than exp(-30)
        ed = max(q*Om, 0.0); cuts = [0.0]
        if ed > 6*kap: cuts += [ed-4*kap]
        if ed > 0: cuts += [ed]
        cuts += [ed+1.2*kap, ed+5*kap]
        for A, B in zip(cuts[:-1], cuts[1:]):
            om = (B-A)/2*X+(A+B)/2; w = (B-A)/2*W
            for l in range(abs(q), lm+1):
                G, k = gammas(a, l, q, om); P = w*G/np.expm1(2*np.pi*k/kap)/(2*np.pi); e += np.sum(om*P); j += q*np.sum(P); t = k*P; pos += t[k > 0].sum(); neg += t[k < 0].sum()
    return e, j, Om, kap, pos, neg
TABLE = {0.1: (7.442e-5, 9.085e-5), 0.3: (7.265e-5, 1.024e-4), 0.5: (6.996e-5, 1.281e-4), 0.7: (7.119e-5, 1.803e-4), 0.9: (1.024e-4, 3.166e-4), 0.99: (2.283e-4, 6.160e-4)}
LM = {0.1: 2, 0.3: 3, 0.5: 3, 0.55: 3, 0.56: 3, 0.7: 4, 0.9: 5, 0.99: 7}
if __name__ == "__main__":
    ok = True; g = {}; h = {}
    def rep(name, good):
        global ok; ok = ok and bool(good); print(("OK     " if good else "FAILED ")+name, flush=True)
    for a, lm in LM.items():
        e, j, Om, kap, pos, neg = fluxes(a, lm); g[a] = 2*a*e-j; h[a] = e-Om*j
        print("J/m^2 = %.2f  l <= %d  e = %.4e  j a/J = %.4e  2 alpha e - j = %+.3e  e - Omega j = %+.3e (k > 0: %.2e, k < 0: %.2e)" % (a, lm, e, j/a, g[a], h[a], pos, neg), flush=True)
        if a in TABLE: rep("within 2 per cent of the printed values %.3e, %.3e" % TABLE[a], abs(e/TABLE[a][0]-1) < 0.02 and abs(j/a/TABLE[a][1]-1) < 0.02)
    z = 0.55+0.01*g[0.55]/(g[0.55]-g[0.56]); print("2 alpha e - j vanishes near %.4f" % z)
    rep("2 alpha e - j > 0 up to 0.55 and < 0 from 0.56 on, zero near 0.555", all((g[a] > 0) == (a < 0.555) for a in g) and abs(z-0.5555) < 0.002)
    rep("e - Omega j > 0 up to 0.9, < 0 at 0.99", all((h[a] > 0) == (a < 0.95) for a in h)); rep("about -3.6e-5 at 0.99, as printed in our earlier preprint", abs(h[0.99]+3.58e-5) < 1e-6)
    e, j, *_ = fluxes(0.5, 3, factor=1.05); rep("control: a temperature that is wrong by 5 per cent is excluded by the table", abs(e/TABLE[0.5][0]-1) > 0.02)
    e, j, *_ = fluxes(0.7, 1); rep("control: without l >= 2 the torque at 0.7 is not within 2 per cent", abs(j/0.7/TABLE[0.7][1]-1) > 0.02)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED"); raise SystemExit(0 if ok else 1)
