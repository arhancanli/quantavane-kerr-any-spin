#!/usr/bin/env python3
"""Interval bounds for g = 2 alpha e - j, the rate of change of alpha = J/m^2 (scalar field, Kerr metric, m = 1), at given alpha.

Every number below is a ball or an exact number of python-flint (Arb); no floating point value enters a bound.
The proof is in Appendix A of the paper (there xi, beta, Theta are the letters for mu, eps, Psi here). Notation: a = alpha, s = sqrt(1-a^2), r_+ = 1+s, x = r - r_+, Delta = x (x+2s), K = omega (r^2+a^2) - a q,
  (Delta R')' + (K^2/Delta - Lambda) R = 0,   A := K^2 - Lambda Delta  (a polynomial in r).
For nu = |R|^2:  mu = Delta nu'/2,  eps = Delta mu' + A nu,  Psi = nu eps - mu^2 - f^2 = 0,  Psi' = nu (eps' + A nu'),  f = Delta |Im(conj(R) R')|.
Any positive polynomial nu gives a point (mu + i f)/nu of the upper half plane, whose hyperbolic distance from the true one is at most the
integral of |Psi|/(Delta nu f) + |error of Lambda| nu/f. The polynomials are found by recurrences, their radii are thrown away, and Psi is then
bounded from the exact polynomials. They are polynomials in t = x - c and in delta = omega - omega_c: a whole interval of frequencies at once.

usage: kerr_interval.py            everything, prints one RESULT line
       kerr_interval.py p/q lw     bounds for g at alpha = p/q only, modes l <= lw in windows, the others by the crude bound
                                  (made for 11/20 and 14/25; at other spins it may stop with an AssertionError, and then nothing is proved)
"""
import sys, math, time
from flint import arb, acb, arb_poly, arb_series, ctx
if not __debug__: sys.exit("do not use python -O or PYTHONOPTIMIZE: the assertions are part of the proof")
ctx.prec = 128
PI = arb.pi(); DEG = 20; ctx.cap = DEG+1
NH, NU, NT = 84, 16, 30     # degrees: at the horizon in x (plus 8 for each l), at infinity in 1/r, in a Taylor step (plus 5 for each l)
ZERO = arb_poly([])
def cut(p): return arb_poly([p[i].mid() for i in range(min(len(p), DEG+1))])           # exact polynomial, radii thrown away
def inv(p): s = 1/arb_series(p); return arb_poly([s[i] for i in range(DEG+1)])
def at(p, i): return p[i] if 0 <= i < len(p) else ZERO
def nrm(p, h):              # upper bound of |p| for |delta| <= h
    s = arb(0)
    for i in range(len(p)-1, -1, -1): s = s*h + abs(p[i])
    return s.upper()
def sup(q, T, h):           # upper bound of |sum q_i t^i| for |t| <= T, |delta| <= h
    s = arb(0)
    for p in reversed(q): s = s*T + nrm(p, h)
    return s.upper()
def val(q, t):
    s = ZERO
    for p in reversed(q): s = s*t + p
    return s
def low(q, t0, t1, h):      # positive lower bound for t0 <= t <= t1, |delta| <= h
    top = min(abs(val(q, t0+(t1-t0)*arb(j)/8)(arb(0))).upper() for j in range(9)); last = None
    for m, n in ((4, 2), (8, 2), (16, 4), (32, 4), (64, 8), (128, 8)):
        best = None
        for i in range(n):
            d = arb(h*(2*i+1-n)/n, (h/n).upper()); co = [p(d) if len(p) else arb(0) for p in q]
            for j in range(m):
                t = arb(t0+(t1-t0)*(2*j+1)/(2*m), ((t1-t0)/(2*m)).abs_upper()); s = arb(0)
                for c in reversed(co): s = s*t + c
                b = s.lower(); best = b if best is None or b < best else best
        if best > 0: last = best
        if best > 0.2*top: break
    if last is None: raise ArithmeticError("no positive lower bound")
    return last

def dy(x): return round(float(x)*2**30)/2**30          # exact binary number

class Hole:
    def __init__(self, num, den):
        self.a = arb(num)/den; self.s = (1-self.a*self.a).sqrt(); self.rp = 1+self.s; self.rm = 1-self.s
        self.pp = 2*self.rp; self.Om = self.a/self.pp; self.kap = self.s/self.pp                # p(r_+), Omega, surface gravity

# ---------------------------------------------------------------- eigenvalues of -Lap - 2 a omega q + (a omega)^2 sin^2
def spheroidal(l, q, c2):
    """Lambda = l(l+1) - 2 a omega q + sum_j e_j c^(2j), c = a omega, with an error bound for c^2 <= c2 (perturbation series, then the residual)"""
    J = 7; m = abs(q); ls = [l+2*i for i in range(-(J+1), J+2) if l+2*i >= m]; n = len(ls); k0 = ls.index(l)
    al2 = lambda i: arb(i*i-m*m)/(4*i*i-1) if i > 0 else arb(0)                             # cos Y_i = al_(i+1) Y_(i+1) + al_i Y_(i-1)
    dg = [1-al2(i+1)-al2(i) for i in ls]; off = [-(al2(i+1)*al2(i+2)).sqrt() for i in ls]   # matrix of sin^2
    B = lambda v: [dg[i]*v[i]+(off[i]*v[i+1] if i+1 < n else 0)+(off[i-1]*v[i-1] if i else 0) for i in range(n)]
    lam = [arb(0)]; vs = [[arb(1) if i == k0 else arb(0) for i in range(n)]]
    for j in range(1, J+1):
        b = B(vs[-1]); lam.append(b[k0].mid()); v = []
        for i in range(n):
            if i == k0: v.append(arb(0)); continue
            z = -b[i]
            for t in range(1, j): z = z+lam[t]*vs[j-t][i]
            v.append((z/(ls[i]*(ls[i]+1)-l*(l+1))).mid())
        vs.append(v)
    assert n >= J+2 and ls[-1] >= l+2*(J+1)                                                 # B vs[J] stays inside the truncated basis
    tot = arb(0)                                                                            # norm of (A - Lambda) sum c^(2j) v_j, by orders
    for j in range(1, 2*J+1):
        r = [arb(0)]*n
        if j-1 <= J: r = B(vs[j-1])
        for i in range(n):
            if j <= J: r[i] = r[i]+(ls[i]*(ls[i]+1)-l*(l+1))*vs[j][i]
            for t in range(max(1, j-J), min(j, J)+1): r[i] = r[i]-lam[t]*vs[j-t][i]
        tot = tot+sum((abs(x).upper()**2 for x in r), arb(0)).upper().sqrt()*arb(c2)**j
    # |sum c^(2j) v_j| >= 1. The eigenvalue number l' lies in l'(l'+1) + [0, c2]. So an eigenvalue that differs from l(l+1) by less than 2l - c2 (by less than 2 if l = 0) is number l
    top = sum((abs(x)*arb(c2)**j for j, x in enumerate(lam)), arb(0))+tot; assert top < (2*l-arb(c2) if l else 2)
    return lam, tot.upper()

class Mode:
    def __init__(self, H, l, q, wmax):
        self.H, self.l, self.q = H, l, q; self.lam, self.err = spheroidal(l, q, ((H.a*wmax)**2).upper())
        co = [arb(l*(l+1)), -2*H.a*q]+[arb(0)]*(2*len(self.lam)-3)
        for j in range(1, len(self.lam)): co[2*j] = co[2*j]+self.lam[j]*H.a**(2*j)
        self.L = arb_poly(co)
    def block(self, oc, h):
        om = arb_poly([oc, 1]); L = self.L(om); Lc = cut(L); return om, Lc, (self.err+nrm(L-Lc, h)).upper()

# ---------------------------------------------------------------- the equation around x = c
def coeffs(H, q, om, L, c):
    r = H.rp+c; K0 = om*(H.pp+c*(2*H.rp+c))-H.a*q; K1 = 2*r*om; K2 = om; D0 = c*(c+2*H.s); D1 = 2*c+2*H.s
    return [K0*K0-L*D0, 2*K0*K1-L*D1, K1*K1+2*K0*K2-L, 2*K1*K2, K2*K2], D0, D1
def operators(A, D0, D1, nu):
    """mu, eps and eps' + A nu' for a given polynomial nu; complete, no truncation"""
    n = len(nu); dl = lambda p, i: at(p, i+1)*(D0*(i+1)) + at(p, i)*(D1*i) + at(p, i-1)*(i-1)      # (Delta p')_i
    mu = [dl(nu, i)*arb(0.5) for i in range(n+1)]; ep = []
    for i in range(n+4):
        z = dl(mu, i)
        for j in range(5): z = z+A[j]*at(nu, i-j)
        ep.append(z)
    la = []
    for i in range(n+4):
        z = at(ep, i+1)*(i+1)
        for j in range(5): z = z+A[j]*at(nu, i+1-j)*(i+1-j)
        la.append(z)
    return mu, ep, la
def horizon(M, oc, h, bad=None):
    """0 <= x <= 1, nu(0) = 1, f = |K(r_+)|"""
    H = M.H; s = H.s; om, L, dL = M.block(oc, h); A, D0, D1 = coeffs(H, M.q, om, L, arb(0)); A = [A[0]]+A[1:]
    Ar = A if bad is None else [A[0], A[1]*(1-bad)]+A[2:]                                   # control: a wrong equation in the recurrence
    nu = [arb_poly([1])]; mu = [ZERO]
    for i in range(1, NH+8*M.l+1):
        z = nu[i-1]*(s*(i*(i-1)))+mu[i-1]*(i-1)
        for j in range(1, 5): z = z+Ar[j]*at(nu, i-j)*(arb(2*i-j)/i)
        v = cut(-(z*inv(2*A[0]+2*s*s*i*i))); nu.append(v); mu.append((v*(2*s*i)+nu[i-1]*(i-1))*arb(0.5))
    mu, ep, la = operators(A, D0, D1, nu); one = arb(1); assert nrm(mu[0], h) == 0
    f0 = abs(H.pp*arb(oc, h)-H.a*M.q).lower(); assert f0 > 0                                # Psi(0) = A(0) - K(r_+)^2 = 0 (identity)
    S1 = sup(nu, one, h); v = low(nu, arb(0), one, h)
    return [val(nu, one), val(mu, one)], (S1*sup(la, one, h)/(2*s*v*f0)+dL*S1/f0).upper()
def infinity(M, oc, h, R0):
    """nu = u^2 n(u), u = 1/r; residual  2 B n' + B' n - u^2 (D mu')' = 0  with A = B/u^4, D = 1-2u+a^2u^2, mu = -D nu_u/2;  Psi_u = n * residual"""
    a, q = M.H.a, M.q; om, L, dL = M.block(oc, h); a2 = a*a; g = om*a2-a*q
    b = [om*om, ZERO, 2*om*g-L, 2*L, g*g-L*a2]; res = [ZERO]*(NU+6); n = []; w2 = inv(2*b[0])
    for j in range(NU+1):
        v = arb_poly([1]) if j == 0 else cut(-(res[j-1]*w2)*(arb(1)/j)); n.append(v)
        for m in (0, 2, 3, 4):
            if j+m >= 1: res[j+m-1] = res[j+m-1]+b[m]*v*(2*j+m)
        gm = [arb(j+1), arb(-4*j-6), a2*(2*j+4)+4*(j+2), -2*a2*(2*j+5), a2*a2*(j+3)]
        for m in range(5): res[j+m+1] = res[j+m+1]+v*(gm[m]*(j+m)*(j+2)/2)
    assert nrm(res[0], h) == 0 and nrm(n[0]-1, h) == 0
    u = 1/arb(R0); D = 1-2*u; o0 = arb(oc-h); N1 = sup(n, u, h); v = (2-N1).lower(); assert v > 0
    z = arb(0)
    for i in range(1, len(res)): z = z+nrm(res[i], h)*u**i/(i*(i+1))
    eta = N1*z/(D*v*o0)+dL*N1*u/o0; D = D+a2*u*u; Du = -2+2*a2*u
    n0 = val(n, u); n1 = val([p*i for i, p in enumerate(n)][1:], u); n2 = val([p*(i*(i-1)) for i, p in enumerate(n)][2:], u)
    e = n0*(2*u)+n1*(u*u); mu = -(e*D)*arb(0.5); m1 = -(e*Du+(n0*2+n1*(4*u)+n2*(u*u))*D)*arb(0.5)
    B = b[0]+b[2]*u**2+b[3]*u**3+b[4]*u**4
    return [n0*(u*u), mu, -(m1*D)+B*n0*(1/u**2)], eta.upper()
def step(M, blk, h, c, T, st, f, o0, o1, nt):
    """a Taylor step from x = c to c - T; f: the constant as a polynomial in delta, o0 <= f <= o1"""
    om, L, dL = blk; A, D0, D1 = coeffs(M.H, M.q, om, L, c); nu, mu, ep = [[cut(p)] for p in st]
    for i in range(nt):
        z = ep[i]-mu[i]*(D1*i)-at(mu, i-1)*(i-1); w = 1/(D0*(i+1))
        for j in range(5): z = z-A[j]*at(nu, i-j)
        nu.append(cut((2*mu[i]-nu[i]*(D1*i)-at(nu, i-1)*(i-1))*w)); mu.append(cut(z*w)); z = ZERO
        for j in range(5): z = z-A[j]*at(nu, i+1-j)*(i+1-j)
        ep.append(cut(z*(arb(1)/(i+1))))
    mu, ep, la = operators(A, D0, D1, nu); xl = c-T; Nn = sup(nu, T, h); Nm = sup(mu, T, h)
    P = nrm(nu[0]*ep[0]-mu[0]*mu[0]-f*f, h)+T*Nn*sup(la, T, h); v = low(nu, -T, arb(0), h); Dm = xl*(xl+2*M.H.s)
    p, r = nrm(nu[0]-st[0], h), nrm(mu[0]-st[1], h); v1 = (v-p).lower(); assert v1 > 0      # change at the common end point
    eta = (Nn+p)/o0*(r/v1+(Nm+r+o1)*p/v1**2)+T*P/(Dm*v*o0)+dL*Nn*T/o0
    return [val(x, -T) for x in (nu, mu, ep)], eta.upper()
def right(M, oc, h, kap):
    """nu = |R_+|^2 at x = 1, times (omega/omega_c)^(2l) (this factor changes no point of the half plane)"""
    l = M.l; H = M.H
    while True:
        R0 = max(12.0, math.ceil(16*kap/float(oc-h))/16.0)
        try:
            st, eta = infinity(M, oc, h, R0)
            if eta < 1e-9: break
        except AssertionError: pass
        kap *= 1.2
        if kap > 400: raise ArithmeticError("no start radius")
    blk = M.block(oc, h); om = blk[0]; s = arb_poly([1])
    for i in range(2*l): s = s*(om*(1/oc))
    f = om*s; o0 = ((oc-h)*(1-h/oc)**(2*l)).lower(); o1 = ((oc+h)*(1+h/oc)**(2*l)).upper(); st = [p*s for p in st]
    x0 = arb(R0)-H.rp; X = float(x0); n = max(1, math.ceil(math.log(X)/math.log(1.5)))
    pts = [x0]+[arb(X**(1-i/n)) for i in range(1, n)]+[arb(1)]
    for c, d in zip(pts[:-1], pts[1:]): st, e = step(M, blk, h, c, c-d, st, f, o0, o1, NT+5*l); eta = (eta+e).upper()
    return st, eta, f, kap, R0

# ---------------------------------------------------------------- one block of frequencies
def bosey(y):               # y/(e^y - 1), analytic at 0
    if isinstance(y, arb): y = acb(y); return bosey(y).real
    if abs(y).lower() > 0.5: return y/(y.exp()-1)
    return 1/y.hypgeom_1f1(1, 2)
class Block:
    def __init__(self, M, a, b, kap, bad=None):
        self.M = M; self.oc = (arb(a)+arb(b))/2; self.h = (arb(b)-arb(a))/2; assert self.oc.is_exact() and self.h.is_exact()
        self.lf, e1 = horizon(M, self.oc, self.h, bad); st, e2, self.f2, self.kap, self.R0 = right(M, self.oc, self.h, kap); self.rt = st[:2]
        self.parts = (float(e1), float(e2)); self.eta = (e1+e2).upper(); self.neg = (M.H.pp*arb(b)-M.H.a*M.q) < 0
        if self.neg:        # |Gamma| = 1/sinh^2(d/2): needs |Gamma| <= 0.1, then coth(d/2) <= 1.1
            assert self.eta < 0.01
            for i in range(16): assert abs(self.gam(arb(self.h*(2*i-15)/16, (self.h/16).upper()))[0]) < 0.1
        else: assert (M.H.pp*arb(a)-M.H.a*M.q) > 0
        self.fac = arb(1, ((self.eta*arb(1.1)).exp()-1).upper())
    def gam(self, z):       # Gamma/K, K = p_+ k, and K of the approximate solutions
        H = self.M.H; w = z+self.oc; e = self.f2(z); K = w*H.pp-H.a*self.M.q; a, b = [p(z) for p in self.lf]; c, d = [p(z) for p in self.rt]
        C = b*c-d*a; S = e*a+K*c; g = 4*e*a*c/(C*C+S*S); return g*K, g, K, w
    def point(self, z): return self.gam(z)[0]*self.fac
    def integrals(self):    # of omega P and of P, P = Gamma/(e^(2 pi k/kappa) - 1), 2 pi k/kappa = 2 pi K/s
        c = 2*PI/self.M.H.s
        def fJ(z, _): G, g, K, w = self.gam(z); return g*bosey(K*c)/c
        def fE(z, _): G, g, K, w = self.gam(z); return w*g*bosey(K*c)/c
        go = lambda f: acb.integral(f, acb(-self.h), acb(self.h), rel_tol=arb("1e-9"), abs_tol=arb("1e-40")).real*self.fac
        return go(fE), go(fJ)

# ---------------------------------------------------------------- crude bounds: |Gamma| <= 4 |k| omega/(n_- n_+ P^2)
def hull(x, y): return x.union(y)
def shape(H, L, q, om, u, v0f):
    """(X, Y) for the cell u of 1/r (L, q, om, u balls): with W = -omega^2 + u^2 w(u) the function W decreases in r where X > 0 and increases
    where X < 0, and it is convex in r_* where Y > 0"""
    a = H.a; a2 = a*a; U = arb_series([u, 1], prec=3); U2 = U*U; q1 = 1+a2*U2; Dh = (1-2*U+a2*U2)/q1
    v0 = U*(2+a2*U-4*a2*U2+a2*a2*U2*U)/(q1*q1); w = Dh/q1*(L+v0*v0f)+2*a*om*q/q1-a2*q*q*U2/(q1*q1)
    X = 2*w+U*w.derivative(); Z = Dh*X; Y = 3*Z+U*Z.derivative()
    return X[0], Y[0]
def chain(H, Ll, Lu, q0, q1, w0, w1, rm, env=False, v0=True):
    """lower bounds (acc_-, rho_-, acc_+, rho_+) at r = rm for all frequencies in [w0, w1] and azimuthal numbers in [q0, q1]:
    |Psi_-| >= exp(acc_-), (ln |Psi_-|)' >= rho_-, and the same for Psi_+ with the inward derivative.
    Lambda + 2 a omega q lies in [Ll, Lu + (a omega)^2]. None if the shape of W on which this rests is not verified."""
    a = H.a; c1 = 1/(2*H.kap); c2 = 2*H.rm/(2*H.s); rs = lambda r: r+c1*(r-H.rp).log()-c2*(r-H.rm).log()
    Qs = (arb(q0), arb(q1)); Ws = (arb(w0), arb(w1)); q = hull(*Qs); om = hull(*Ws)
    Lm = min((arb(Ll)-2*a*w*t).lower() for w in Ws for t in Qs); assert Lm >= 0; L = hull(arb(Ll), arb(Lu)+(a*Ws[1])**2)-2*a*om*q; f = arb(1) if v0 else hull(arb(0), arb(1))
    p = lambda r: r*r+a*a; V = lambda r: (r-H.rp)*(r-H.rm)/p(r)**2
    def low0(r):                                                                            # lower bound of v_0 on a cell
        D = (r-H.rp)*(r-H.rm); z = (a*a*D+2*r*(r*r-a*a))/p(r)**2; return max(z.lower(), arb(0))
    def go(rr, kk, left):
        Ks = []; ys = []; us = []
        for r1, r2 in zip(rr[:-1], rr[1:]):
            lo, hi = (r1, r2) if left else (r2, r1); k2 = max((abs(w-t*a/p(r))**2).upper() for w in Ws for t in Qs for r in (lo, hi))
            Vm = min(V(lo).lower(), V(hi).lower()); Ks.append((Vm*(Lm+(low0(hull(lo, hi)) if v0 else 0))-k2).lower())
            ys.append(abs(rs(hi)-rs(lo))); us.append(hull(1/hi, 1/lo))
        if env:                                                                             # replace K by its non-decreasing envelope from below
            for i in range(len(Ks)-2, -1, -1): Ks[i] = min(Ks[i], Ks[i+1])
        def ask(u):                                                                         # W monotone towards the barrier; and convex
            X, Y = shape(H, L, q, om, u, f); m = bool(-X > 0) if left else bool(X > 0); return m, m and bool(Y > 0)
        mono, conv = ask(hull(1/rr[0], 1/H.rp) if left else hull(arb(0), 1/rr[0]))
        if not mono: return None
        acc = arb(0); rho = arb(0) if conv else -kk
        for K, y, u in zip(Ks, ys, us):
            K = (K-arb(2)**-60).lower()                                                     # never exactly 0
            if mono:
                m, c = ask(u); mono = m; conv = conv and c
            fl = arb(0) if conv else (-kk).lower() if mono else None; good = False          # floor for rho at the end of the cell
            if env and fl is None and rho <= 0: return None                                 # the comparison for larger l needs K >= rho^2 here
            if K > 0 or not env:                                                            # comparison with b'' = K b, b(0) = 1, b'(0) = rho
                k = abs(K).sqrt(); z = k*y
                if K > 0: ch, sh, k2 = z.cosh(), z.sinh(), k
                elif z < 1.5: ch, sh, k2 = z.cos(), z.sin(), -k
                else: ch = arb(-1)
                c = ch+rho/k*sh if ch > 0 and k > 0 else ch
                if c > 0:
                    good = True; acc = (acc+c.log()).lower(); rho = ((k2*sh+rho*ch)/c).lower()
                    if fl is not None: rho = max(rho, fl)
                    if acc < 0 and mono: acc = arb(0)
            if not good:
                if fl is None: return None
                acc = arb(0); rho = fl
        return acc, rho
    d = (rm-H.rp); n = 60; kk = max(abs(w-t*H.Om).upper() for w in Ws for t in Qs)
    A = go([H.rp+d*arb(1.13**(-i)) for i in range(n, 0, -1)]+[rm], kk, True)
    if A is None: return None
    R = max(12.0, 1.3*math.sqrt(max(float(Lm), 1.0))/max(float(arb(w1)), 1e-9)); m = max(40, int(20*math.log(R/2)))
    B = go([arb(R)]+[arb(float(rm)*(R/float(rm))**(i/m)) for i in range(m-1, 0, -1)]+[rm], Ws[1], False)
    if B is None: return None
    return A[0], A[1], B[0], B[1]
RMS = (2.75, 2.4, 3.2, 2.1)
def crude(H, Ll, Lu, q0, q1, w0, w1, v0=True, env=False):
    """(E, P): n_- n_+ >= exp(E) and (ln |Psi_-|)' + (ln |Psi_+|)' >= P > 0 at one radius; the radius hardly matters, the first that works is taken"""
    for r in RMS:
        z = chain(H, Ll, Lu, q0, q1, w0, w1, arb(r), env, v0)
        if z is not None and (z[1]+z[3]) > 0: return (2*(z[0]+z[2])).lower(), (z[1]+z[3]).lower()
    return None
def outside_mode(H, l, q, w0, w1, cells):
    """bound of the integral over [w0, w1] of |2 a omega - q| P/(2 pi), on equal cells"""
    pts = [w0+(w1-w0)*i/cells for i in range(cells)]+[w1]; tot = arb(0); L = l*(l+1)
    for lo, hi in zip(pts[:-1], pts[1:]):
        A, B = arb(lo), arb(hi); y = 2*PI*(A-q*H.Om)/H.kap; best = 1/(y.exp()-1) if y > 0 else None
        if best is None or best > 1e-9:
            c = crude(H, L, L, q, q, lo, hi)
            if c: b = 4*B/(c[0].exp()*c[1]**2)*H.kap/(2*PI)*bosey(arb(y.lower())); best = b if best is None or b.upper() < best.upper() else best
        if best is None: raise ArithmeticError("no bound for l %d q %d [%g, %g]" % (l, q, lo, hi))
        tot = tot+(B-A)*max(abs(2*H.a*A-q).upper(), abs(2*H.a*B-q).upper())*best/(2*PI)
    return tot.upper()
def above(H, q, w):         # bound of the integral over (w, oo), Gamma <= 1
    b = 2*PI/H.kap; y = b*(arb(w)-q*H.Om); assert y > 1; z = (-y).exp()
    return (z/b*(2*H.a*(arb(w)+1/b)+abs(q))/(1-z)/(2*PI)).upper()
TS = [-1.0, -0.5, -0.25, -0.125, -0.0625, 0.0]+[i/16 for i in range(1, 17)]
def large(H, l0, nw=16, top=0.125):
    """bound of the sum over all l >= l0, |q| <= l, of the integrals over all omega > 0: cells in t = q/l and omega/l, divided again where needed"""
    a = H.a; l = arb(l0); b = 2*PI/H.kap
    def cell(t0, t1, lo, hi, depth):
        y = (b*(arb(lo)-arb(t1)*H.Om)).lower(); wt = 2*a*arb(hi)+max(abs(t0), abs(t1)); best = None
        cnt = (l*(arb(t1)-arb(t0))+1)*l*(arb(hi)-arb(lo))*l*wt/(2*PI)                       # at most l (t1-t0) + 1 values of q
        if y > 0:           # Gamma <= 1
            g = ((l+1)/l)**3*(-y).exp()
            if g < 1: best = cnt*(-y*l).exp()/(1-(-y*l).exp())/(1-g)
        if best is None or best > 1e-13:
            c = crude(H, l0*l0, l0*l0+l0, l0*arb(t0), l0*arb(t1), l0*arb(lo), l0*arb(hi), v0=False, env=True)
            if c:           # the exponent grows at least like l (Lemma)
                r = c[0]/l0+max(y, arb(0)); g = ((l+1)/l)**4*(-r).exp()
                if g < 1:
                    z = cnt*4*arb(hi)*l0/(c[1]**2)*(1+l*abs(y))/b*(-r*l).exp()/(1-g); best = z if best is None or z.upper() < best.upper() else best
        if depth < 6 and (best is None or best > 1e-11):
            tm, wm = (t0+t1)/2, (lo+hi)/2; return sum((cell(x, y1, p, r1, depth+1) for x, y1 in ((t0, tm), (tm, t1)) for p, r1 in ((lo, wm), (wm, hi))), arb(0))
        if best is None: raise ArithmeticError("large l: no bound for t in [%g, %g], omega/l in [%g, %g]" % (t0, t1, lo, hi))
        return best
    tot = arb(0)
    for t0, t1 in zip(TS[:-1], TS[1:]):
        Wt = dy(max(float(H.Om)*t1, 0.0)+top)
        for j in range(nw): tot = tot+cell(t0, t1, Wt*j/nw, Wt*(j+1)/nw, 0)
        y = b*(arb(Wt)-arb(t1)*H.Om); g = ((l+1)/l)**3*(-y).exp(); assert y > 0 and g < 1   # omega/l >= Wt: Gamma <= 1
        tot = tot+(l*(arb(t1)-arb(t0))+1)*(-y*l).exp()/b*l*(2*a*(arb(Wt)+1/b)+1)/(1-(-y*l).exp())/(1-g)/(2*PI)
    return tot.upper()

# ---------------------------------------------------------------- the sum
K0 = 2.0**-14               # half width of the interval around omega = q Omega that is left to the crude bound
def cells(a, b, l):
    r = 0.22 if l <= 2 else 0.18; pts = [a]
    while pts[-1] < b:
        s = min(r*pts[-1], 0.06); pts.append(b if pts[-1]+1.4*s >= b else pts[-1]+s)
    return pts
def window(H, l, q, verbose=False):
    """encloses the integrals of omega P and P over [wmin, wmax] without a small interval around q Omega, and bounds the rest"""
    wmin = {0: 2.0**-16, 1: 2.0**-6, 2: 2.0**-5, 3: 2.0**-3, 4: 0.25, 5: 0.5, 6: 0.8125}[l]; th = float(H.Om)*q; wmax = dy(max(th, 0)+0.65); M = Mode(H, l, q, wmax)
    parts = [(wmin, wmax)] if th <= wmin/2 else [(wmin, dy(th-K0)), (dy(th+K0), wmax)]
    E = arb(0); J = arb(0); em = 0.0; nb = 0; kap = 9.0+2*l
    for a, b in parts:
        pts = cells(a, b, l)
        for p, r in zip(pts[:-1], pts[1:]):
            B = Block(M, p, r, kap); kap = max(9.0, B.kap/1.2); e, j = B.integrals(); E = E+e; J = J+j; em = max(em, float(B.eta)); nb += 1
    below = outside_mode(H, l, q, 0.0, wmin, 4) if l else 2*H.a*wmin*H.kap/(4*PI*PI)      # l = 0: Gamma <= 1, y/(e^y-1) <= 1
    rest = below+above(H, q, wmax)
    if len(parts) == 2: rest = rest+outside_mode(H, l, q, parts[0][1], parts[1][0], 1)
    if verbose: print("    l %d q %2d: omega P %s  P %s  rest %.1e  blocks %d, error bound %.1e" % (l, q, (E/(2*PI)).str(8), (J/(2*PI)).str(8), float(rest.upper()), nb, em), flush=True)
    return E/(2*PI), J/(2*PI), rest.upper()
def g1(num, den, lw=3, extra=((4, 3), (4, 4), (5, 4), (5, 5), (6, 5), (6, 6)), lc=20, verbose=True):
    """bounds for 2 alpha e - j at alpha = num/den: windows for l <= lw and for the pairs (l, q) in extra, crude bounds for the rest"""
    H = Hole(num, den); t = time.time(); E = arb(0); J = arb(0); R = arb(0)
    for l, q in [(l, q) for l in range(lw+1) for q in range(-l, l+1)]+list(extra):
        e, j, r = window(H, l, q, verbose); E = E+e; J = J+q*j; R = R+r
    g = 2*H.a*E-J; t1 = time.time(); C = arb(0)
    for l in range(lw+1, lc+1):
        c = arb(0)
        for q in range(-l, l+1):
            if (l, q) in extra: continue
            w = dy(max(float(H.Om)*q, 0)+0.75); d = outside_mode(H, l, q, 0.0, w, 44)+above(H, q, w); c = c+d
            if verbose and d.upper() > 1e-8: print("    l %d q %d: at most %.1e" % (l, q, float(d.upper())), flush=True)
        if verbose and (l < 9 or l == lc): print("    l %d: at most %.2e (crude bound)" % (l, float(c.upper())), flush=True)
        C = C+c
    T = large(H, lc+1); tot = (R+C+T).upper(); lo = (g-tot).lower(); hi = (g+tot).upper()
    if verbose: print("    outside of the windows %.1e, other modes with l <= %d %.1e, l > %d %.1e; time %.0f s + %.0f s" % (float(R.upper()), lc, float(C.upper()), lc, float(T), t1-t, time.time()-t1))
    print("  alpha = %d/%d: %s < 2 alpha e - j < %s   (windows alone: e %s, j %s)" % (num, den, lo.str(5, radius=False), hi.str(5, radius=False), E.str(7), J.str(7)), flush=True)
    return lo, hi, E, J
def controls():
    ok = True; H = Hole(3, 5)
    def rep(name, good):
        nonlocal ok; ok = ok and bool(good); print(("OK     " if good else "FAILED ")+name, flush=True)
    M = Mode(H, 1, 1, 1.0); B = Block(M, 0.1875, 0.2125, 11.0); z = arb("0.2")-B.oc; g = B.point(z); print("  alpha = 3/5: Gamma_11(0.2) =", g.str(12))
    rep("Gamma_11(0.2) agrees with 0.0015664826 of the floating point program kerr_flux.py", abs(g/arb("0.0015664826")-1).upper() < 1e-6)
    rep("control: a value larger by 0.01 per cent is excluded", not g.overlaps(arb("0.0015666392")))
    B2 = Block(M, 0.1875, 0.2125, 17.0); rep("another start radius (%.0f, %.0f): the enclosures overlap" % (B.R0, B2.R0), B2.R0 > B.R0 and g.overlaps(B2.point(z)))
    B3 = Block(M, 0.1875, 0.2125, 11.0, bad=arb("1e-6"))
    rep("control: an equation wrong by 1e-6 in the recurrence is noticed (error bound %.1e instead of %.1e)" % (float(B3.eta), float(B.eta)), B3.eta > 10*B.eta and B3.eta > 1e-7)
    rep("and the larger error bound still covers the right value", B3.point(z).overlaps(g))
    good = True
    for l, q, w in ((1, 1, 0.09375), (2, 2, 0.25), (3, 3, 0.40625), (3, 2, 0.4375), (4, 4, 0.75), (2, -1, 0.25)):
        C = Block(Mode(H, l, q, 1.4), w, w+2.0**-7, 9.0+2*l); t = abs(C.point(-C.h)); c = crude(H, l*(l+1), l*(l+1), q, q, w, w)
        b = 4*abs(arb(w)-q*H.Om)*w/(c[0].exp()*c[1]**2); good = good and b.lower() > t.upper(); print("  l %d q %2d omega %.5f: |Gamma| = %s, crude bound %.2e" % (l, q, w, t.str(6), float(b)))
    rep("the crude bound lies above the enclosure in all six cases", good)
    lam, e = spheroidal(2, 2, arb("0.36")); x = arb(0)
    for y in reversed(lam): x = x*arb("0.36")+y
    rep("eigenvalue l = q = 2 at a omega = 0.6 lies in 6 - 2.4 + (0, 0.36), error bound %.0e" % float(e), 0 < x and x < arb("0.36") and e < 1e-12)
    return ok
if __name__ == "__main__":
    if len(sys.argv) >= 3:
        n, d = sys.argv[1].split("/"); g1(int(n), int(d), int(sys.argv[2])); sys.exit(0)
    t = time.time(); ok = controls(); lo1, hi1, E1, J1 = g1(11, 20, verbose=False); lo2, hi2, E2, J2 = g1(14, 25, verbose=False)
    good = ok and lo1 > arb("3e-7") and hi2 < arb("-2e-7"); near = abs(E1/arb("6.9713e-5")-1) < 0.001 and abs(J1/arb("0.55")/arb("1.3803e-4")-1) < 0.002 and abs(E2/arb("6.9682e-5")-1) < 0.001 and abs(J2/arb("0.56")/arb("1.4021e-4")-1) < 0.002
    print(("OK     " if near else "FAILED ")+"e and j agree with the values for l <= 3 of the floating point program kerr_flux.py within 0.2 per cent"); good = good and near
    print("  2 alpha e - j > 3e-7 at alpha = 11/20 and < -2e-7 at alpha = 14/25; time %.0f s" % (time.time()-t) if good else "  not proved")
    print("RESULT ALL CHECKS PASSED" if good else "RESULT FAILED"); sys.exit(0 if good else 1)
