#!/usr/bin/env python3
"""Exact checks (rational numbers, no rounding) of the formulas used in the proofs, at many random rational points, each with a control that must fail.
Derivatives are computed with truncated power series in one variable t with rational coefficients. No other package is needed."""
from fractions import Fraction as Q
import random
random.seed(7); N = 5
class S:                        # power series in t up to t^(N-1)
    def __init__(s, c): s.c = (list(c)+[Q(0)]*N)[:N]
    @staticmethod
    def of(x): return x if isinstance(x, S) else S([Q(x)])
    def __add__(s, o): o = S.of(o); return S([a+b for a, b in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return S([-a for a in s.c])
    def __sub__(s, o): return s+(-S.of(o))
    def __rsub__(s, o): return S.of(o)-s
    def __mul__(s, o): o = S.of(o); return S([sum(s.c[i]*o.c[n-i] for i in range(n+1)) for n in range(N)])
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = S.of(o); r = []
        for n in range(N): r.append((s.c[n]-sum(o.c[i]*r[n-i] for i in range(1, n+1)))/o.c[0])
        return S(r)
    def __rtruediv__(s, o): return S.of(o)/s
    def d(s): return S([(i+1)*s.c[i+1] for i in range(N-1)])      # exact below the top order
ok = True
def rnd(lo=1, hi=9): return Q(random.randint(lo*7, hi*7), 7)+Q(random.randint(1, 50), 151)
def check(name, f, n=25):
    """f(wrong) returns (left, right); they must agree for wrong = 0 and disagree for wrong = 1 (control)"""
    global ok; good = all(l == r for l, r in (f(0) for _ in range(n))); bad = any(l != r for l, r in (f(1) for _ in range(n)))
    ok = ok and good and bad; print(("OK     " if good and bad else "FAILED ")+name+("" if bad else "  (control did not fail)"), flush=True)
def geo(m=None, a=None, r=None):
    m = m or rnd(); a = a or m*Q(random.randint(1, 98), 99); r0 = r or 2*m+rnd(); r = S([r0, 1]); return m, a, r, r*r+a*a, r*r-2*m*r+a*a
def triple():                   # a, s = sqrt(1-a^2) rational
    u = Q(random.randint(1, 40), 41); return 2*u/(1+u*u), (1-u*u)/(1+u*u)

def f(w):                       # V_0 = sqrt(p)''/sqrt(p) with ' = (Delta/p) d/dr
    m, a, r, p, D = geo(); star = lambda x: D/p*x.d(); L = star(p)/p*Q(1, 2); V0 = L*L+star(L); v0 = (2*m*r*r*r+a*a*r*r-(4+w)*m*a*a*r+a**4)/(p*p); return V0.c[0], (D/(p*p)*v0).c[0]
check("zero order term v_0 of the radial equation", f)
def f(w):
    m, a, r, p, D = geo(); om, q = rnd(), Q(random.randint(-6, 6)) or Q(2); K = om*p-a*q; n = r*r*r-3*m*r*r+a*a*r+(1+w)*m*a*a; return (K*K/D).d().c[0], (2*K*(om*n+a*q*(r-m))/(D*D)).c[0]
check("(K^2/Delta)_r", f)
def f(w):
    m, a, r, p, D = geo(); n = r*r*r-3*m*r*r+a*a*r+m*a*a; return (D/(p*p)).d().c[0], (-(2+w)*n/(p*p*p)).c[0]
check("V_r = -2N/p^3", f)
def f(w):                       # L(r) = -N/(r-m) and L(r_+) = 2 m r_+ = a/Omega
    a, s = triple(); rp = 1+s; r = rnd(2); x = r-1; n = r**3-3*r*r+a*a*r+a*a; L = lambda x: 3-a*a+2*(1-a*a)/x-(1+w)*x*x; return (L(x), L(s)), (-n/x, 2*rp)
check("trapped radius: L(r) and L(r_+) = a/Omega", f)
def f(w):                       # identity (3.2), real functions as random series, ' = d/dt
    F, g, W, P = [S([rnd()*random.choice((1, -1)) for _ in range(N)]) for _ in range(4)]; h = F.d()+g; H = P.d().d()-W*P; P1 = P.d()
    B = F*P1*P1-F*W*P*P+h*P1*P-h.d()*Q(1, 2)*P*P; l = (2*F.d()+g)*P1*P1+(g*W-F*W.d())*P*P-h.d().d()*Q(1, 2+w)*P*P; return l.c[0], (B.d()-H*(2*F*P1+h*P)).c[0]
check("multiplier identity", f)
def f(w):                       # (3.3): g W - F W' with g = 2 F k'/k, W = V Lam - k^2
    F, V, k = [S([rnd() for _ in range(N)]) for _ in range(3)]; Lam = rnd(); W = V*Lam-k*k; g = 2*F*k.d()/k; lc = k*k/V; return (g*W-F*W.d()).c[0], (Lam*F*V*lc.d()/lc).c[0]+w
check("choice of g that is good for every Lambda", f)
def f(w):                       # one packet: k at one direction, k_0 at another, eps_1 term
    F, V, k0, kk = [S([rnd() for _ in range(N)]) for _ in range(4)]; Lam, e1 = rnd(), Q(1, 7); k = kk; ln = 2*k0.d()/k0-V.d()/V; g = 2*F*k0.d()/k0-e1*V*F*ln; W = V*Lam-k*k
    r = (1-e1*V)*Lam*F*V*ln+e1*V*F*ln*k*k+2*F*k*(k.d()*k0-k*k0.d())/k0*(1+w); return (g*W-F*W.d()).c[0], r.c[0]
check("bulk of a packet", f)
def f(w):                       # near the horizon: K/(p kappa) and V/kappa^2 in y = (r-r_+)/s
    a, s = triple(); rp = 1+s; pp = 2*rp; kap = s/pp; Om = a/pp; y = rnd(); kh = rnd(); q = Q(random.randint(1, 6)); r = rp+s*y; p = r*r+a*a; D = r*r-2*r+a*a; om = kh*kap+q*Om; vp = p/pp
    return (D/(p*p)/kap**2, (om*p-a*q)/(p*kap)), (y*(y+2)/vp**2, (kh*vp+q*Om*(2*rp+(1+w)*s*y)*y)/vp)
check("near-horizon form of the radial function", f)
def f(w):                       # logarithmic derivative used for the monotonicity
    a, s = triple(); rp = 1+s; x = S([rnd(), 1]); r = rp+x; D = x*(x+2*s); l = 4*r/(x*(r+rp))-D.d()/D; return l.c[0], (2/(r+rp)+(2+w)*s/(x*(x+2*s))).c[0]
check("4r/(x(r+r_+)) - Delta_r/Delta", f)
def f(w):                       # a = m = 1: derivative of v_0
    r = S([1+rnd(), 1]); v0 = (2*r*r*r+r*r-4*r+1)/((r*r+1)*(r*r+1)); return v0.d().c[0], (-2*(r*r-2*r-1)*(r*r+(3+w)*r-2)/((r*r+1)*(r*r+1)*(r*r+1))).c[0]
check("v_0' for a = m", f)
def f(w):                       # norm of d_t + w d_phi
    m, a, r, p, D = geo(); r, p, D = r.c[0], p.c[0], D.c[0]; z = Q(random.randint(1, 40), 41); Sg = r*r+a*a*(1-z); gtt = -(1-2*m*r/Sg); gtp = -2*m*a*r*z/Sg; gpp = (p*p-D*a*a*z)*z/Sg; o = a/p
    return gtt+2*o*gtp+o*o*gpp, -(D/Sg)*(1-a*a*z*(1+w)/p)**2
check("norm of d_t + a/(r^2+a^2) d_phi", f)
def f(w):                       # first law for A = 8 pi m r_+, kappa = s/(2 r_+), at m = 1  (A/(8 pi) = m^2+sqrt(m^4-J^2))
    a, s = triple(); rp = 1+s; kap = s/(2*rp); Om = a/(2*rp); return (2+2/s, -a/s), (1/kap, -Om/kap*(1+w))
check("first law", f)
def f(w):                       # nu = u^2 n at infinity: 2 B n' + B' n - u^2 (D mu')' = u^2 (eps_u + A nu_u)
    a = Q(random.randint(1, 98), 99); om, q, Lam = rnd(), Q(random.randint(-5, 5)), rnd(); u = S([Q(random.randint(1, 30), 97), 1]); n = S([rnd() for _ in range(N)]); D = 1-2*u+a*a*u*u
    g = om*a*a-a*q; B = (om+g*u*u)*(om+g*u*u)-Lam*u*u*D; nu = u*u*n; mu = -(D*nu.d())*Q(1, 2); ep = -(D*mu.d())+B*nu/(u*u*u*u); l = (ep.d()+B/(u*u*u*u)*nu.d())*u*u
    return l.c[0], (2*B*n.d()+B.d()*n-(1+w)*u*u*(D*mu.d()).d()).c[0]
check("residual of the series at infinity (interval program)", f)
def f(w):                       # Psi' = nu (eps' + A nu') for mu = Delta nu'/2, eps = Delta mu' + A nu, Psi = nu eps - mu^2
    D, A, nu = [S([rnd() for _ in range(N)]) for _ in range(3)]; mu = D*nu.d()*Q(1, 2); ep = D*mu.d()+A*nu; return (nu*ep-mu*mu).d().c[0], (nu*(ep.d()+A*nu.d()*(1+w))).c[0]
check("derivative of the defect Psi (interval program)", f)
# commutator of x^2 d/dx with the projection to positive frequencies, F = 1/(x^2+1)^2, Gaussian rationals
class G:
    def __init__(s, a, b=0): s.a, s.b = Q(a), Q(b)
    def __add__(s, o): return G(s.a+o.a, s.b+o.b)
    def __mul__(s, o): return G(s.a*o.a-s.b*o.b, s.a*o.b+s.b*o.a)
    def inv(s): n = s.a**2+s.b**2; return G(s.a/n, -s.b/n)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
def poly(c, z):
    r = G(0)
    for x in reversed(c): r = r*z+x
    return r
def lower(num, k):              # principal part at x = -i of num(x)/((x-i)^k (x+i)^k): coefficients of (x+i)^(-j), j = 1..k
    z = G(0, -1); c = []; der = list(num)
    for i in range(k):          # Taylor coefficients of num at -i
        f = 1
        for t in range(1, i+1): f *= t
        c.append(poly(der, z)*G(Q(1, f))); der = [der[t]*G(t) for t in range(1, len(der))] or [G(0)]
    b = []; base = G(0, -2).inv(); pw = G(1); co = Q(1)              # (x-i)^(-k) = (-2i + y)^(-k)
    for _ in range(k): pw = pw*base
    for i in range(k): b.append(pw*G(co)); pw = pw*base; co = co*Q(-(k+i), i+1)
    t = []
    for i in range(k):
        s = G(0)
        for j in range(i+1): s = s+c[j]*b[i-j]
        t.append(s)
    return {k-i: t[i] for i in range(k)}
def f(w):
    x = G(rnd()*random.choice((1, -1))); y = (x+G(0, 1)).inv(); P = lower([G(1)], 2); R = lower([G(0), G(0), G(0), G(-4)], 3)   # x^2 F' = -4 x^3/(x^2+1)^3
    lhs = (P[1]*G(-1)*y*y+P[2]*G(-2)*y*y*y)*x*x; rhs = R[1]*y+R[2]*y*y+R[3]*y*y*y+G(0, -Q(1, 4+w)); return lhs, rhs       # (1/2 pi i) int F = 1/(4i)
check("commutator of V^2 d/dV with the projection = (1/2 pi i) integral of F", f)
# the slices: d sigma is time-like for r >= m near the hole and in the region where the two pieces are joined
def slices(shift):
    worst = Q(-100)
    for i in range(1, 100, 7):
        a = Q(i, 100)
        for t in range(0, 11):
            z = Q(t, 10)
            for n in range(0, 61):
                r = 1+Q(n, 6); p = r*r+a*a; D = r*r-2*r+a*a; H = (a*a+1)/p; worst = max(worst, D*H*H-2*p*H+a*a*z+shift)
            for n in range(0, 21):                                   # 10 <= r <= 15: h_r between the two values, end points are enough
                r = 10+Q(n, 4); p = r*r+a*a; D = r*r-2*r+a*a
                for hr in (p/D-(a*a+1)/p, -p/D+8/(r*r)): worst = max(worst, -(p*p/D-a*a*z)+D*hr*hr+shift)
    return worst
w0 = slices(0); good = w0 < 0 and not slices(3) < 0; ok = ok and good; print(("OK     " if good else "FAILED ")+"d sigma is time-like on the slices (largest value %.3f)" % float(w0))
print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED"); raise SystemExit(0 if ok else 1)
