#!/usr/bin/env python3
"""Checks for the correction of the metric (Sections 9 to 11), in floating point arithmetic, without error bounds. No proof depends on them.
Part 1: operator identities quoted in the proof of Theorem 16 (transport equations of the corrector, conservation of T^dagger eta, Wald's identity),
        at five points of four Kerr metrics, for random Taylor coefficients.
Part 2: an independent test of Theorem 16 without frames and potentials: the ten components of h are polynomials times smooth tensors, and |DG[h] - S| is
        minimised (least squares). Region from inside the horizon to r_+ + 2. Sources: stress tensors of scalar fields that are smooth at the horizon, and
        the Einstein tensors of Kerr metrics with slowly changing m and a.
Part 3: the same on the whole region r_in <= r < infinity, for sources that decay (Theorem 16 (b)).
Part 4: Bondi-Sachs metrics (Section 11): which components of the Ricci tensor contain d/du, the wave equation, the Weyl tensor at null infinity while the
        cut moves, and the coefficient in the mass loss formula.
Every part contains controls: wrong statements that must fail. Needs numpy only."""
import sys, numpy as np
from numpy.polynomial import legendre as L
ok = True
def report(name, good, text=''):
    global ok; ok = ok and bool(good); print(('OK     ' if good else 'FAILED ')+name+('  '+text if text else ''), flush=True)
R4 = range(4); m = 1.0

# ------------------------------------------------------------------------------------------------ Part 1
# Taylor series in (r-r0, c-c0) up to total degree N, and first order in a formal parameter (the metric perturbation); c = cos(theta)
N = 5; mask = np.array([[1 if i+j <= N else 0 for j in range(N+1)] for i in range(N+1)])
class J:
    __slots__ = ('c',)
    def __init__(s, c): s.c = c
    @staticmethod
    def const(x): c = np.zeros((2, N+1, N+1), complex); c[0, 0, 0] = x; return J(c)
    def __add__(s, o): return J(s.c+(o if isinstance(o, J) else J.const(o)).c)
    __radd__ = __add__
    def __neg__(s): return J(-s.c)
    def __sub__(s, o): return s+(-o if isinstance(o, J) else J.const(-o))
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, J): return J(s.c*o)
        def conv(a, b):
            z = np.zeros((N+1, N+1), complex)
            for i, j in zip(*np.nonzero(a)): z[i:, j:] += a[i, j]*b[:N+1-i, :N+1-j]
            return z*mask
        return J(np.stack([conv(s.c[0], o.c[0]), conv(s.c[0], o.c[1])+conv(s.c[1], o.c[0])]))
    __rmul__ = __mul__
    def inv(s):
        x = s.c[0, 0, 0]; u = J(s.c/x)-1.0; t = J.const(1.0); p = J.const(1.0)
        for k in range(1, N+3): p = p*u*(-1.0); t = t+p
        return J(t.c/x)
    def __truediv__(s, o): return s*(o.inv() if isinstance(o, J) else 1.0/o)
    def __rtruediv__(s, o): return s.inv()*o
    def d(s, k):                                  # k = 1: d/dr, k = 2: d/dc, k = 0, 3: zero
        r = np.zeros((2, N+1, N+1), complex)
        if k == 1:
            for i in range(N): r[:, i] = s.c[:, i+1]*(i+1)
        elif k == 2:
            for j in range(N): r[:, :, j] = s.c[:, :, j+1]*(j+1)
        return J(r)
    def conj(s): return J(np.conj(s.c))
    def val(s, k=0): return s.c[k, 0, 0]
O0 = J.const(0.0); rng = np.random.default_rng(1)
def ssum(it): return sum(it, J.const(0.0))
def rnd(real=False):
    c = np.zeros((2, N+1, N+1), complex); c[0] = (rng.normal(size=(N+1, N+1))+(0 if real else 1j)*rng.normal(size=(N+1, N+1)))*mask; return J(c)
def sqrtj(f):
    g = J.const(np.sqrt(f.c[0, 0, 0].real))
    for _ in range(5): g = (g+f/g)*0.5
    return g
def inverse(G):
    A = [[G[i][j]+0.0 for j in R4]+[J.const(1.0 if i == j else 0.0) for j in R4] for i in R4]
    for i in R4:
        p = max(range(i, 4), key=lambda k: abs(A[k][i].val())); A[i], A[p] = A[p], A[i]; iv = A[i][i].inv(); A[i] = [x*iv for x in A[i]]
        for k in R4:
            if k != i: f = A[k][i]; A[k] = [x-f*y for x, y in zip(A[k], A[i])]
    return [row[4:] for row in A]
def einstein(G):
    Gi = inverse(G); dG = [[[G[i][j].d(k) for k in R4] for j in R4] for i in R4]
    lw = [[[(dG[i][j][k]+dG[i][k][j]-dG[j][k][i])*0.5 for k in R4] for j in R4] for i in R4]
    Ga = [[[ssum(Gi[i][x]*lw[x][j][k] for x in R4) for k in R4] for j in R4] for i in R4]; tr = [ssum(Ga[x][x][k] for x in R4) for k in R4]
    Ric = [[None]*4 for _ in R4]
    for i in R4:
        for j in range(i, 4):
            t = ssum(Ga[x][i][j].d(x) for x in (1, 2))-tr[i].d(j)+ssum(tr[x]*Ga[x][i][j] for x in R4)
            Ric[i][j] = Ric[j][i] = t-ssum(Ga[x][i][y]*Ga[y][j][x] for x in R4 for y in R4)
    Rs = ssum(Gi[i][j]*Ric[i][j] for i in R4 for j in R4)
    return [[Ric[i][j]-G[i][j]*Rs*0.5 for j in R4] for i in R4], Ga, Gi
def lin(g, h):                                    # linearised Einstein tensor
    e = einstein([[J(np.stack([g[i][j].c[0], h[i][j].c[0]])) for j in R4] for i in R4])[0]
    return [[J(np.stack([e[i][j].c[1], 0*e[i][j].c[1]])) for j in R4] for i in R4]
def con(T, u, w): return ssum(T[i][j]*u[i]*w[j] for i in R4 for j in R4)
def sym(u, w): return [[(u[i]*w[j]+u[j]*w[i])*0.5 for j in R4] for i in R4]
worst, wrong = {}, {}
def note(k, x, ref=1.0): worst[k] = max(worst.get(k, 0), abs(x)/max(abs(ref), 1e-3))
def identities(a, r0, c0):
    r = J.const(r0); r.c[0, 1, 0] = 1; c = J.const(c0); c.c[0, 0, 1] = 1; s2 = 1.0-c*c; s = sqrtj(s2); Sig = r*r+a*a*c*c; Del = r*r-2*m*r+a*a; H = 2*m*r/Sig
    g = [[O0]*4 for _ in R4]                      # ingoing Kerr coordinates (v, r, c, phi)
    def st(i, j, x): g[i][j] = x; g[j][i] = x
    st(0, 0, H-1.0); st(0, 1, J.const(1.0)); st(2, 2, Sig/s2); st(3, 3, s2*((r*r+a*a)+H*(a*a)*s2)); st(1, 3, s2*(-a)); st(0, 3, H*s2*(-a))
    l = [O0, J.const(-1.0), O0, O0]; n = [(r*r+a*a)/Sig, Del/(2*Sig), O0, a/Sig]; q = 1.0/((r-(1j*a)*c)*np.sqrt(2))
    M = [q*s*(1j*a), O0, q*s*(-1.0), q*1j/s]; Mb = [x.conj() for x in M]
    e, Ga, gi = einstein(g); low = lambda v: [ssum(g[i][j]*v[j] for j in R4) for i in R4]
    note('the Kerr metric is Ricci flat', max(abs(e[i][j].val()) for i in R4 for j in R4))
    def nab(v): w = low(v); return [[w[b].d(k)-ssum(Ga[x][k][b]*w[x] for x in R4) for b in R4] for k in R4]
    along = lambda X, f: ssum(X[k]*f.d(k) for k in (1, 2))
    dl, dn, dM = nab(l), nab(n), nab(M)
    rho, sig, tau, kap = (-1*con(dl, *z) for z in ((Mb, M), (M, M), (n, M), (l, M))); rhp, tap = -1*con(dn, M, Mb), -1*con(dn, l, Mb)
    note('l is geodesic and shear free', abs(kap.val())+abs(sig.val()))
    be = [-1*ssum(dl[x][y]*n[y] for y in R4) for x in R4]; ga = [ssum(dM[x][y]*Mb[y] for y in R4) for x in R4]
    A = [(be[k]+ga[k])*0.5 for k in R4]; Ab = [(be[k]-ga[k])*0.5 for k in R4]
    note('in this frame D = -d/dr', abs(ssum(l[k]*A[k] for k in R4).val())+abs(ssum(l[k]*Ab[k] for k in R4).val()))
    note('rho = 1/(r - i a c) or its conjugate', min(abs(rho.val()-1/(r0+1j*a*c0)), abs(rho.val()-1/(r0-1j*a*c0))))
    class W:                                      # a weighted scalar (function, p, q)
        def __init__(s, f, p, q): s.f, s.p, s.q = f, p, q
        def __add__(s, o): assert (s.p, s.q) == (o.p, o.q); return W(s.f+o.f, s.p, s.q)
        def __sub__(s, o): assert (s.p, s.q) == (o.p, o.q); return W(s.f-o.f, s.p, s.q)
        def __mul__(s, o): return W(s.f*o.f, s.p+o.p, s.q+o.q) if isinstance(o, W) else W(s.f*o, s.p, s.q)
        __rmul__ = __mul__
    def D(X, w, dp, dq): return W(along(X, w.f)-ssum(X[k]*(A[k]*w.p+Ab[k]*w.q) for k in R4)*w.f, w.p+dp, w.q+dq)
    th, ed = (lambda w: D(l, w, 1, 1)), (lambda w: D(M, w, 1, -1))
    r_, rb, t_, tpb = W(rho, 1, 1), W(rho.conj(), 1, 1), W(tau, 1, -1), W(tap.conj(), 1, -1); ll, nn, mm, mb = low(l), low(n), low(M), low(Mb)
    def Sd(P, k3=3):
        X = th(P)+k3*(r_*P); Y = ed(P)+3*(t_*P); A1 = ed(Y)-t_*Y; A2 = th(X)-r_*X; A3 = (th(Y)-r_*Y+rb*Y)+(ed(X)-t_*X+tpb*X)
        q1, q2, q3 = sym(ll, ll), sym(mm, mm), sym(ll, mm); return [[q3[i][j]*A3.f-q1[i][j]*A1.f-q2[i][j]*A2.f for j in R4] for i in R4]
    def Td(h):
        X = th(h)-r_*h; Y = ed(h)-t_*h; B1 = ed(Y)-t_*Y; B2 = th(X)-r_*X; B3 = (ed(X)+tpb*X-t_*X)+(th(Y)-r_*Y+rb*Y)
        q1, q2, q3 = sym(ll, ll), sym(mm, mm), sym(ll, mm); return [[(q1[i][j]*B1.f+q2[i][j]*B2.f-q3[i][j]*B3.f)*0.5 for j in R4] for i in R4]
    P = W(rnd(), -4, 0); f = P.f
    eta = W(-1*(Del*f.d(1).d(1)-2*(r-m)*f.d(1)+(s2*f.d(2)).d(2)-(4*c*c/s2+2.0)*f)/Sig, -4, 0); tt = Td(eta)
    def wald(k3): es = lin(g, Sd(P, k3)); return max(abs(es[i][j].val()+tt[i][j].val()) for i in R4 for j in R4)/max(abs(es[i][j].val()) for i in R4 for j in R4)
    note("Wald's identity DG S^dagger = -T^dagger O^dagger, with O^dagger in coordinates", wald(3)); wrong['Wald'] = min(wrong.get('Wald', 9), wald(2))
    T = Td(W(rnd(), -4, 0)); dv = []
    for b in R4: dv.append(ssum(gi[x][y]*(T[y][b].d(x)-ssum(Ga[z][x][y]*T[z][b]+Ga[z][x][b]*T[y][z] for z in R4)) for x in R4 for y in R4))
    note('T^dagger eta is conserved', max(abs(x.val()) for x in dv), max(abs(T[i][j].d(1).val()) for i in R4 for j in R4))
    def xt(x1, x2, x3):
        q1, q2, q3, q4 = sym(mm, mb), sym(ll, mb), sym(ll, mm), sym(ll, ll); return [[q1[i][j]*x1*2-q2[i][j]*x2*2-q3[i][j]*x2.conj()*2+q4[i][j]*x3 for j in R4] for i in R4]
    a1, a2, a3 = W(rnd(True), 0, 0), W(rnd(), 0, -2), W(rnd(True), -2, -2)
    e1, e2, e3 = lin(g, xt(a1.f, O0, O0)), lin(g, xt(O0, a2.f, O0)), lin(g, xt(O0, O0, a3.f)); big = lambda e: max(abs(e[i][j].val()) for i in R4 for j in R4)
    X = th(a1)-r_*a1-rb*a1; note('transport equation for x_1', abs((con(e1, l, l)+(th(X)+2*(r_*rb*a1)).f).val()), big(e1))
    X = th(a2)-2*(r_*a2); note('transport equation for x_2, x_2 absent in (l,l)', abs((con(e2, l, M)+(th(X)+2*(rb*(r_-rb)*a2)).f*0.5).val())+abs(con(e2, l, l).val()), big(e2))
    note('transport equation for x_3, x_3 absent in (l,l), (l,m)', abs((con(e3, l, n)+(r_*th(a3)-r_*r_*a3+rb*th(a3)-rb*rb*a3).f*0.5).val())+abs(con(e3, l, l).val())+abs(con(e3, l, M).val()), big(e3))
print('Part 1. Operator identities on Kerr metrics, a/m = 0.6, 0.95, -0.8, 0, also inside and on the horizon')
for z in ((0.6, 3.1, 0.37), (0.95, 1.2, -0.51), (0.95, 1+np.sqrt(1-0.95**2), 0.2), (-0.8, 7.0, 0.8), (0.0, 1.95, 0.3)): identities(*z)
for k, v in worst.items(): report(k, v < 1e-11, 'largest error %.1e' % v)
report("control: Wald's identity with 2 rho in place of 3 rho fails", wrong['Wald'] > 1e-3, 'smallest error %.1e' % wrong['Wald'])

# ------------------------------------------------------------------------------------------------ Parts 2 and 3
class T2:                                         # arrays with derivatives up to order 2 in (r, c), and first order in one parameter
    def __init__(s, d): s.d = d
    @staticmethod
    def w(x): return x if isinstance(x, T2) else T2({(0, 0, 0): np.asarray(x, float)})
    def __add__(s, o):
        d = dict(s.d)
        for k, v in T2.w(o).d.items(): d[k] = d[k]+v if k in d else v
        return T2(d)
    __radd__ = __add__
    def __neg__(s): return T2({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s+(-T2.w(o))
    def __rsub__(s, o): return T2.w(o)-s
    def __mul__(s, o):
        d = {}
        for k, v in s.d.items():
            for q, u in T2.w(o).d.items():
                t = (k[0]+q[0], k[1]+q[1], k[2]+q[2])
                if t[0]+t[1] <= 2 and t[2] <= 1: d[t] = d[t]+v*u if t in d else v*u
        return T2(d)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = T2.w(o); a0 = o.d[(0, 0, 0)]; n = T2({k: v/a0 for k, v in o.d.items() if k != (0, 0, 0)}); t = T2.w(np.ones_like(a0)); p = t
        for _ in range(3): p = p*(-n); t = t+p
        return s*t*(1/a0)
class Kerr:
    """Kerr(-Newman) metric with rotation a at the points (rr, cc), coordinates (v, r, c, phi); par: the parameter whose derivative is taken"""
    def __init__(s, a, rr, cc, par=''):
        o = np.ones_like(rr); n = len(rr); r = T2({(0, 0, 0): rr, (1, 0, 0): o}); c = T2({(0, 0, 0): cc, (0, 1, 0): o})
        P = lambda name, x: T2({(0, 0, 0): x*o, (0, 0, 1): o*(par == name)}); M, A, Q = P('m', m), P('a', a), P('Q', 0.0)
        s2 = 1-c*c; Sg = r*r+A*A*c*c; D = r*r-2*M*r+A*A+Q; B = (r*r+A*A)*(r*r+A*A)-D*A*A*s2; G = [[T2.w(0*rr)]*4 for _ in R4]
        G[0][0] = (2*M*r-Q)/Sg-1; G[0][1] = G[1][0] = T2.w(o); G[1][3] = G[3][1] = -A*s2; G[0][3] = G[3][0] = -A*(2*M*r-Q)*s2/Sg; G[2][2] = Sg/s2; G[3][3] = B*s2/Sg
        def jet(e):
            co = lambda i, j, f: np.stack([np.stack([G[p][q].d.get((i, j, e), 0*rr)*f*o for q in R4], -1) for p in R4], -2)
            d1 = np.zeros((n, 4, 4, 4)); d2 = np.zeros((n, 4, 4, 4, 4)); d1[:, 1] = co(1, 0, 1); d1[:, 2] = co(0, 1, 1)
            d2[:, 1, 1] = co(2, 0, 2); d2[:, 1, 2] = d2[:, 2, 1] = co(1, 1, 1); d2[:, 2, 2] = co(0, 2, 2); return co(0, 0, 1), d1, d2
        s.a, s.rr, s.cc, s.Sg = a, rr, cc, rr**2+a*a*cc**2; s.g, s.d, dd = jet(0); s.dpar = jet(1); s.i = np.linalg.inv(s.g)
        s.di = -np.einsum('nab,nebc,ncd->nead', s.i, s.d, s.i); Gl = s.low(s.d); s.G = np.einsum('nad,ndbc->nabc', s.i, Gl)
        s.dG = np.einsum('nead,ndbc->neabc', s.di, Gl)+np.einsum('nad,nedbc->neabc', s.i, np.stack([s.low(dd[:, e]) for e in R4], 1))
    @staticmethod
    def low(d): return 0.5*(np.einsum('nbdc->ndbc', d)+np.einsum('ncdb->ndbc', d)-d)
    def DG(s, h, dh, ddh):                        # linearised Einstein tensor of h (n,4,4) with derivatives dh (n,e,4,4), ddh (n,e,f,4,4)
        q = s.low(dh)-np.einsum('nde,nebc->ndbc', h, s.G); G1 = np.einsum('nad,ndbc->nabc', s.i, q)
        dq = np.stack([s.low(ddh[:, e])-np.einsum('ndf,nfbc->ndbc', dh[:, e], s.G)-np.einsum('ndf,nfbc->ndbc', h, s.dG[:, e]) for e in R4], 1)
        dG1 = np.einsum('nead,ndbc->neabc', s.di, q)+np.einsum('nad,nedbc->neabc', s.i, dq); Ric = np.einsum('nccab->nab', dG1)-np.einsum('nbcac->nab', dG1)
        Ric += np.einsum('nd,ndab->nab', np.einsum('nccd->nd', G1), s.G)+np.einsum('nd,ndab->nab', np.einsum('nccd->nd', s.G), G1)
        Ric -= np.einsum('ncbd,ndac->nab', G1, s.G)+np.einsum('ncbd,ndac->nab', s.G, G1); return Ric-0.5*s.g*np.einsum('nab,nab->n', s.i, Ric)[:, None, None]
def basis(cc):                                    # smooth stationary axisymmetric tensors on the sphere bundle, with two derivatives in c
    z, o, w = 0*cc, 0*cc+1, 1-cc**2; E = np.zeros((10, 3, len(cc), 4, 4))
    def put(k, i, j, *f):
        for q, x in enumerate(f): E[k, q, :, i, j] = x; E[k, q, :, j, i] = x
    put(0, 0, 0, o, z, z); put(1, 0, 1, o, z, z); put(2, 1, 1, o, z, z); put(5, 0, 2, o, z, z); put(6, 1, 2, o, z, z)
    for k, i, j in ((3, 0, 3), (4, 1, 3), (7, 2, 3)): put(k, i, j, w, -2*cc, -2*o)
    put(8, 2, 2, 1/w, 2*cc/w**2, 2/w**2+8*cc**2/w**3); put(8, 3, 3, w, -2*cc, -2*o); put(9, 2, 2, o, z, z); put(9, 3, 3, -w**2, 4*cc*w, 4*w-8*cc**2); return E
PW = [0, 0, 0, 1, 1, 1, 1, 2, 2, 2]               # powers of r that make the basis tensors bounded in an orthonormal frame
IDX = [(i, j) for i in R4 for j in range(i, 4)]
def comp(T, rr, cc): w = np.sqrt(1-cc**2); f = [0*w+1, 0*w+1, w/rr, 1/w/rr]; return np.stack([T[:, i, j]*f[i]*f[j] for i, j in IDX], -1)
def Lg(x, n, d): return np.stack([L.legval(x, L.legder([0]*j+[1], d)) if d else L.legval(x, [0]*j+[1]) for j in range(n+1)], -1)
def residuals(a, n, rin, R, dec, sources, weight):
    """smallest || DG[h] - S || / || S || for each source S; h = r^-dec times polynomials of degree n in r_in/r (whole region, R = None) or in r"""
    nq = n+5; xr, wr = L.leggauss(nq); xc, wc = L.leggauss(nq); X, cc = [u.ravel() for u in np.meshgrid(xr, xc, indexing='ij')]; W = np.sqrt(np.outer(wr, wc).ravel())
    if R is None: z = (X+1)/2; rr = rin/z; zz = z[:, None]; R_ = rr[:, None]; P0, P1, P2 = Lg(X, n, 0), 2*Lg(X, n, 1), 4*Lg(X, n, 2); d = dec
    else: rr = rin+(R-rin)*(X+1)/2
    bg = Kerr(a, rr, cc); E = basis(cc); N0 = len(rr); C = np.zeros((N0, 10, 10, 6))
    if R is None:                                 # u = z^d P(z), z = r_in/r
        f0 = zz**d*P0; f1 = d*zz**(d-1)*P0+zz**d*P1; f2 = d*(d-1)*zz**(d-2)*P0+2*d*zz**(d-1)*P1+zz**d*P2; Pr = [f0, -zz/R_*f1, zz**2/R_**2*f2+2*zz/R_**2*f1]
    else: Pr = [Lg(X, n, k)*(2/(R-rin))**k for k in range(3)]
    Pc = [Lg(cc, n, k) for k in range(3)]
    for k in range(10):
        p = PW[k]; e0, e1, e2 = [E[k][q]*(rr**p)[:, None, None] for q in range(3)]; b = (p/rr)[:, None, None]; bb = (p*(p-1)/rr**2)[:, None, None]
        for q in range(6):                        # coefficients of u, u_r, u_c, u_rr, u_rc, u_cc
            h = np.zeros((N0, 4, 4)); dh = np.zeros((N0, 4, 4, 4)); dd = np.zeros((N0, 4, 4, 4, 4))
            if q == 0: h = e0; dh[:, 2] = e1; dh[:, 1] = b*e0; dd[:, 2, 2] = e2; dd[:, 1, 2] = dd[:, 2, 1] = b*e1; dd[:, 1, 1] = bb*e0
            if q == 1: dh[:, 1] = e0; dd[:, 1, 1] = 2*b*e0; dd[:, 1, 2] = dd[:, 2, 1] = e1
            if q == 2: dh[:, 2] = e0; dd[:, 2, 2] = 2*e1; dd[:, 1, 2] = dd[:, 2, 1] = b*e0
            if q == 3: dd[:, 1, 1] = e0
            if q == 4: dd[:, 1, 2] = e0; dd[:, 2, 1] = e0
            if q == 5: dd[:, 2, 2] = e0
            C[:, :, k, q] = comp(bg.DG(h, dh, dd), rr, cc)
    A = sum(np.einsum('nek,nu->neku', C[..., q], np.einsum('ni,nj->nij', Pr[i], Pc[j]).reshape(N0, -1)) for q, (i, j) in enumerate(((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))))
    out = {}; last = None
    for name, S in sources(bg).items():
        q = weight.get(name, 0); w = (W*(rr/rin)**q)[:, None]
        if q != last: A1 = (A*w[:, None, :, None]).reshape(N0*10, -1); cn = np.linalg.norm(A1, axis=0); cn[cn < 1e-300] = 1; U, sv, _ = np.linalg.svd(A1/cn, full_matrices=False); U = U[:, sv > 1e-11*sv[0]]; last = q
        y = (comp(S, rr, cc)*w).ravel(); out[name] = np.linalg.norm(y-U@(U.T@y))/np.linalg.norm(y)
    return out
def scalar_sources(bg):
    a, rr, cc = bg.a, bg.rr, bg.cc; gam = np.sqrt(m*m-a*a); y = (rr-m)/gam; g0 = np.zeros((len(rr), 4)); g0[:, 0] = 1; g0[:, 1] = -(rr+m+gam)/(rr-m+gam)
    P = lambda l, x, d=0: Lg(x, l, d)[:, l]; gl = lambda l: np.stack([0*rr, P(l, y, 1)*P(l, cc)/gam, P(l, y)*P(l, cc, 1), 0*rr], -1)
    def T(p, q): t = np.einsum('na,nb->nab', p, q); return 0.5*(t+t.transpose(0, 2, 1))-0.5*bg.g*np.einsum('nab,na,nb->n', bg.i, p, q)[:, None, None]
    def Z(par):
        k, dk, _ = Kerr(a, rr, cc, par).dpar; dh = np.zeros_like(dk); dh[:, 0] = k; dd = np.zeros((len(rr), 4, 4, 4, 4))
        for e in (1, 2): dd[:, 0, e] = dd[:, e, 0] = dk[:, e]
        return bg.DG(0*k, dh, dd)
    return dict(T01=T(g0, gl(1)), T02=T(g0, gl(2)), T00=T(g0, g0), Zm=Z('m'), Za=Z('a'))
def flux(a, r0):
    x, w = L.leggauss(60); bg = Kerr(a, r0*np.ones(60), x); return {k: np.array([np.sum(w*bg.Sg*np.einsum('nb,nb->n', bg.i[:, 1], S[:, :, A])) for A in (0, 3)]) for k, S in scalar_sources(bg).items()}
print('\nPart 2. DG[h] = S from inside the horizon to r_+ + 2; relative residuals of the best polynomial h of degree 6, 9, 12')
print('  phi_0 = v + G(r) and phi_l = P_l(y) P_l(c) solve the wave equation and are smooth at the horizon. T(phi_0,phi_l) carries energy through the horizon,')
print('  in at some angles and out at others, with total flux zero; T(phi_0,phi_0) has a total flux of energy; Z_m, Z_a have total fluxes of energy and angular momentum.')
for a in (0.3, 0.8, 0.95):
    gam = np.sqrt(1-a*a); rp = 1+gam; rin = rp-0.35*gam; F1, F2 = flux(a, rp+0.7), flux(a, rin)
    dF = max(np.max(abs(F1[k]-F2[k])) for k in F1); co = -np.linalg.solve(np.array([F1['Zm'], F1['Za']]).T, F1['T00'])
    report('a = %.2f: total fluxes do not depend on the radius, those of T(0,1), T(0,2) are zero' % a, dF < 1e-9 and max(np.max(abs(F1[k])) for k in ('T01', 'T02')) < 1e-9 and abs(F1['T00'][0]) > 1)
    def src(bg):
        S = scalar_sources(bg); S['T00 + Z without flux'] = S['T00']+co[0]*S['Zm']+co[1]*S['Za']
        S['energy flux only'] = S['Zm']-S['Za']*F1['Zm'][1]/F1['Za'][1]; S['angular momentum flux only'] = S['Za']-S['Zm']*F1['Za'][0]/F1['Zm'][0]; del S['Zm'], S['Za']; return S
    res = [residuals(a, n, rin, rp+2, 0, src, {}) for n in (6, 9, 12)]
    for k in res[0]:
        v = [x[k] for x in res]; txt = ', '.join('%.1e' % x for x in v)
        if k in ('T01', 'T02', 'T00 + Z without flux'): report('a = %.2f: %s: solvable' % (a, k), v[2] < 2e-6 and v[2] < v[1]/5 and v[1] < v[0]/5, txt)
        else: report('a = %.2f: control: %s: not solvable' % (a, k), min(v) > 1e-2 and v[2] > 0.9*v[0], txt)

print('\nPart 3. DG[h] = S on the whole region r_in <= r < infinity, S = O(r^-q); residuals relative to r^-q for degree 6, 9, 12')
def fluids(bg):
    w = bg.g[:, 0, 0]; xi = bg.g[:, :, 0]; o = {}  # a fluid at rest, P(w) g + 2 P'(w) xi xi with P = (1+w)^k; and the stress tensor of the charge of the Kerr-Newman metric
    for k in (4, 5, 6): o['fluid r^-%d' % (k-1)] = ((1+w)**k)[:, None, None]*bg.g+2*(k*(1+w)**(k-1))[:, None, None]*np.einsum('na,nb->nab', xi, xi)
    rr, cc, a = bg.rr, bg.cc, bg.a; l = np.stack([0*rr-1, 0*rr, 0*rr, a*(1-cc**2)], -1); n = np.stack([rr**2+a*a, (rr**2-2*m*rr+a*a)/2, 0*rr, 0*rr+a], -1)/bg.Sg[:, None]
    t = np.einsum('na,nb->nab', l, np.einsum('nab,nb->na', bg.g, n)); o['charge r^-4'] = (bg.g+2*(t+t.transpose(0, 2, 1)))/bg.Sg[:, None, None]**2; return o
QQ = {'fluid r^-3': 3, 'fluid r^-4': 4, 'fluid r^-5': 5, 'charge r^-4': 4}
for a in (0.0, 0.8, 0.95):
    gam = np.sqrt(1-a*a); rin = 1+gam-(0.35*gam if a else 0.175)
    rr, cc = np.array([1.5, 2.0, 3.7, 9.0, 1.45]), np.array([.3, -.8, .95, 0.1, -.2]); bg = Kerr(a, rr, cc, 'Q'); e = np.max(abs(comp(bg.DG(*bg.dpar)-fluids(bg)['charge r^-4'], rr, cc)))
    report('a = %.2f: linearised Kerr-Newman metric against its stress tensor' % a, e < 1e-12, '%.1e' % e)
    one, three = [residuals(a, n, rin, None, 1, fluids, QQ) for n in (6, 9, 12)], [residuals(a, n, rin, None, 3, fluids, QQ) for n in (6, 9, 12)]
    for k in QQ:
        v = [x[k] for x in one]; txt = ', '.join('%.1e' % x for x in v)
        if k != 'fluid r^-3': report('a = %.2f: %s: solvable with h = O(1/r)' % (a, k), v[2] < 1e-6 and (v[2] < v[0]/50 or v[0] < 1e-12), txt)
        else: report('a = %.2f: control: %s: the residual does not become small (the mass grows like ln r, a logarithm is needed)' % (a, k), min(v) > 1e-2, txt)
        v = [x[k] for x in three]
        if k in ('fluid r^-4', 'charge r^-4'): report('a = %.2f: control: %s with h = O(r^-3) demanded: the residual does not become small' % (a, k), min(v) > 1e-2, ', '.join('%.1e' % x for x in v))

# ------------------------------------------------------------------------------------------------ Part 4
class H2:                                         # value, gradient, second derivatives in (u, x, c, phi) at one point
    def __init__(s, v, g=None, h=None): s.v = float(v); s.g = np.zeros(4) if g is None else g; s.h = np.zeros((4, 4)) if h is None else h
    def __add__(s, o): o = o if isinstance(o, H2) else H2(o); return H2(s.v+o.v, s.g+o.g, s.h+o.h)
    __radd__ = __add__
    def __neg__(s): return H2(-s.v, -s.g, -s.h)
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o): o = o if isinstance(o, H2) else H2(o); return H2(s.v*o.v, s.v*o.g+o.v*s.g, s.v*o.h+o.v*s.h+np.outer(s.g, o.g)+np.outer(o.g, s.g))
    __rmul__ = __mul__
    def fn(s, f0, f1, f2): return H2(f0, f1*s.g, f1*s.h+f2*np.outer(s.g, s.g))
    def inv(s): return s.fn(1/s.v, -1/s.v**2, 2/s.v**3)
    def __truediv__(s, o): return s*(o.inv() if isinstance(o, H2) else 1/o)
def var(i, v): g = np.zeros(4); g[i] = 1; return H2(v, g)
def expo(z): e = np.exp(z.v); return z.fn(e, e, e)
def poly(co, *z):                                 # polynomial with coefficient array co in the variables z
    s = H2(0.0)
    for k in np.ndindex(co.shape):
        t = H2(co[k])
        for zi, ki in zip(z, k):
            for _ in range(ki): t = t*zi
        s = s+t
    return s
def curvature(G):                                 # Riemann (all indices down), inverse metric, Ricci, Weyl
    g = np.array([[G[i][j].v for j in R4] for i in R4]); d = np.array([[G[i][j].g for j in R4] for i in R4]); h = np.array([[G[i][j].h for j in R4] for i in R4]); gi = np.linalg.inv(g)
    lw = 0.5*(np.einsum('dbc->dbc', d)+np.einsum('dcb->dbc', d)-np.einsum('bcd->dbc', d)); Ga = np.einsum('ad,dbc->abc', gi, lw)
    Rm = 0.5*(np.einsum('adbc->abcd', h)+np.einsum('bcad->abcd', h)-np.einsum('acbd->abcd', h)-np.einsum('bdac->abcd', h))+np.einsum('ebc,ead->abcd', lw, Ga)-np.einsum('ebd,eac->abcd', lw, Ga)
    Ri = np.einsum('ac,abcd->bd', gi, Rm); Sc = 0.5*(Ri-g*np.sum(gi*Ri)/6); k = np.einsum('ac,bd->abcd', g, Sc); k = k+np.einsum('abcd->badc', k)-np.einsum('abcd->abdc', k)-np.einsum('abcd->bacd', k)
    return Rm, gi, Ri, Rm-k, Ga
def bondi(V, be, Wc, Wp, gcc, gcp, gpp, x):       # x^2 g of the paper, coordinates (u, x, c, phi)
    x2 = x*x; e2 = expo(2*be); sh = {2: Wc, 3: Wp}; gg = {(2, 2): gcc, (2, 3): gcp, (3, 2): gcp, (3, 3): gpp}; G = [[H2(0.0)]*4 for _ in R4]
    G[0][0] = -(x2*V*e2)+x2*x2*sum((gg[A, B]*sh[A]*sh[B] for A in (2, 3) for B in (2, 3)), H2(0.0)); G[0][1] = G[1][0] = e2
    for A in (2, 3): G[0][A] = G[A][0] = -(x2*sum((gg[A, B]*sh[B] for B in (2, 3)), H2(0.0)))
    for A in (2, 3):
        for B in (2, 3): G[A][B] = gg[A, B]
    return G
print('\nPart 4. Bondi-Sachs metrics')
def generic(seed, at, freeze):
    """random functions V, beta, W^A, g_AB with det g = 1 in the coordinates (c, phi); freeze: derivatives d/du are set to zero"""
    q = np.random.default_rng(seed); u, x, c, p = [var(i, v) for i, v in enumerate(at)]; f = [poly(0.3*q.normal(size=(3, 3, 3, 3)), u, x, c, p) for _ in range(7)]
    if freeze:
        for z in f: z.g = z.g.copy(); z.h = z.h.copy(); z.g[0] = 0; z.h[0, :] = 0; z.h[:, 0] = 0
    s2 = 1-c*c; gcc = expo(f[4])/s2; gcp = f[5]; gpp = (1+gcp*gcp)/gcc; return bondi(1+f[0], f[1], f[2], f[3], gcc, gcp, gpp, x), (u, x, c, p), (1+f[0], f[1], f[2], f[3], gcc, gcp, gpp), f[6]
at = (0.3, 0.4, 0.35, 0.2); e_main = e_tf = e_wave = 0; ctrl = 9
for seed in range(1, 7):
    def physical(freeze):
        G, (u, x, c, p), F, psi = generic(seed, at, freeze); return [[G[i][j]/(x*x) for j in R4] for i in R4], G, F, x, psi
    g1, G1, F, x, psi = physical(False); g0 = physical(True)[0]; D = curvature(g1)[2]-curvature(g0)[2]; rho = 1/x.v
    gAB = np.array([[G1[i][j].v for j in (2, 3)] for i in (2, 3)]); gu = np.array([[G1[i][j].g[0] for j in (2, 3)] for i in (2, 3)]); gux = np.array([[G1[i][j].h[0, 1] for j in (2, 3)] for i in (2, 3)]); iA = np.linalg.inv(gAB)
    size = abs(D[2:, 2:]).max(); e_main = max(e_main, abs(D[1, 1])/size, abs(D[1, 2:]).max()/size, abs(np.sum(iA*D[2:, 2:]))/size); ctrl = min(ctrl, abs(D[0, 0])/size, abs(D[0, 1])/size)
    # rho d_rho (rho d_u g_AB) = rho d_u g - rho^2 x^2 d_x d_u g with rho = 1/x
    tf = lambda M: M-0.5*gAB*np.sum(iA*M); want = tf(np.exp(-2*F[1].v)*(rho*gu-gux)); e_tf = max(e_tf, abs(tf(D[2:, 2:])-want).max()/size)
    # wave equation of g1 for x psi against the formula in the paper
    phi = x*psi; gi, Ga = curvature(g1)[1], curvature(g1)[4]; box = np.sum(gi*(phi.h-np.einsum('cab,c->ab', Ga, phi.g)))
    V, be, W2, W3 = F[:4]; x2V = x*x*V; e2 = expo(2*be); W_ = {2: W2, 3: W3}; P = psi; gp = {(2, 2): F[6], (2, 3): -F[5], (3, 2): -F[5], (3, 3): F[4]}
    val = 2*P.h[0, 1]+x2V.v*P.h[1, 1]+x2V.g[1]*P.g[1]+x.v*V.g[1]*P.v
    for A in (2, 3):
        xW = x*x*W_[A]; val += xW.g[1]*P.g[A]+2*xW.v*P.h[1, A]+xW.g[A]*P.g[1]+x.v*W_[A].g[A]*P.v
        for B in (2, 3): t = e2*gp[A, B]; val += t.g[A]*P.g[B]+t.v*P.h[A, B]
    e_wave = max(e_wave, abs(box-x.v**3*np.exp(-2*be.v)*val)/abs(box))
report('R_rr, R_rA and g^AB R_AB contain no derivative d/du', e_main < 1e-9, 'largest error %.1e' % e_main); report('control: R_uu and R_ur do contain it', ctrl > 1e-3, 'smallest relative size %.1e' % ctrl)
report('trace free part of R_AB: d/du only in exp(-2 beta) rho d_rho (rho d_u g_AB)', e_tf < 1e-9, 'largest error %.1e' % e_tf); report('wave equation for psi = rho phi', e_wave < 1e-9, 'largest error %.1e' % e_wave)
Pp = np.polynomial.polynomial
def scri(seed, bad=0):
    """Weyl tensor of x^2 g at x = 0; the cut moves: f(u, c) is a random polynomial"""
    q = np.random.default_rng(seed); co = q.normal(size=(3, 5)); u, x, c, p = var(0, 0.4), var(1, 0.0), var(2, -0.3), var(3, 0.0); s2 = 1-c*c
    dc = lambda a: Pp.polyder(a, axis=1); mul = lambda a, b: np.stack([Pp.polymul(r, b) for r in a]); fc = dc(co); lap = dc(mul(fc, [1, 0, -1])); w = lap.copy(); w[:, :co.shape[1]] += 2*co
    Cs = -(2*(poly(dc(fc), u, c)*s2-c*poly(fc, u, c))-poly(lap, u, c))           # C_cc (1-c^2), C_AB = -(2 D_A D_B - g_AB Lap) f
    C2 = 2*Cs*Cs; W = 0.5*s2*poly(dc(w), u, c)*(0 if bad == 1 else 1)            # |C|^2, W^c = -(1/2) D_B C^cB
    a = 1+0.25*x*x*C2; gcc = (a+x*Cs)/s2; gpp = (a-x*Cs)*s2; be = -(x*x*C2)*(1/32); V = 1-2*(0.8+0.1*u)*x
    Rm, gi, Ri, C, _ = curvature(bondi(V, be, W, H2(0.0), gcc, H2(0.0), gpp, x)); N_ = Cs.g[0]; return abs(C).max(), abs(Rm[1, 2, 0, 2]+0.5*N_/s2.v), abs(N_)
z = [scri(k) for k in range(1, 9)]; report('Weyl tensor of x^2 g at null infinity vanishes while the cut moves', max(v[0] for v in z) < 1e-9 and min(v[2] for v in z) > 1e-2, 'largest component %.1e' % max(v[0] for v in z))
z1 = [scri(k, 1)[0] for k in range(1, 9)]; report('control: with W^A = 0 it does not vanish', min(z1) > 1e-2, 'smallest %.1e' % min(z1))
def memory(mm, r0, sign=1.0):
    """linearised Einstein tensor of -(du xi + xi du), xi = the supertranslation F on a Schwarzschild metric: rho^2 (n,n) -> -(1/2) Lap(Lap+2) F"""
    r = J.const(r0); r.c[0, 1, 0] = 1; c = J.const(0.37); c.c[0, 0, 1] = 1; s2 = 1.0-c*c; f = 1.0-2*mm/r; g = [[O0]*4 for _ in R4]
    def st(i, j, x): g[i][j] = x; g[j][i] = x
    st(0, 0, -f); st(0, 1, J.const(-1.0)); st(2, 2, r*r/s2); st(3, 3, r*r*s2); F = O0
    for k in (1.3, 0.1, -0.7, 0.0, 0.2): F = F*c+k
    La = lambda x: (s2*x.d(2)).d(2); xi = [F, La(F)*0.5*sign, -1.0*(s2*F.d(2))/r, O0]; xl = [ssum(g[i][j]*xi[j] for j in R4) for i in R4]; du = [J.const(1.0), O0, O0, O0]
    e = lin(g, [[-1.0*(du[i]*xl[j]+du[j]*xl[i]) for j in R4] for i in R4]); s = sqrtj(s2); fr = dict(n=[J.const(1.0), -0.5*f, O0, O0], L=[O0, J.const(1.0), O0, O0], a=[O0, O0, -1.0*s/r, O0], b=[O0, O0, O0, 1.0/(r*s)])
    v = {x+y: con(e, fr[x], fr[y]).val().real for x in fr for y in fr}; want = (-0.5*La(La(F)+2.0*F)).val().real
    return abs(v['nn']*r0**2-want)/abs(want), max(abs(t) for k, t in v.items() if k != 'nn')*r0**3
v = [memory(0.0, 10.0), memory(1.0, 100.0), memory(1.0, 1000.0)]
report('a moving cut: rho^2 G(n,n) -> -(1/2) Lap(Lap+2) F, all other components O(rho^-3)', v[0][0] < 1e-12 and v[0][1] < 1e-10 and v[2][0] < 1e-3 and abs(v[1][0]/v[2][0]-10) < 0.1 and v[2][1] < 2, 'relative error %.1e at rho = 100, %.1e at 1000' % (v[1][0], v[2][0]))
w = memory(1.0, 1000.0, 0.0); report('control: without the radial part of the supertranslation this fails', w[0] > 1e-2 or w[1] > 100, 'error %.1e, others %.1e rho^-3' % w)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
