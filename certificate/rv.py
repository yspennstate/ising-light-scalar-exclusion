# Verification of the certificate.  python-flint / Arb.
# Blocks: g = sum A_{n,j} s^(D+n) P_j, radial Casimir recursion.  Everything is reduced to truncated moments
#   M_{e,q}(D) = sum_{n<=N} sum_j 2^-n A_{n,j}(D) (D+n)^e (j(j+1))^q ,
# held on a box |D - c| <= r as a Taylor polynomial of degree K-1 with exact-point coefficients plus a K-th coefficient
# enclosed over the whole box (Lagrange remainder).  The external dimension enters by an exact Taylor expansion about the cell centre.
import json, math, sys
from flint import arb, fmpq, fmpz, arb_poly, arb_series, arb_mat, fmpq_mat, ctx
PREC = 320; ctx.prec = PREC
def Q(s):
    s = str(s)
    if '/' in s: a, b = s.split('/'); return fmpq(int(a), int(b))
    if '.' in s: a, b = s.split('.'); return fmpq(int(a+b), 10**len(b))
    return fmpq(int(s))
def A(q): return arb(q.p)/arb(q.q) if isinstance(q, fmpq) else arb(q)
def ff(q): return int(q.p)/int(q.q)
def ipow(x, n):
    r = arb(1)
    for _ in range(n): r = r*x
    return r
def top(ts):                                                             # largest of upper bounds; anything not finite counts as +infinity
    r = None
    for t in ts:
        t = t.upper()
        if not t.is_finite(): return arb('inf')
        r = t if r is None or t > r else r
    return r
# ---------- exact polynomials in (E, J, D') as dicts ----------
def pmul(a, b):
    o = {}
    for (x, y, z), v in a.items():
        for (u, w, t), s in b.items():
            k = (x+u, y+w, z+t); o[k] = o.get(k, fmpq(0))+v*s
    return o
def padd(a, b, s=fmpq(1)):
    o = dict(a)
    for k, v in b.items(): o[k] = o.get(k, fmpq(0))+s*v
    return o
ONE = {(0, 0, 0): fmpq(1)}
def falling(lin, n):                       # binomial(lin, n)
    r = ONE
    for i in range(n): r = pmul(r, {**{k: v/(i+1) for k, v in lin.items()}, (0, 0, 0): (lin.get((0, 0, 0), fmpq(0))-i)/(i+1)})
    return r
_P = {}
def pmk(m, k):                             # coefficient of t^m b^k, stripped of 4^-D' 2^-E
    if (m, k) in _P: return _P[m, k]
    # c_q: P_j((1-B)^(-1/2)) = sum c_q B^q from the Legendre equation in B: 4(q+1)^2 c_{q+1} = (8q(q-1)+10q+J) c_q - (q-1)(4(q-2)+6) c_{q-1}
    c = [ONE]
    for q in range(k):
        t = pmul(c[q], {(0, 1, 0): fmpq(1), (0, 0, 0): fmpq(8*q*(q-1)+10*q)})
        if q: t = padd(t, c[q-1], fmpq(-(q-1)*(4*(q-2)+6)))
        c.append({a: v/(4*(q+1)**2) for a, v in t.items()})
    tot = {}
    for r in range(k+1):
        q = k-r; h = {}
        for i in range(q+1): h = padd(h, pmul(falling({(1, 0, 0): fmpq(1, 2)}, i), c[q-i]), fmpq((-1)**i))
        s = {}
        for i in range(m+1): s = padd(s, pmul(falling({(0, 0, 1): fmpq(2), (0, 0, 0): fmpq(-2*r)}, i), falling({(1, 0, 0): fmpq(1), (0, 0, 0): fmpq(-2*q)}, m-i)), fmpq((-1)**i))
        tot = padd(tot, pmul(pmul(falling({(0, 0, 1): fmpq(1)}, r), h), s), fmpq((-1)**r))
    _P[m, k] = {a: v for a, v in tot.items() if v != 0}; return _P[m, k]
def comps(L): return [(m, k) for k in range((L-1)//2+1) for m in range(1, L-2*k+1, 2)]
LMAX = 15; EQ = [(e, q) for q in range(LMAX//2+1) for e in range(LMAX-2*q+1)]; IX = {v: i for i, v in enumerate(EQ)}
class Fun:
    """one functional on one D' cell; coefficients expanded exactly in u = D' - centre, |u| <= w."""
    def __init__(s, name, L, X0, a, b, y, kappa, x1, x2):
        s.name, s.L, s.X0, s.a, s.b, s.kappa, s.x1, s.x2 = name, L, X0, a, b, kappa, x1, x2
        cs = comps(L); assert len(cs) == len(y); P = {}
        for (m, k), v in zip(cs, y): P = padd(P, pmk(m, k), v)
        s.w = (b-a)/2; c = (a+b)/2; n = max(k[2] for k in P); s.n = n
        s.C = [[fmpq(0)]*len(EQ) for _ in range(n+1)]
        for (e, q, d), v in P.items():
            for i in range(d+1): s.C[i][IX[e, q]] += v*math.comb(d, i)*c**(d-i)
        s.id = [s.C[i][IX[0, 0]] for i in range(n+1)]                     # P(D'; 0, 0) in powers of u
        s.sh = A(kappa)*(arb(4)**A(a)) if kappa != 0 else arb(0)          # kappa 4^a <= kappa 4^D'
        s.sh = arb(s.sh.lower()) if kappa != 0 else arb(0)
        s.CA = [[A(v) for v in row] for row in s.C]; s.CA[0][IX[0, 0]] = s.CA[0][IX[0, 0]]-s.sh; s.W = A(s.w)
    def identity(s):                                                     # rigorous upper bound of P(D';0,0) on the cell
        return (A(s.id[0])+sum((A(s.id[i])*ipow(arb(0, 1)*s.W, i) for i in range(1, s.n+1)), arb(0))).upper()
    def Glow(s):                                                         # G >= 1 + min(-P00)/(kappa 4^b)
        return (1+(-arb(s.identity()))/(A(s.kappa)*arb(4)**A(s.b))).lower()
# ---------- moments ----------
def levels(l, D, Dball, N):
    """yield n, {j: series of 2^-n A_{n,j}} ; D is an arb_series in delta."""
    cur = {l: arb_series([1])}; yield 0, cur
    dl = D-(l+1)
    for n in range(1, N+1):
        E = D+(n-1); new = {}
        for j in range(l-n if l >= n else (n-l) % 2, l+n+1, 2):
            if n == 1 and j == l-1: new[j] = dl*(arb(l)/(4*(2*l+1))); continue
            a = None
            if j-1 in cur: f = E+(j-1); a = cur[j-1]*(f*f)*(arb(j)/(2*j-1))
            if j+1 in cur: f = E-(j+2); t = cur[j+1]*(f*f)*(arb(j+1)/(2*j+3)); a = t if a is None else a+t
            C = 2*(D*(2*n)+(n*(n-3)+(j-l)*(j+l+1)))                       # factor 2 carries 2^-n
            assert C[0] > 0, (l, n, j)
            new[j] = a/C
        cur = new; yield n, cur
def moments(l, c, r, Emax, K):
    """arb_mat len(EQ) x (K+1): rows M_{e,q} as polynomials in delta = D - c on |delta| <= r."""
    out = []
    for ball in (0, 1):
        ctx.cap = K+1; c0 = A(c)+(arb(0, 1)*A(r) if ball else 0); D = arb_series([c0, 1]); N = int((Emax*c.q-c.p)//c.q); assert N >= 1
        T = [arb_series([0]) for _ in EQ]
        for n, lev in levels(l, D, ball, N):
            s = [arb_series([0]) for _ in range(LMAX//2+1)]
            for j, a in lev.items():
                J = j*(j+1); p = 1
                for q in range(LMAX//2+1): s[q] = s[q]+a*arb(p); p *= J
            E = D+n
            for q in range(LMAX//2+1):
                v = s[q]
                for e in range(LMAX-2*q+1): i = IX[e, q]; T[i] = T[i]+v; v = v*E if e < LMAX-2*q else v
        assert all(v.length() == K+1 for v in T), 'series too short'
        out.append(T)
    for i in range(len(EQ)):
        for k in range(K+1): assert out[1][i][k].overlaps(out[0][i][k]) and out[1][i][k].is_finite()
        assert out[1][i][K].is_finite()
    return arb_mat(len(EQ), K+1, [out[0][i][k] if k < K else out[1][i][K] for i in range(len(EQ)) for k in range(K+1)])
# ---------- sign on a box ----------
def mag(x): return abs(x).upper()
def bound(rows, m, rho, w):
    """upper bound of sum_i u^i S_i(delta), |delta-m| <= rho, |u| <= w ; also the value at (0, m)."""
    lin = arb_poly([m, rho]); q = [arb_poly(r)(lin) for r in rows]; d = [p.degree() for p in q]
    g = lambda i, k: q[i][k] if k <= d[i] else arb(0)
    hi = []; K = max(d)
    for s in (1, -1):                                                    # linear in u: extremes at the ends
        t = g(0, 0)+s*w*g(1, 0)
        for k in range(1, K+1): t = t+mag(g(0, k)+s*w*g(1, k))
        hi.append(t)
    rest = arb(0); p = w
    for i in range(2, len(rows)):
        p = p*w; rest = rest+p*sum((mag(g(i, k)) for k in range(0, d[i]+1)), arb(0))
    return top([h+rest for h in hi]), g(0, 0)
def shift_u(rows, u0):
    n = len(rows); K = len(rows[0]); return [[sum((rows[j][k]*(math.comb(j, i)*ipow(u0, j-i)) for j in range(i, n)), arb(0)) for k in range(K)] for i in range(n)]
def decide(rows, Wrow, lo, hi, w, maxdepth=22):
    """prove sum u^i S_i(delta) < 0 for delta in [lo, hi] (fmpq), |u| <= w.  returns (status, worst normalised bound, boxes, info)."""
    st = [(rows, w, lo, hi, 0)]; worst = -float('inf'); cnt = 0; Wp = arb_poly(Wrow)
    while st:
        R, w0, a, b, dep = st.pop(); cnt += 1; m = A((a+b)/2); rho = A((b-a)/2); ub, mid = bound(R, m, rho, w0)
        if ub < 0:
            W = Wp(m+rho*arb(0, 1)).upper(); v = float(arb(ub)/W); worst = max(worst, v); continue
        if mid > 0: return 'VIOLATED', float(mid/Wp(m)), cnt, ff((a+b)/2)
        if dep >= maxdepth: return 'UNDECIDED', float(arb(ub)/Wp(m)), cnt, ff((a+b)/2)
        c = (a+b)/2
        # split u if the u part dominates, else delta
        flat = [[r[k] if k == 0 else arb(0) for k in range(len(r))] for r in shift_rows(R, m)]
        ubu, _ = bound(flat, arb(0), arb(0), w0)
        if ubu >= 0 and dep % 2 == 0:
            h = w0/2; st += [(shift_u(R, h), h, a, b, dep+1), (shift_u(R, -h), h, a, b, dep+1)]
        else: st += [(R, w0, a, c, dep+1), (R, w0, c, b, dep+1)]
    return 'ok', worst, cnt, None
def sample(rows, Wrow, lo, hi, w):                                        # largest value of S/W at nine points: a lower estimate of the true maximum
    Wp = arb_poly(Wrow); r = -1e300; pl = [arb_poly(x) for x in rows]
    for t in (lo, (lo+hi)/2, hi):
        v = [p(A(t)) for p in pl]
        for u in (-w, arb(0), w): r = max(r, float(sum((x*ipow(u, i) for i, x in enumerate(v)), arb(0))/Wp(A(t))))
    return r
def shift_rows(R, m): return [[arb_poly(r)(m)]+[arb(0)] for r in R]
def apply(F, M):                                                         # rows S_i(delta), i = 0..n
    S = arb_mat(len(F.CA), len(EQ), [v for r in F.CA for v in r])*M; K = M.ncols()
    return [[S[i, k] for k in range(K)] for i in range(S.nrows())]
# ---------- tail: E >= X0, 0 <= J <= E^2 ----------
def tail(F, maxcount=60000, X0=None):
    """v = X0/E in [0,1], tau = J/E^2 in [0,1]; E^-n P is a polynomial in (v, tau, u)."""
    X = fmpq(X0 or F.X0); n = max(e+2*q for i in range(F.n+1) for (e, q) in EQ if F.C[i][IX[e, q]] != 0); m = LMAX//2; mats = []
    for i in range(F.n+1):
        B = [[arb(0)]*(m+1) for _ in range(n+1)]
        for (e, q) in EQ:
            c = F.CA[i][IX[e, q]]
            if e+2*q <= n: B[n-e-2*q][q] = B[n-e-2*q][q]+c*A(X)**(e+2*q-n)
        mats.append(arb_mat(n+1, m+1, [x for r in B for x in r]))
    def sh(k, c, r):                                                     # (c + r x)^i coefficients
        return arb_mat(k+1, k+1, [(arb(math.comb(i, j))*A(c)**(i-j)*A(r)**j if j <= i else arb(0)) for j in range(k+1) for i in range(k+1)])
    st = [(fmpq(1, 2), fmpq(1, 2), fmpq(1, 2), fmpq(1, 2), 0)]; cnt = 0; worst = -float('inf'); w = F.W
    while st:
        v, rv, t, rt, dep = st.pop(); cnt += 1
        if cnt > maxcount: return 'UNDECIDED', worst, cnt, (ff(v), ff(t))
        L, R = sh(n, v, rv), sh(m, t, rt).transpose(); q = [L*Mi*R for Mi in mats]; hi = []
        for s in (1, -1):
            Z = q[0]+q[1]*(s*w); x = Z[0, 0]
            for a in range(n+1):
                for b in range(m+1):
                    if a or b: x = x+mag(Z[a, b])
            hi.append(x)
        rest = arb(0); p = w
        for i in range(2, F.n+1): p = p*w; rest = rest+p*sum((mag(q[i][a, b]) for a in range(n+1) for b in range(m+1)), arb(0))
        ub = top([h+rest for h in hi])
        if ub < 0: worst = max(worst, float(ub.upper())); continue
        if q[0][0, 0] > 0: return 'VIOLATED', float(q[0][0, 0]), cnt, (ff(v), ff(t))
        gv = sum(float(mag(q[0][a, b])) for a in range(1, n+1) for b in range(m+1)); gt = sum(float(mag(q[0][a, b])) for a in range(n+1) for b in range(1, m+1))
        if gv >= gt: st += [(v+rv/2, rv/2, t, rt, dep+1), (v-rv/2, rv/2, t, rt, dep+1)]
        else: st += [(v, rv, t+rt/2, rt/2, dep+1), (v, rv, t-rt/2, rt/2, dep+1)]
    return 'ok', worst, cnt, None
# ---------- data ----------
def load(cells='cells.jsonl', above='above.jsonl'):
    """the checks use only y, kappa, a, b, x-interval, L, X0; G, ident, lines and capmax are kept for comparison."""
    out = []
    for f in (cells, above):
        for line in open(f, encoding='utf-8'):
            r = json.loads(line)
            for kind in ('pure', 'cap'):
                if kind in r and r[kind].get('y') and r['ok']:
                    z = r[kind]; nm = ('C' if f == above else {'pure': 'A', 'cap': 'B'}[kind])
                    out.append(dict(kind=nm, L=z['L'], X0=z['X0'], a=z['a'], b=z['b'], y=z['y'], kappa=z['kappa'], x=z['x'], G=z.get('G'), ident=z['ident'], lines=z['lines'], capmax=r.get('capmax')))
    return out
def fun(d, **ch):
    d = {**d, **ch}; return Fun('%s %s %s %s' % (d['kind'], d['a'], d['b'], d['x'][0]), d['L'], d['X0'], Q(d['a']), Q(d['b']), [Q(v) for v in d['y']], Q(d['kappa']), Q(d['x'][0]), Q(d['x'][1]))
def boxes(X0=40):
    """(l, centre, radius) : light scalar range [1, 3] with radius 1/32, 1/16 ; the rest with radius 1/8."""
    o = []
    x = fmpq(1)
    while x < 3: r = fmpq(1, 32) if x < fmpq(3, 2) else fmpq(1, 16); o.append((0, x+r, r)); x += 2*r
    for l in range(0, X0, 2):
        x = fmpq(3 if l == 0 else l+1)
        while x < X0: o.append((l, x+fmpq(1, 8), fmpq(1, 8))); x += fmpq(1, 4)
    return o
def ranges(F):                                                           # what has to be covered for this functional
    return [(0, F.x1, F.x2)]+[(l, fmpq(3 if l == 0 else l+1), fmpq(F.X0)) for l in range(0, F.X0, 2) if (3 if l == 0 else l+1) < F.X0]
