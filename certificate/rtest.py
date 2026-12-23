# Known-answer tests for rv.py
import time, math, random
from fractions import Fraction as Fr
from rv import *
t0 = time.time(); ctx.prec = 1200
# T1: p_{m,k} against the function itself: ((1-z)(1-zb))^D' s^E P_j(cos phi) at small t, b
def legendre(j, x):
    a, b = arb(1), x
    if j == 0: return a
    for n in range(1, j): a, b = b, ((2*n+1)*x*b-n*a)/(n+1)
    return b
worst = 0.
for E, j, d in ((Q('5.3'), 2, Q('0.507')), (Q('17.25'), 9, Q('0.5295')), (Q('40.1'), 33, Q('0.5'))):
    t, b = A(Q('0.0011')), A(Q('0.0000023')); s2 = ((1+t)**2-b)/4; f = (((1-t)**2-b)/4)**A(d)*(s2**(A(E)/2))*legendre(j, (1+t)/(2*s2.sqrt()))
    tot = arb(0); J = arb(j*(j+1))
    for k in range(0, 6):
        for m in range(0, 13-2*k):
            tot += t**m*b**k*sum((A(v)*A(E)**e*J**q*A(d)**c for (e, q, c), v in pmk(m, k).items()), arb(0))
    tot = tot*arb(4)**(-A(d))*arb(2)**(-A(E)); worst = max(worst, abs(float(tot/f-1)))
print('T1 p_mk against the function: worst relative residue %.1e (truncation of order 13 at t = 1e-3)' % worst, flush=True)
# T2: Casimir equation, exact.  D, l even integers: every s^E P_j is a polynomial in z, zb.
def leg(j):                                                              # P_j coefficients
    a, b = [Fr(1)], [Fr(0), Fr(1)]
    if j == 0: return a
    for n in range(1, j):
        c = [Fr(0)]*(n+2)
        for i, v in enumerate(b): c[i+1] += Fr(2*n+1, n+1)*v
        for i, v in enumerate(a): c[i] -= Fr(n, n+1)*v
        a, b = b, c
    return b
def term(E, j):                                                          # s^E P_j(cos phi), cos phi = (z+zb)/(2 s)
    o = {}
    for i, v in enumerate(leg(j)):
        if v:
            p = (E-i)//2; assert (E-i) % 2 == 0 and p >= 0
            for u in range(i+1): k = (p+u, p+i-u); o[k] = o.get(k, Fr(0))+v*math.comb(i, u)/Fr(2)**i
    return o
def casimir(f):                                                          # (z-zb) times the operator
    o = {}
    def ad(a, b, v): o[a, b] = o.get((a, b), Fr(0))+v
    for (a, b), v in f.items():
        for x, y, c in ((a, b, v*a*(a-1)), (a+1, b, -v*a*a), (a, b, v*b*(b-1)), (a, b+1, -v*b*b)): ad(x+1, y, c); ad(x, y+1, -c)
        ad(a, b+1, v*a); ad(a+1, b+1, -v*a); ad(a+1, b, -v*b); ad(a+1, b+1, v*b)
    return o
def check_casimir(D, l, N):
    g = {}; c = Fr(D*(D-3)+l*(l+1), 2); ctx.cap = 1; S = arb_series([D])
    cur = {l: Fr(1)}; lv = {0: cur}
    for n in range(1, N+1):                                              # exact copy of the recursion, compared with levels() below
        E = D+n-1; new = {}
        for j in range(l-n if l >= n else (n-l) % 2, l+n+1, 2):
            C = n*(2*D+n-3)+(j-l)*(j+l+1); a = Fr(0)
            if j-1 in cur: a += cur[j-1]*(E+j-1)**2*Fr(j, 2*j-1)
            if j+1 in cur: a += cur[j+1]*(E-j-2)**2*Fr(j+1, 2*j+3)
            new[j] = a/C if C else Fr(D-l-1)*Fr(l, 2*(2*l+1))
        cur = new; lv[n] = cur
    for n, lev in levels(l, S, 0, N):
        for j, a in lev.items(): assert (a[0]*arb(2)**n-A(fmpq(lv[n][j].numerator, lv[n][j].denominator))).contains(0) and float(abs(a[0]).rel_accuracy_bits()) > 200
    for n in lv:
        for j, a in lv[n].items():
            for k, v in term(D+n, j).items(): g[k] = g.get(k, Fr(0))+a*v
    r = casimir(g)
    for (a, b), v in g.items(): r[a+1, b] = r.get((a+1, b), Fr(0))-c*v; r[a, b+1] = r.get((a, b+1), Fr(0))+c*v
    return all(v == 0 for (a, b), v in r.items() if a+b <= D+N+1), sum(1 for (a, b) in r if a+b <= D+N+1)
for D, l in ((4, 0), (6, 0), (4, 2), (8, 2), (6, 4), (10, 6)): print('T2 Casimir equation exact, D=%d l=%d, 8 levels:' % (D, l), check_casimir(D, l, 8), flush=True)
# T3: generalised free field, coefficients obtained by subtracting blocks from G itself (no closed formula used).
def gff_test(dstr, funs, MM=72):
    d = A(Q(dstr)); ctx.cap = 1
    # G = 1 + s^(2d) (1 + sum_M s^M C_M^(d)(cos phi)) ; Gegenbauer -> Legendre by the three-term recurrences on Legendre coefficients
    def mulx(v):
        o = [arb(0)]*(len(v)+1)
        for j, a in enumerate(v):
            o[j+1] = o[j+1]+a*(j+1)/(2*j+1)
            if j: o[j-1] = o[j-1]+a*j/(2*j+1)
        return o
    C = [[arb(1)], [arb(0), 2*d]]
    for M in range(2, MM+1):
        a = mulx(C[-1]); b = C[-2]; C.append([(2*(M+d-1)*a[i]-((M+2*d-2)*b[i] if i < len(b) else 0))/M for i in range(len(a))])
    rem = {(M, j): v*arb(2)**(-M) for M in range(MM+1) for j, v in enumerate(C[M]) if (M-j) % 2 == 0}; rem[0, 0] = rem[0, 0]+1     # carries 2^-M
    full = dict(rem); neg = 0; und = 0; odd = 0.; ops = []
    for M in range(0, MM+1):
        for l in range(M, -1, -1):
            if (M-l) % 2: continue
            p = rem[M, l]
            if M % 2: odd = max(odd, float(abs(p).upper())/float(abs(full[M, l]).upper()+arb(2)**-200)); continue
            neg += bool(p < 0); und += not (p > 0 or p < 0)
            ops.append((M, l, p))
            if M+1 > MM: continue
            for n, lev in levels(l, arb_series([2*d+M]), 0, MM-M):
                for j, a in lev.items(): rem[M+n, j] = rem.get((M+n, j), arb(0))-p*a[0]
    print("T3 free field D' = %s: %d operators, certified negative coefficients %d, sign undetermined %d, largest left-over at odd levels (relative) %.1e" % (dstr, len(ops), neg, und, odd), flush=True)
    for F in funs:
        u = Q(dstr)-(F.a+F.b)/2; co = [sum((F.CA[i][k]*A(u)**i for i in range(F.n+1)), arb(0)) for k in range(len(EQ))]; co[IX[0, 0]] = co[IX[0, 0]]+F.sh
        P = lambda E, J: sum((c*E**e*arb(J)**q for c, (e, q) in zip(co, EQ)), arb(0))
        tot = arb(0); size = arb(0); g = arb(0); f = arb(2)**(-2*d); light = arb(0)
        for M, l, p in ops:
            S = arb(0); W = arb(0)
            for n, lev in levels(l, arb_series([2*d+M]), 0, MM-M):
                for j, a in lev.items(): S = S+a[0]*P(2*d+M+n, j*(j+1)); W = W+a[0]
                if M+n >= MM: break
            tot = tot+f*p*S; size = size+abs(f*p*S); g = g+f*p*W
            if M == 0: light = f*p*S
        idn = P(arb(0), 0); print('   %-26s G-1-(1+4^-d) = %.1e, sum rule %.2e, identity %.3e, light scalar %.3e, sizes %.2e' % (F.name, float(g-1-f), float(tot+idn), float(idn), float(light), float(size)), flush=True)
def enclosure():
    """T4: the Taylor model on a box must contain moments computed directly at other points of the box."""
    random.seed(3); bad = 0; n = 0; p0 = ctx.prec; ctx.prec = PREC
    for l, c, r in ((0, fmpq(33, 32), fmpq(1, 32)), (0, fmpq(41, 16), fmpq(1, 16)), (2, fmpq(25, 8), fmpq(1, 8)), (12, fmpq(133, 8), fmpq(1, 8)), (30, fmpq(249, 8), fmpq(1, 8))):
        for K in (6, 34):
            M = moments(l, c, r, 72, K)
            for z in range(4):
                d = r*fmpq(random.randrange(-1000, 1001), 1000); N0 = int((72*c.q-c.p)//c.q); T = [arb(0)]*len(EQ); ctx.cap = 1
                for k, lev in levels(l, arb_series([A(c+d)]), 0, N0):
                    for j, a in lev.items():
                        for i, (e, q) in enumerate(EQ): T[i] = T[i]+a[0]*ipow(A(c+d)+k, e)*arb(j*(j+1))**q if j or q == 0 else T[i]
                for i in range(len(EQ)):
                    v = arb_poly([M[i, k] for k in range(K+1)])(A(d)); n += 1; bad += not v.overlaps(T[i])
    print('T4 Taylor models against direct values: %d comparisons, %d outside' % (n, bad), flush=True); ctx.prec = p0
if __name__ == '__main__':
    enclosure()
    R = load(); fs = lambda a: [fun(d) for d in R if d['a'] == a]
    print('functionals', len(R))
    gff_test('0.5003', fs('1/2')); gff_test('0.5201', [f for f in (fun(d) for d in R) if f.a < Q('0.5201') < f.b]); gff_test('0.52945', [f for f in (fun(d) for d in R) if f.a < Q('0.52945') < f.b])
    print('%.0f s' % (time.time()-t0))
