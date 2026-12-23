# rzoom.py index l D0 D1 : fine scan of S/W for one functional, several level cuts, no subdivision, point values in Arb
import sys
from fractions import Fraction
from rv import *
R = load(); R.sort(key=lambda d: (Fraction(d['a']), d['kind'], Fraction(d['x'][0])))
d = R[int(sys.argv[1])]; l = int(sys.argv[2]); lo, hi = Q(sys.argv[3]), Q(sys.argv[4]); F = fun(d); print(F.name, F.b, 'levels used by the first program beyond X0:', [s for s in d['lines'] if s.startswith('spin %d ' % l)])
for Emax in (72, 100, 140):
    best = None; ctx.cap = 1; NP = 60; NU = 8
    for i in range(NP+1):
        D = lo+(hi-lo)*fmpq(i, NP); T = [arb(0)]*len(EQ)
        for n, lev in levels(l, arb_series([A(D)]), 0, int((Emax*D.q-D.p)//D.q)):
            E = A(D)+n; pw = [ipow(E, e) for e in range(LMAX+1)]
            for q in range(LMAX//2+1):
                s = sum((a[0]*ipow(arb(j*(j+1)), q) for j, a in lev.items()), arb(0))
                for e in range(LMAX-2*q+1): T[IX[e, q]] = T[IX[e, q]]+s*pw[e]
        S = [sum((c*t for c, t in zip(row, T)), arb(0)) for row in F.CA]
        for k in range(-NU, NU+1):
            v = sum((S[m]*ipow(F.W*k/NU, m) for m in range(F.n+1)), arb(0))/T[IX[0, 0]]
            if best is None or v > best[0]: best = (v, ff(D), k)
    print('E up to', Emax, 'largest value', best[0].str(6), 'at D = %.5f, u = %d/%d of the half width' % (best[1], best[2], NU), flush=True)
