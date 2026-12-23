# size of the remainder and timing
import time
from rv import *
R = load()
for l, c, r in ((0, fmpq(33, 32), fmpq(1, 32)), (0, fmpq(25, 8), fmpq(1, 8)), (2, fmpq(25, 8), fmpq(1, 8))):
    for K in (24, 34):
        t = time.time(); M = moments(l, c, r, 72, K); tm = time.time()-t
        print(l, c, K, "%.1f s" % tm, M[IX[0, 0], 0].str(8), 'remainder', float((abs(M[IX[15, 0], K])*A(r)**K).upper()), 'value', float(M[IX[15, 0], 0]), flush=True)
    t = time.time(); n = 0
    for d in R[:40]:
        F = fun(d); lo, hi = (max(F.x1, c-r), min(F.x2, c+r)) if c < 3 else (c-r, c+r)
        if lo > hi: continue
        n += 1; s = decide(apply(F, M), [M[IX[0, 0], k] for k in range(35)], lo-c, hi-c, F.W)
        if n < 5: print(F.name, s, flush=True)
    print(n, 'functionals %.1f s' % (time.time()-t), flush=True)
F = fun(R[0]); t = time.time(); print(tail(F), F.identity(), R[0]["ident"], '%.1f s' % (time.time()-t))
