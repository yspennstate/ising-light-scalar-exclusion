# rfinal.py all100.json : joins in exact arithmetic, the cap in ball arithmetic over whole cells, one row per cell.
import sys, json
from rv import *
R = json.load(open(sys.argv[1])); H = {}
for r in R: H.setdefault((r['kind'], r['a'], r['b']), []).append(r)
def cells(kind): return sorted(((Q(a), Q(b)) for k, a, b in H if k == kind), key=lambda c: (ff(c[0])))
def joined(c): return all(u[1] == v[0] for u, v in zip(c, c[1:]))
cA, cB, cC = cells('A'), cells('B'), cells('C')
print('A cells', len(cA), 'from', cA[0][0], 'to', cA[-1][1], 'joined', joined(cA), '| B the same cells', cA == cB, '| C', len(cC), 'to', cC[-1][1], 'joined', joined(cC), 'last = 0.5295:', cA[-1][1] == Q('0.5295'), 'C last = 0.510125:', cC[-1][1] == Q('0.510125'))
bad = 0
for (k, a, b), v in H.items():
    if k != 'A': continue
    B = H['B', a, b][0]; A_ = v[0]
    ok = len(v) == 1 and len(H['B', a, b]) == 1 and Q(B['x'][0]) == 2*Q(a) and B['x'][1] == A_['x'][0] and Q(A_['x'][1]) == Q('1.23')
    if ('C', a, b) in H: iv = sorted(((Q(x['x'][0]), Q(x['x'][1])) for x in H['C', a, b]), key=lambda t: ff(t[0])); ok &= len(iv) == 2 and iv[0][0] == Q('1.23') and iv[0][1] == iv[1][0] and iv[1][1] == 3
    bad += not ok
print('cells whose x-intervals do not join as 2a..xc..1.23(..3):', bad)
def J(s): return arb(4)**(-s)*arb(3).gamma()*(arb(3)/2-s).gamma()/((arb(3)/2).gamma()*(3-s).gamma())
def cap(p):
    k = (1+1/arb(3).sqrt())/3; return 2+arb(2)**(-p)-arb(2)**p*(-2*p).exp()/(6*k*J(p)*J(p/2)**4)
def capmax(a, b, N=64):
    m = None
    for i in range(N):
        lo = a+(b-a)*fmpq(i, N); w = (b-a)/N; p = 2*(A(lo+w/2)+arb(0, 1)*A(w/2)); u = cap(p).upper()
        if not u.is_finite(): return arb('inf')
        m = u if m is None or u > m else m
    return m
print('control: gap(1) =', (2+arb(1)/2-cap(arb(1))).str(8))
rows = []; mm = None
for a, b in cA:
    f = lambda k: H[k, str(a), str(b)] if (k, str(a), str(b)) in H else []
    q, r = f('A')[0], f('B')[0]; c = float(capmax(a, b)); m = r['G']-c; mm = m if mm is None or m < mm else mm; t = r['firstG']-r['capmax']
    rows.append('| %.6f to %.6f | %d | %.4f | %.1e | %.1e | %.1e | %.5f | %.5f | %.5f | %s |' % (ff(a), ff(b), q['L'], ff(Q(q['x'][0])), q['firstworst'], q['worst'], q['samp'], t, m, c, 'pass' if q['ok'] and r['ok'] and m > 0 else 'FAIL'))
print('smallest margin over the cap', mm, 'rows', len(rows), 'passes', sum('pass' in x for x in rows))
print("| D' cell | order | xc | (a) bound, first program | (a) bound, second program | (a) largest sampled value | (b) G - cap, first program | (b) G - cap, second program | cap (ball, whole cell) | |\n|---|---|---|---|---|---|---|---|---|---|"); print('\n'.join(rows))
print("\n| D' cell | x | bound, first program | bound, second program | largest sampled | |\n|---|---|---|---|---|---|")
for a, b in cC:
    for q in sorted(H['C', str(a), str(b)], key=lambda z: ff(Q(z['x'][0]))): print('| %.6f to %.6f | %.2f to %.2f | %.1e | %.1e | %.1e | %s |' % (ff(a), ff(b), ff(Q(q['x'][0])), ff(Q(q['x'][1])), q['firstworst'], q['worst'], q['samp'], 'pass' if q['ok'] else 'FAIL'))
