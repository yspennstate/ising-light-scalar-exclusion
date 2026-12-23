# rrun.py OUT NPROC sel : driver.  sel = 'all' or comma list of indices into the list of functionals, or 'controls'.
import sys, os, time, json
from fractions import Fraction
from multiprocessing import Pool
from rv import *
EMAX, K = int(os.environ.get("EMAX", 72)), 34
def task(b):
    l, c, r = b; t = time.time(); M = moments(l, c, r, EMAX, K); tm = time.time()-t; W = [M[IX[0, 0], k] for k in range(K+1)]; out = []
    for i, F in enumerate(FS):
        for (ll, lo, hi) in RG[i]:
            if ll != l: continue
            a, z = max(lo, c-r), min(hi, c+r)
            if a > z or (a == z and lo != hi): continue
            assert c-r+int((EMAX*c.q-c.p)//c.q)+1 >= F.X0
            S = apply(F, M); s = decide(S, W, a-c, z-c, F.W); out.append((i, l, str(a), str(z), s[0], s[1], s[2], None if s[3] is None else ff(c)+s[3], sample(S, W, a-c, z-c, F.W)))
    return out, tm, time.time()-t
def ttask(i): t = tail(FS[i]); return i, tuple(t), float(FS[i].identity()), (float(FS[i].Glow()) if FS[i].kappa != 0 else None)
def setup(sel):
    global FS, RG
    R = load()
    R.sort(key=lambda d: (Fraction(d['a']), d['kind'], Fraction(d['x'][0])))
    if sel == 'controls':
        D = []; base = [d for d in R if d['kind'] == 'A']; pick = (base[0], base[len(base)//2], base[-1]); caps = {d['a']: d for d in R if d['kind'] == 'B'}
        for d in pick:
            c = caps[d['a']]; y = [Q(v) for v in d['y']]; q = Q(d['a'])*2; a2 = str(q)
            D += [{**d, 'tag': 'as stored'}, {**d, 'tag': "light scalar from 2D'", 'x': [a2, d['x'][1]]}, {**d, 'tag': 'light scalar to 1.45', 'x': [d['x'][0], '1.45']}, {**d, 'tag': 'sign of y reversed', 'y': [str(-v) for v in y]},
                  {**d, 'tag': 'first coefficient x 1.001', 'y': [str(y[0]*fmpq(1001, 1000))]+d['y'][1:]}, {**d, 'tag': 'last coefficient x 1.01', 'y': d['y'][:-1]+[str(y[-1]*fmpq(101, 100))]},
                  {**c, 'tag': 'cap functional, kappa = 0', 'kappa': '0'}, {**d, 'tag': "D' cell moved by +0.01", 'a': str(Q(d['a'])+fmpq(1, 100)), 'b': str(Q(d['b'])+fmpq(1, 100))}]
        R = D
    elif sel != 'all': R = [R[int(i)] for i in sel.split(',')]
    FS = [fun(d) for d in R]; RG = [ranges(F) for F in FS]; return R

if __name__ == '__main__':
    out, npr, sel = sys.argv[1], int(sys.argv[2]), sys.argv[3]; os.nice(15); open(out+'.pid', 'w').write(str(os.getpid())); t0 = time.time(); R = setup(sel)
    B = [b for b in boxes(max(F.X0 for F in FS))]; print('functionals', len(FS), 'boxes', len(B), flush=True)
    print('EMAX', EMAX, flush=True)
    res = [dict(tag=d.get('tag', ''), kind=d['kind'], a=d['a'], b=d['b'], x=d['x'], L=d['L'], X0=d['X0'], firstG=d['G'], firstid=d['ident'], capmax=d['capmax'], firstworst=max(float(s.split('worst')[1].split()[0]) for s in d['lines'] if 'worst' in s), bad=[], worst=-1e300, where=None, n=0, samp=-1e300, sampat=None, cover={}) for d in R]
    with Pool(npr, setup, (sel,)) as p:                                                 # forked after setup, so FS and RG are shared
        for i, t, idn, g in p.imap_unordered(ttask, range(len(FS))): res[i].update(tail=t, ident=float(idn), G=None if g is None else float(g))
        print('tails done %.0f s' % (time.time()-t0), [r['tail'][0] for r in res if r['tail'][0] != 'ok'], flush=True); k = 0; tm = 0
        for o, a, c in p.imap_unordered(task, B, chunksize=2):
            k += 1; tm += a
            for i, l, lo, hi, s, w, n, wh, sm in o:
                q = res[i]; q['n'] += n
                if sm > q['samp']: q['samp'] = sm; q['sampat'] = (l, lo, hi)
                q['cover'].setdefault(l, []).append((lo, hi))
                if s != 'ok': q['bad'].append((l, s, w, wh))
                elif w > q['worst']: q['worst'] = w; q['where'] = (l, lo, hi)
            if k % 100 == 0: print(k, 'boxes %.0f s, moments %.0f s cpu, bad %d' % (time.time()-t0, tm, sum(len(r['bad']) for r in res)), flush=True)
    for q, F, rg in zip(res, FS, RG):                                    # coverage, exact
        ok = True
        for l in sorted({r[0] for r in rg}):
            iv = sorted((Q(a), Q(b)) for a, b in q['cover'].get(l, []))
            for ll, lo, hi in rg:
                if ll != l: continue
                x = lo
                for a, b in iv:
                    if a <= x and b > x: x = b
                ok &= x >= hi
        q['covered'] = bool(ok); del q['cover']; q['ok'] = ok and not q['bad'] and q['tail'][0] == 'ok' and q['ident'] < 0 and not math.isnan(q['worst'])
        q['nbad'] = len(q['bad']); q['bad'] = sorted(q['bad'], key=lambda z: -z[2])[:4]
        print('PASS' if q['ok'] else 'FAIL', q['kind'], q['tag'], q['a'], q['b'], q['x'], 'worst %.3e at %s (first program %.3e), sampled %.3e at %s' % (q['worst'], q['where'], q['firstworst'], q['samp'], q['sampat']), 'ident %.4e (%.4e)' % (q['ident'], q['firstid']), 'G', q['G'], q['firstG'], 'tail', q['tail'], 'covered', q['covered'], 'bad', q['nbad'], q['bad'][:2], flush=True)
    json.dump(res, open(out+'.json', 'w')); print('passed', sum(r['ok'] for r in res), 'of', len(res), '%.0f s' % (time.time()-t0))
