# index of the functionals in the order used by rrun.py, with the tight ones
from fractions import Fraction
from rv import load
R = load(); R.sort(key=lambda d: (Fraction(d['a']), d['kind'], Fraction(d['x'][0])))
w = lambda d: max(float(s.split('worst')[1].split()[0]) for s in d['lines'] if 'worst' in s)
I = list(enumerate(R)); print(len(R), I[0][1]['kind'], I[-1][1]['kind'], I[-1][1]['a'])
print('cap margin', sorted((d['G']-d['capmax'], i, d['a'], d['b']) for i, d in I if d['kind'] == 'B')[:5])
print('largest functional value', sorted((w(d), i, d['kind'], d['a']) for i, d in I)[-6:])
print('identity nearest zero', sorted((d['ident'], i, d['kind'], d['a']) for i, d in I)[-4:])
print('index by cell', [(i, d['kind'], d['a']) for i, d in I if d['a'] in ('1/2', '4037/8000', '4157/8000', '1057/2000', '847/1600')])
