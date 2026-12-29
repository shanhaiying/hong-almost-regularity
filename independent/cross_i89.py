"""Cross-check the ordinary and short polynomials, without sharing their construction."""
from pathlib import Path
from fractions import Fraction
from runpy import run_path
from sys import argv
from collections import Counter
if not __debug__:raise RuntimeError('Assertions must be enabled')

def compare(path):
    program=run_path(path)
    ordinary=run_path(str(Path(__file__).with_name('reference_i89.py')))['certify']()
    short=run_path(str(Path(__file__).with_name('short_ref_i87.py')))['certify']()
    totals=Counter()
    def sparse(f):
        assert all(k==0 for i,j,k in f)
        return {(i,j):Fraction(str(a)) for (i,j,k),a in f.items() if a}
    def key(f):
        return tuple(sorted((pos,str(a)) for pos,a in (program['ZERO']+f).items() if a))
    def long_check(label,P,F,sizes):
        row=ordinary.pop(label)
        assert sparse(P)==row['P'] and sparse(F)==row['F'],label
        assert sizes==row['sizes'],(label,sizes,row['sizes'])
        totals['P']+=len(P)
        totals['F']+=len(F)
        totals['ordinary']+=sum(sizes)
        totals['faces']+=1
    def short_check(group,args,P,low,size):
        row=short.pop((group,tuple(key(f) for f in args)))
        assert key(P)==row['raw'] and key(low)==row['lower'] and size==row['size']
        totals['short']+=size
        totals['faces']+=1
    program['run'](long_check,short_check)
    assert not ordinary and not short
    print(totals)
    assert totals==Counter(P=915,F=729,ordinary=506,short=171,faces=36)
    print('C2: 26 ordinary and 10 short endpoints, 677 positions.')
    print('All P,F coefficients, six ordinary array lengths and short expansions agree.')

if __name__=='__main__':
    compare(argv[1])
