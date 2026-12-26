"""Exact fixed-witness comparisons. All decisions precede display rounding."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
if not __debug__: raise RuntimeError("Assertions required")
def lo(x):
    n=10**18
    return F(isqrt(x.numerator*n*n//x.denominator),n)
def hi(x):return lo(x)+F(1,10**18)
C=F('10.113458')
D2=1-6*F('.19')*F('.704343')
Q=F('.03170917')
rows=Path(__file__).with_name("cover.txt").read_text().splitlines()
def old(e):
    return (lo(1-12*e)+F('.1549'))*lo(1-67*e*e/12)-C*e
def upper(e):
    return (hi(1-12*e)+F('.1549'))*hi(1-67*e*e/12)-C*e
left=F('.06')
right=F('.06346')
assert old(left)>0 and upper(right)<0
for _ in range(40):
    t=(left+right)/2
    if old(t)>0:left=t
    else:
        assert upper(t)<0
        right=t
assert F('.06320040099')<left<right<F('.06320040101') and upper(F('.06346'))<F('-.00582')
print("old bulk, same G: crossing bracket",left,right)
print("old transfer margin upper %.10f"%float(upper(F('.06346'))))
for j,(s,g,i) in enumerate(zip(['.06346','.06688','.0715','.07226','.073'],
                              ['.1549','.0981','.0239','.0119','.00025'],[0,35,70,109,149])):
    e=F(s)
    base=F('.05925' if j else '.059')
    assert 4*e>F('.237')
    q=2*e/3
    T,a,b=map(F,rows[i].split())
    assert T==F('.225') and a==b and a*b*q<Q<a*b*q*F('1.01')
    # Same cap and a uniform isotropic refit up to R=.45.
    # An upper bound on a gives a lower bound on the chord at the endpoint.
    u=F('.45')*(1-hi(Q/q))
    assert 0<u<1
    loss=3*(3*u-u**3)
    deficit=loss+F(g)-hi(D2)
    assert deficit>F(['.2540','.2877','.3250','.3303','.3352'][j])
    assert (a*b*q*F('1.01')-Q)*10**6>317
    print(s,'relative %.2f%%'%float(100*(e/base-1)),
          'cap excess at 1.01q %.9f'%float(a*b*q*F('1.01')-Q),
          'isotropic deficit lower %.7f'%float(deficit))
e=F('.0731')
assert 2*e*a*b/3>Q and (C*e)**2>(1-67*e**2/12)*F('.75025')**2
print('Frozen .0731 fails the first cap and transfer tests.')
# Old determinant in ascending powers of the spectral variable, #6451 Appendix A.
import sympy as S
u,k,b=S.symbols('u k b')
P=[u**7*(u+16)/4096, u**5*(u+1)*(u+8)/128, u**4*(u+3)*(3*u+10)/32,
   u**3*(9*u**2+51*u+80)/16,u**2*(65*u**2+328*u+376)/32,
   u*(u+3)*(9*u+8)/2,2*(u+2)*(3*u+1),4*(u+1),1]
def old_det(x):
    return sum(p*x**j for j,p in enumerate(P))
shift=S.Poly(old_det(-k*u**2+b*u**3),u)
assert all(shift.nth(j)==0 for j in range(7))
assert S.expand(shift.nth(7)-S.Rational(1,256)+k/16)==0
assert S.expand(shift.nth(8).subs(k,S.Rational(1,16))-b/16+S.Rational(1,2048))==0
print('Fixed spin loading: scalar subtraction has quadratic coefficient at most 1/16.')
