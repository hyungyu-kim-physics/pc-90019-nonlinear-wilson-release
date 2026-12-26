"""Independent exact verification. Run python3 -I verify.py. No optimized mode."""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt
import sympy as S
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
U,c,d=map(F,(".19",".536521",".167822"))
# Build covariant bit flips, then assemble opposite paths as matrix products.
def coeff(t,bulk):
    I=S.eye(4)
    z=S.expand_complex((1+S.I*t)/(1-S.I*t))
    if bulk: z=S.expand(z*z)
    H=S.zeros(4)
    V=S.zeros(4)
    H[0,1]=H[1,0]=H[2,3]=H[3,2]=1
    V[0,2]=V[2,0]=1
    V[1,3]=z
    V[3,1]=S.conjugate(z)
    A=S.diag(1,-1,1,-1)
    B=S.diag(1,1,-1,-1)
    X=S.Matrix([[0,1],[1,0]])
    Y=S.diag(1,-1)
    k=S.kronecker_product
    L=k(A,X)+k(B,Y)
    R=-k(A*B,X*Y)+k(A,X)-k(B,Y)
    Q=k((I-H-V)/2+(H*V+V*H)/4,S.eye(2))+R*k(H*V-V*H,S.eye(2))/4
    u=4*t/(1+t*t)
    Q+=4*u/(8+u)*S.eye(8)+u*L/4 if bulk else S.Rational(U)*(S.Rational(c)*S.eye(8)+S.Rational(d)*L)
    assert Q==Q.H
    # Newton identities via traces, not symbolic Laurent expansion.
    a=[S.Integer(1)]
    traces=[0]
    power=S.eye(8)
    for j in range(1,9):
        power=(power*Q).applyfunc(S.expand)
        traces.append(power.trace())
        a.append(sum((-1)**(i-1)*a[j-i]*traces[i] for i in range(1,j+1))/j)
    assert all(v.is_Rational for v in a)
    if bulk:
        # Confirm the translation of the #6451 polynomial, coefficient by coefficient.
        old=[u**7*(u+16)/4096,u**5*(u+1)*(u+8)/128,u**4*(u+3)*(3*u+10)/32,
             u**3*(9*u**2+51*u+80)/16,u**2*(65*u**2+328*u+376)/32,
             u*(u+3)*(9*u+8)/2,2*(u+2)*(3*u+1),4*(u+1),1]
        shift=-u**2/(16+2*u)
        for i in range(9):
            assert a[8-i]==sum(old[j]*S.binomial(j,i)*shift**(j-i) for j in range(i,9))
        y=2*t/(1-t)**2
        return y,[v*((1+y)*(16+20*y))**8 for v in a]
    return S.Rational(U)**2-4*t*t/(1+t*t),a

def reconstruct(bulk):
    # After composing with t, a common denominator gives degree <=48 or <=16.
    m,n=(17,49) if bulk else (5,17)
    data=[coeff(S.Rational(j,53),bulk) for j in range(n)]
    V=S.Matrix([[y**i for i in range(m)] for y,_ in data])
    W=S.Matrix([a for _,a in data])
    P=V[:m,:].inv()*W[:m,:]
    assert V*P==W and min(P)>=0 and P[0,0]>0
    nz=[v for v in P if v]
    assert len(nz)==(129 if bulk else 21)
    print('bulk' if bulk else 'cap',n,'identities, positive coefficients',len(nz),'min',min(nz))
reconstruct(True)
reconstruct(False)
assert F(32,81)**2>F(1,8)
C=F('10.113458')
orders=list(permutations(range(4)))
ratios=[[0,414789228,267109309,229474108],[0,40336266,59754737,70072510]]
moments=set()
for bits in product([0,1],repeat=4):
    paths=[tuple(i for i in p if bits[i]) for p in orders]
    moment=F(sum(sum(q.index(i)>q.index(j) for l,i in enumerate(p) for j in p[l+1:])**2 for p in paths for q in paths),576)
    moments.add(moment)
    a=[]; b=[]
    for i,h in enumerate(bits):
        m=sum(bits)-h
        def charge(wrap):
            if not m:return 0
            cost=0
            for p in orders:
                word=[j for j in p if j!=i and bits[j]]
                if wrap:word.insert(sum(bits[j] for j in p[:p.index(i)]),i)
                word.append(i)
                target=([i,i]+[j for j in word if j!=i]) if wrap else [j for j in p if bits[j] or j==i]
                for l,j in enumerate(target):
                    r=word.index(j,l)
                    cost+=r-l
                    word.insert(l,word.pop(r))
                assert word==target
            assert F(cost,24)==F(m*(1+2*wrap),2)
            r=F(ratios[wrap][m],10**8)
            return F(cost,24)*(r if wrap==h else 1/r)
        a.append(charge(h)); b.append(charge(1-h))
    slack=2*C-sum(a)-sum(b)
    assert slack>0 and slack**2>sum((v-w)**2 for v,w in zip(a,b))
assert moments=={0,F(1,2),F(19,6),F(67,6)}
print('all 16 sites, 24 path orders and 576 order pairs per site passed')
scale=10**22
def low(t):
    assert t>=0
    return F(isqrt(t.numerator*scale**2//t.denominator),scale)
def high(t):return low(t)+F(1,scale)
def f(t):return 3*t-t**3
cap=F('.03170917')
D=low(1-6*(c+d)*U)
assert f(2*cap)<U and D>F('.44390')
data=iter(Path(__file__).with_name('cover.txt').read_text().splitlines())
for E,A,G,count in [('06346','4944','1549',35),('06688','587','0981',35),('0715','71','0239',39),('07226','73','0119',40),('073','75','00025',36)]:
    e,g,s=[F('.'+v) for v in (E,A,G)]
    q=2*e/3
    assert 3*(3*q/2)**2<F(4,9)
    if count==35 and E=='06346':assert 1-96*e/(8+e)>g*g
    L=F(0)
    margins=[]
    for j in range(count):
        T,a,b=map(F,next(data).split())
        assert 0<b<=a<=1 and L<T<=1
        if j==count-1:
            assert L==F('.45') and T==a==1
            p=q/L
            den=1-(1-b*b)*p*p
            assert b*q<cap*den and (1+b)*p*p<1
            chord2=2-2*(1-(1-b)*p*p)/high(den)
            v,w=F(0),high(chord2)
        else:
            assert a*b*q<cap and T<=F('.45')
            if j==0:assert T==F('.225') and a==b
            def chord(z):
                assert 0<=z<=T*T
                h=T*T-z
                dot=a*h+b*z+low((1-T*T)*(1-a*a*h-b*b*z))
                return high(2-2*dot)
            v=chord(0)
            w=chord((q/L)**2 if L else 0)
        assert max(v,w)<F(1,10)
        x,y=f(v),f(w)
        margins.append(D-s-(x+3*y+high(x*x+3*y*y))/2)
        L=T
    transfer=(g+s)*low(1-67*e*e/12)-C*e
    checks={'06346':('7.93',158),'06688':('7.61',103),'0715':('8.43',237),
            '07226':('13.07',207),'073':('7.64',721)}
    m1,m2=checks[E]
    assert min(margins)*10**6>F(m1) and transfer*10**6>m2
    print(E,count,'minimum comparison margin, transfer margin (rounded)',format(float(min(margins)),'.8g'),format(float(transfer),'.8g'))
assert next(data,None) is None
print('PASS')
