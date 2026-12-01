"""Exact four-class CC/TC separation certificate. Python 3 + SymPy."""
import sympy as s
from itertools import combinations
from math import factorial
p=s.symbols('a b c d'); z,u,v,w=s.symbols('z u v w')
terms=[(1,0,0,0,-401877),(2,0,0,0,216074),(1,1,0,0,3106353),
 (3,0,0,0,185803),(1,0,1,0,-11104661),(2,1,0,0,-2652632),
 (1,0,0,1,69955912),(1,2,0,0,-2804696),(2,0,1,0,15384136),
 (1,1,1,0,3073408),(2,0,0,1,-139958784),(1,0,2,0,11401984),
 (1,1,0,1,3283456),(2,1,1,0,7096320)]
e=[sum(s.prod(q) for q in combinations(p,i)) for i in (2,3,4)]
r=[s.Poly(s.prod(p)*sum(coef*(4*pi**j-sum(q**j for q in p))*e[0]**a*e[1]**b*e[2]**c
 for j,a,b,c,coef in terms),*p) for pi in p]
L=sum(abs(t[-1]) for t in terms); eps=s.Rational(1,8*L)
def require(ok,message):
    if not ok: raise AssertionError(message)
def integrate_unit(poly,variables):
    return s.expand(sum(coef/s.prod(i+1 for i in powers)
        for powers,coef in s.Poly(poly,*variables).terms()))
require(sum(r,s.Poly(0,*p)).is_zero,'sum of residuals')
require(all(all(m[i]>=1 for m,c in ri.terms()) for i,ri in enumerate(r)),'divisibility')
cl=s.Poly(sum(c*z**i*(1-z)**(j+k+l+2)*s.Rational(factorial(j)*factorial(k)*factorial(l),factorial(j+k+l+2))
        for (i,j,k,l),c in r[0].terms()),z)
require(cl.is_zero,'classwise slice identity')
def mid_poly(P,mult=False):
    ans=0
    for (i,j,k,l),coef in P.terms():
        if mult: j-=1
        require(j>=0,'polynomial division')
        for h in range(j+1):
            Iw=s.Rational(factorial(k)*factorial(l),factorial(k+l+1))
            Iu=s.Rational(factorial(i)*factorial(j-h+int(mult)),factorial(i+j-h+int(mult)+1))
            Iv=s.Rational(factorial(h)*factorial(k+l+1),factorial(h+k+l+2))
            ans+=coef*s.binomial(j,h)*Iw*Iu*Iv*z**(i+j-h+1+int(mult))*(1-z)**(h+k+l+2)
    return s.Poly(ans,z)
mid=mid_poly(r[0])+mid_poly(r[1],True)
require(mid.is_zero,'middle CC identity')
pair=s.Poly(sum(coef*z**(i+j+1)*(1-z)**(k+l+1)*s.Rational(factorial(i)*factorial(j),factorial(i+j+1))*s.Rational(factorial(k)*factorial(l),factorial(k+l+1))
 for (i,j,k,l),coef in (r[0]+r[1]).terms()),z)
expected=s.Rational(2112,35)*z**4*(1-z)**4*(2*z-1)*(34*z**4-68*z**3+46*z**2-12*z+1)
require(pair==s.Poly(expected,z),'pair slice identity')
for t in [s.Rational(1,4),s.Rational(2,5)]:
    def reduced(P):
        a,b,_,_=p
        return s.expand(sum(coef*a**i*b**j*(1-a-b)**(k+l+1)*s.Rational(factorial(k)*factorial(l),factorial(k+l+1))
          for (i,j,k,l),coef in P.terms()))
    a,b,_,_=p
    R1=reduced(r[0]); R2b=reduced(s.Poly(r[1].as_expr()/b,*p))
    subs={a:t*u,b:t*(1-u)+(1-t)*v}
    require(integrate_unit((R1+(t-a)*R2b).subs(subs,simultaneous=True)*t*(1-t),(u,v))==0,'independent middle integral')
    require(integrate_unit(R1.subs({a:t,b:(1-t)*v},simultaneous=True)*(1-t),(v,))==0,'independent class integral')
    paircheck=integrate_unit((R1+reduced(r[1])).subs({a:t*u,b:t*(1-u)},simultaneous=True)*t,(u,))
    require(paircheck==pair.eval(t),'independent pair integral')
error=s.factor(eps*pair.as_expr()/(z*(1-z)))
require(error.subs(z,s.Rational(1,4))!=0,'nonzero error')
print('sum-zero and divisibility: PASS')
print('coefficient L1 norm',L,'epsilon',eps)
print('classwise and middle CC polynomial identities: PASS')
print('pair slice polynomial:',s.factor(pair.as_expr()))
print('exact independent integration at 1/4 and 2/5: PASS')
print('conditional pair probability error at 1/4:',error.subs(z,s.Rational(1,4)))
R=s.Poly(r[0].as_expr()/p[0],*p)
D=R.total_degree()
H=s.Poly(sum(coef*s.prod(x**k for x,k in zip(p,powers))*sum(p)**(D-sum(powers)) for powers,coef in R.terms()),*p)
bern=[abs(coef)*s.prod(factorial(k) for k in powers)/factorial(D) for powers,coef in H.terms()]
maxbern=max(bern); sharp_eps=1/(2*maxbern)
require(D==10 and maxbern==s.Rational(5639517,350),'Bernstein bound')
sharp_error=s.factor(sharp_eps*pair.as_expr()/(z*(1-z))).subs(z,s.Rational(1,4))
require(sharp_error==s.Rational(1155,3422142464),'sharper pair error')
print('Bernstein degree',D,'coefficient bound',maxbern,'certified epsilon',sharp_eps)
print('sharper pair probability error at 1/4:',sharp_error)
print('PASS: all permutations CC; no permutation TC by symmetry.')
