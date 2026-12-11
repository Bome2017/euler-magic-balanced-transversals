"""Rational orthogonal near-flat order-four seed with two Walsh interaction zeros."""
import sympy as s

def L(a):
    a,b,c,d=a
    return s.Matrix([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]])

def R(a):
    a,b,c,d=a
    return s.Matrix([[a,-b,-c,-d],[b,a,d,-c],[c,-d,a,b],[d,c,-b,a]])

def seed_polynomials(t):
    den=lambda m:16+m*m*t*t
    num=lambda m,sign:16+sign*8*m*t-m*m*t*t
    da=den(2)*den(6); db=den(7)*den(9)
    a=[num(2,1)*den(6),num(2,-1)*den(6),num(6,1)*den(2),num(6,-1)*den(2)]
    b=[num(7,1)*den(9),num(9,1)*den(7),num(9,-1)*den(7),num(7,-1)*den(9)]
    M=L(a)*R(b);h=4*da*db
    return M.applyfunc(s.expand),s.expand(h)

def certify():
    t=s.symbols('t');M,h=seed_polynomials(t)
    assert (M*M.T-h*h*s.eye(4)).applyfunc(s.expand)==s.zeros(4)
    W=s.Matrix([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])
    F=(W*M.applyfunc(lambda x:x*x)*W).applyfunc(s.factor)
    zero=[(i,j) for i in range(1,4)for j in range(1,4)if F[i,j]==0]
    assert zero==[(2,2),(3,3)]
    Q0=M.subs(t,0)/h.subs(t,0)
    assert all(abs(x)==s.Rational(1,2)for x in Q0)
    h0=h.subs(t,0);H=s.Poly(h/h0,t);polys=[s.Poly(m/m.subs(t,0),t)for m in M]
    slopes=[2*f.nth(1)for f in polys];assert sorted(slopes)==list(range(-15,16,2))
    print('Exact Gram identity, precisely two Walsh interaction zeros, flat point and all 16 equally spaced energy slopes: PASS')
    print('Energy slopes:',slopes)
    delta=s.Rational(1,1000)
    def tail(poly,k):return sum(abs(poly.nth(j))*delta**(j-k)for j in range(k,poly.degree()+1))
    err=[]
    for f,mu in zip(polys,slopes):
        E=f*f-H*H-s.Poly(mu*t,t)*H*H
        assert E.nth(0)==E.nth(1)==0
        err.append(tail(E,2))
    bound=max(err)
    print('Uniform normalized energy remainder upper bound:',float(bound))
    assert bound<21
    # H>=1 from its product of positive 1+m²t²/16 factors.
    # Hence |4Qe²-1-mu_e t|<21t² on 0<t<=delta.
    ordered=sorted(polys,key=lambda f:f.nth(1))
    assert max(tail(f,1)for f in ordered)<8
    P=lambda e:s.Poly(e,t)
    lower=lambda f:f.nth(2)-delta*tail(f,3)
    gap=P(2*t-33*t*t);span=P(30*t+3*t*t)
    margins=[]
    for f,g in zip(ordered,ordered[1:]):
        cert=4*(g-f)-gap*(g+f)
        assert cert.nth(0)==cert.nth(1)==0
        margins.append(lower(cert))
    f,g=ordered[0],ordered[-1]
    cert=span*f*g-(g*g-f*f)
    assert cert.nth(0)==cert.nth(1)==0
    span_margin=lower(cert)
    assert min(margins)>0 and span_margin>0
    print('Adjacent log-gap certificate minimum coefficient margin:',float(min(margins)))
    print('Log-span certificate coefficient margin:',float(span_margin))
    assert 34/(1+17*delta)>33
    DD=s.Rational(272,15)
    assert DD>s.Rational(33,2)*(1+DD*delta)
    print('Seed bounds and recurrence K=17 valid for 0<x<=1/1000.')
    for tv in [s.Rational(1,10000),s.Rational(1,1000),s.Rational(1,100)]:
        Q=M.subs(t,tv)/h.subs(t,tv);values=[x*x for x in Q]
        assert Q*Q.T==s.eye(4) and len(set(values))==16
        print('t=%s: 16 distinct rational squares; max energy deviation %.12g'%(tv,max(abs(4*x-1)for x in values)))
    witness=s.Matrix([[-106597,-535741,290683,537539],[-523339,315533,-363829,407443],[-441587,232139,621293,-192181],[-437699,-480997,-262589,-424187]])
    assert M.subs(t,1)/h.subs(t,1)==witness/s.Integer(819650)
    assert witness*witness.T==819650**2*s.eye(4)
    assert len(set(x*x for x in witness))==16
    print('Compact x=1 integer witness with square Gram scalar: PASS')
    return bound

if __name__=='__main__':certify()
