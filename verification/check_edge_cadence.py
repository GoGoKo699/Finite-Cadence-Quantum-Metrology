"""Verify the cubic identity, normal ordering and scan contrasts (standard library)."""
from itertools import product
from fractions import Fraction as F
from cmath import exp, pi
from math import factorial

def check():
    for x in [(F(0),F(1),F(3)), (F(2),)*3, (F(1), F(1)+F(1,10**10),F(2))]:
        for signs in product([-1,1],repeat=3):
            p = sum(signs)
            r = sum(a*b for a,b in zip(x,signs))
            q = sum(a*a*b for a,b in zip(x,signs))
            s2 = sum(a*a for a in x)
            B = (sum(x)**2-s2)/2
            assert 2*q == s2*p + 2*sum(x)*r + 2*B*F(p**3-7*p,6) - p*r*r
    for j in range(1,5):
        z = exp(1j*j*pi/6)
        for a,val in [([1,-2,1], (1-z)**2), ([1,-1,-1,1], (1-z)*(1-z**2))]:
            assert sum(a)==0 and sum(i*v for i,v in enumerate(a))==0
            assert abs(val)>0.1 and abs(sum(v*z**i for i,v in enumerate(a))-val)<1e-13
    assert 4**4-3*3**4+3*2**4-1==60
    # Compute <z|(a*)^p a^q|z> using a Fock truncation.
    for z in [-0.9,0.3,1e-5]:
        v = [exp(-z*z/2).real*z**n/factorial(n)**0.5 for n in range(48)]
        for p,q in [(0,1),(1,1),(1,2),(2,1)]:
            val = sum(v[n+q]*v[n+p]*(factorial(n+q)*factorial(n+p))**0.5/
                      factorial(n) for n in range(len(v)-max(p,q)))
            assert abs(val-z**(p+q))<1e-13
    print("Cubic identities, scan harmonics and coherent moments passed.")

if __name__=="__main__":
    check()
