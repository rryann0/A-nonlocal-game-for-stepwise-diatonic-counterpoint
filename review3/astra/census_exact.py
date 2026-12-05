"""Exact sign checks of the classification and the global-gain ceiling for n=3..12.
The approximate cosines used to select intervals are certified by isolating all
real roots of the Chebyshev polynomial, ordered by cos on [0,pi].
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd,lcm
import sympy as sp
import numpy as np
X=sp.Symbol('x')
BASE=10**7

@lru_cache(None)
def coefficients(n):
    roots=sp.Poly(sp.chebyshevt(n,X)-1,X).intervals(eps=sp.Rational(1,10**12))
    assert len(roots)==n//2+1
    numerators=[]
    for ((lo,hi),_) in roots[::-1]:
        a=int(sp.floor(lo*BASE))
        assert sp.Rational(a,BASE)<=lo<=hi<=sp.Rational(a+2,BASE)
        numerators.append(a+1)
    cos=np.array([numerators[min(i,n-i)] for i in range(n)],dtype='int64')
    return cos[(np.arange(n)[:,None]*np.arange(n)[None,:])%n]

@lru_cache(None)
def poly_coeffs(n,k,grand):
    # Algebraic numerator of each cos in Q(zeta_L), multiplied by two.
    L=lcm(n,8) if grand else n
    phi=sp.cyclotomic_poly(L,X)
    deg=sp.degree(phi,X)
    def coords(exp):
        r=sp.Poly(sp.rem(X**(exp%L),phi,X),X)
        return [int(r.nth(i)) for i in range(deg)]
    A=np.array([np.add(coords(k*j*L//n),coords(-k*j*L//n)) for j in range(n)])
    one=np.array(coords(0))
    radical=np.add(coords(L//8),coords(-L//8)) if grand else one*0
    return A,one,radical

def classify(n,v,M,m):
    v=v.astype('int64');M=M.astype('int64')
    ac=np.stack([(v*np.roll(v,j,axis=1)).sum(1) for j in range(n)],1)
    power=ac@coefficients(n)
    radius=np.abs(ac).sum(1)[:,None]
    def sign_test(grand):
        if grand:
            scale=25*n*n;D=5*M-4*n*m;B=4*n*m
            t=D**2+2*B**2
            h=2*D*B
            z=14142136
            assert (z-1)**2 < 2*BASE**2 < (z+1)**2
        else:
            scale=n*n;t=M*M;h=np.zeros_like(M);z=0
        mid=scale*power-(BASE*t+h*z)[:,None]
        err=scale*radius+np.abs(h)[:,None]
        comparison=np.where(mid>err,1,np.where(mid < -err,-1,0))
        for k in range(n):
            at=np.where(comparison[:,k]==0)[0]
            if not len(at):continue
            A,one,radical=poly_coeffs(n,k,grand)
            rem=scale*(ac[at]@A)-2*t[at,None]*one-2*h[at,None]*radical
            assert not rem.any(), 'A nonzero near-tie requires narrower rational intervals'
        return comparison.max(axis=1)
    ordinary=sign_test(False)
    assert min(ordinary)>=0
    grand=sign_test(True)
    assert max(grand)<=0
    return ordinary>0,grand==0
