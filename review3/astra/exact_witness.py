"""Turn a rounded binary POVM and state into an admissible rational Born score."""
import json
from sympy import Matrix, Rational, I, eye, zeros, re, kronecker_product
from fractions import Fraction as F
def exact_score(path,edges,L,U):
    obj=json.loads(path.read_text(),parse_float=str)
    def mat(entries):return Matrix([[Rational(z[0])+I*Rational(z[1]) for z in row] for row in entries])
    psi=mat(obj['psi']);d=psi.rows;psi=psi.reshape(d*d,1);norm=(psi.H*psi)[0]
    def effects(notes,name):
        ans={}
        def nn(m):return 'CDEFGAB'[(0,2,4,5,7,9,11).index(m%12)]+str(m//12-1)
        for i,x in enumerate(notes):
            block=obj[name].get(nn(x),{})
            E=mat(block[nn(notes[i-1])]) if i and nn(notes[i-1]) in block else zeros(d,d)
            E=(E+E.H)/2
            eps=Rational(1,10**8)
            E=(E+eps*eye(d))/(1+2*eps)
            for t,op in enumerate((E,eye(d)-E)):
                assert op.is_hermitian and all(op[:k,:k].det().simplify()>0 for k in range(1,d+1))
                ans[i,t]=op
        return ans
    A=effects(L,'lower_voice');B=effects(U,'upper_voice')
    total=zeros(d*d,d*d)
    for (i,j),M in edges.items():
        for a,b in zip(*M.nonzero()):total+=kronecker_product(A[i,a],B[j,b])
    result=((psi.H*total*psi)[0]/(norm*len(edges))).simplify()
    return F(int(result.p),int(result.q))
