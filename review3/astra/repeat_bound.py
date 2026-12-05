"""Independent level-one upper certificate for three answers, using cyclic symmetry.
Run with Python, NumPy, SciPy and SymPy. No package imports or input files.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.linalg import solve_triangular, cho_solve, cho_factor

def positive_integer_pivots(matrix):
    # Bareiss elimination: each successive pivot is a leading principal minor.
    rows = [list(map(int, row)) for row in matrix]
    last = 1
    for k in range(len(rows)):
        pivot = rows[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, len(rows)):
            for j in range(i, len(rows)):
                rows[i][j] = rows[j][i] = (rows[i][j]*pivot-rows[i][k]*rows[k][j])//last
        last = pivot
    return True

def propose_dual(mat, payoff, v, positive_start, barriers=None):
    """Follow a log-det/log-positivity central path. Only exact checks certify the result."""
    m = len(payoff)
    for barrier in barriers or [1, .2, .04, .008, .0016, .00032, 6.4e-5, 1.28e-5, 2.56e-6, 5.12e-7, 1e-7, 2e-8, 4e-9, 8e-10, 1.6e-10, 3.2e-11]:
        for _ in range(65):
            slack = v @ mat.reshape(len(v),-1)
            chol = np.linalg.cholesky(slack.reshape(m,m)-payoff)
            inverse_chol = solve_triangular(chol,np.eye(m),lower=True)
            directions = inverse_chol @ mat @ inverse_chol.T
            gradient = -barrier*np.trace(directions,axis1=1,axis2=2)
            gradient[0] += 1
            gradient[positive_start:] -= barrier/v[positive_start:]
            flat = directions.reshape(len(v),-1)
            hessian = barrier*(flat @ flat.T)
            idx = np.arange(positive_start,len(v))
            hessian[idx,idx] += barrier/v[positive_start:]**2
            # Diagonal equilibration keeps short central-path steps usable near the boundary.
            scale = np.sqrt(hessian.diagonal())
            scaled = hessian/scale[:,None]/scale[None,:]
            if len(v)>300:
                scaled.flat[::len(v)+1] += 5e-13
                try:
                    step = cho_solve(cho_factor(scaled),-gradient/scale)/scale
                except np.linalg.LinAlgError:
                    step = np.linalg.lstsq(scaled,-gradient/scale,rcond=2e-13)[0]/scale
            else:
                step = np.linalg.lstsq(scaled,-gradient/scale,rcond=2e-13)[0]/scale
            predicted = -gradient @ step
            if predicted <= max(2e-16,1e-7*barrier):
                break
            slope = np.linalg.eigvalsh(np.tensordot(step,directions,axes=1))
            ratios = step[positive_start:]/v[positive_start:]
            min_change = min(slope.min(),ratios.min())
            amount = min(1., -.98/min_change) if min_change<0 else 1.
            while amount>1e-12:
                change = amount*step[0] - barrier*(np.log1p(amount*slope).sum()+np.log1p(amount*ratios).sum())
                if change < -.01*amount*predicted:
                    break
                amount /= 2
            v += amount*step
    return v

def test():
    n = 7
    c = {0, 2, 4, 5}
    p = {0, 4}
    steps = (1, -1, 0)
    m = 1 + 4*n
    ident = np.eye(m)[0]
    def vec(side, j, a):
        first = 1 + 2*(side*n + j%n)
        if a == 2:
            return ident-np.eye(m)[first]-np.eye(m)[first+1]
        return np.eye(m)[first+a]
    def pair(x,y):
        # Twice the symmetric Gram coefficient, so all matrices are integral.
        return np.outer(x,y)+np.outer(y,x)
    constraints = [pair(ident, ident)]
    for side in range(2):
        for a in range(2):
            constraints.append(sum(pair(vec(side,j,a),vec(side,j,a)-ident) for j in range(n)))
        constraints.append(sum(pair(vec(side,j,0),vec(side,j,1)) for j in range(n)))
    payoff = np.zeros((m,m))
    for d,a,b in product(range(7), range(3), range(3)):
        prob = sum(pair(vec(0,j,a),vec(1,j+d,b)) for j in range(n))
        constraints.append(-prob)
        x,y = steps[a],steps[b]
        after = (d+y-x)%7
        if (d in c and after in c and (x or y)
                and not(d in p and d==after and x*y!=0)
                and not(after in p and x*y>0)):
            payoff += prob
    # min y[0] in wins, given sum yH - C >= 0, y[7:] >= 0.
    # The first constraint has expectation 2, as does a probability per unit mass.
    mat = np.asarray(constraints)
    v = np.zeros(len(mat))
    v[:7] = [1200, 8, 8, 0, 8, 8, 0]
    v[7:] = .01
    v = propose_dual(mat, payoff, v, 7)
    den = 10**10
    numerator = np.rint(den*v).astype(np.int64)
    assert min(numerator[7:]) >= 0
    slack = np.tensordot(numerator,mat.astype('int64'),axes=1) - den*payoff.astype('int64')
    shift = 1
    while not positive_integer_pivots(slack + np.eye(m,dtype='int64')*shift):
        shift *= 2
    # <I,G> = trace(G) <= 15 (at most one unit of diagonal per measurement).
    upper = (F(int(numerator[0]),den) + F(15*shift,2*den))/28
    lower = .625 + np.sqrt(.125+np.cos(np.pi/7)**4)/4
    print('Repeat-game certified upper',upper, float(upper), 'shift',shift,'width',float(upper)-lower)
    assert float(upper) < .846349558168123
    return upper

if __name__ == '__main__':
    test()
