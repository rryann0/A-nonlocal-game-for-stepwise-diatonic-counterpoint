"""Independent checks for QSound v5. Run: python verify_v5.py path/to/qsound-paper
Place repeat_bound.py next to this script. No imports from the manuscript package.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import sys, json, math
from pathlib import Path
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.optimize import minimize
from scipy.stats import binom
import sympy as sp
from repeat_bound import positive_integer_pivots

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('qsound-paper')
notes=np.array([0,2,4,5,7,9,11])
con={0,2,4,5}
perf={0,4}
@lru_cache(None)
def signs(n):
    return np.asarray(list(product((-1,1),repeat=n)),dtype=int).reshape(2**n,n)

def rules(l,u,a,b,kind):
    if kind=='exact':
        interval=lambda x,y:(notes[y%7]-notes[x%7])%12
        C,P={0,3,4,7,8,9},{0,7}
    else:
        interval=lambda x,y:(y-x)%7
        C,P=con,({4} if kind=='cycle' else perf)
    d,dp=interval(l,u),interval(l+a,u+b)
    return int(d in C and dp in C and (a!=0 or b!=0) and
               not(d in P and d==dp and a*b!=0) and not(dp in P and a*b>0))

def kprofile(tags):
    C=tags!=0
    return .5*(tags==1)-.25*C*(np.roll(C,2).astype(int)+np.roll(C,-2))

def base():
    global K, gen, phi, exactN, ra, rb
    sig=signs(7)
    scores={}
    for kind in ('generic','cycle','exact'):
        raw=np.zeros((128,128),int)
        for l,u,a,b in product(range(7),range(7),(-1,1),(-1,1)):
            if rules(l,u,a,b,kind):
                raw+=np.outer(sig[:,l]==a,sig[:,u]==b)
        scores[kind]=raw
    correlations=lambda delta: sig@np.roll(sig,-delta,axis=1).T
    odd=(14+correlations(5)-correlations(4))//2
    assert np.array_equal(4*scores['cycle'], 70+2*odd)
    assert np.array_equal(4*scores['generic'],56+2*odd-2*correlations(0))
    best=scores['generic']==23
    assert best.sum()==14 and np.all(odd[best]==11) and np.all(correlations(0)[best]==-7)
    print('Odd cycle: 16384 identities twice. Max correct',odd.max(),'/14; counterpoint optimum plans',best.sum(),
          '; relaxed octave pair:',scores['cycle'].max(),'/28,',.625+np.cos(np.pi/28)**2/4)
    v=np.array([-.5,0,0,0,-.25,.25,0])
    K=v[(np.arange(7)[None,:]-np.arange(7)[:,None])%7]
    hat=np.fft.ifft(v)*7
    phi=-np.angle(hat[2])
    gen=.625+abs(hat[2])/4
    # w^7=1, 1+...+w^6=0; 16 cos^4(pi/7)=(2+w+w^-1)^2.
    w=sp.Symbol('w')
    mod=sum(w**i for i in range(7))
    term=(2+w-w**3)*(2+w**6-w**4)-2-(2+w+w**6)**2
    assert sp.rem(term,mod,w)==0
    print('DFT sizes',abs(hat[:4]),'phase',np.degrees(phi),'generic',gen,
          'white noise threshold',(23/28-.625)/(gen-.625))
    exactN=(4*K).astype(int)
    exactN[6,3]=0
    exactN[0,2]+=1
    ra=np.array([1,0,0,0,0,0,-1]); rb=np.array([0,0,-1,1,0,0,0])
    assert np.array_equal(4*scores['exact'],68+sig@exactN@sig.T+(sig@ra)[:,None]+(sig@rb)[None,:])
    print('Exact C expansion verified on 16384 plans. Max',scores['exact'].max(),'/27')
    vals=(1-np.cos(4*np.pi*np.array([4,2])/7+phi))/4
    print('Inherited wins, two losses, final probability',28*gen, *vals,(28*gen-vals.sum())/27)
    d=np.arange(7)*4*np.pi/7
    cuts=np.mod(np.r_[d,d+phi,d+np.pi,d+phi+np.pi]+np.pi/2,2*np.pi)
    cuts=np.sort(cuts)
    cases=Counter()
    for angle in (cuts+np.r_[cuts[1:],cuts[:1]+2*np.pi])/2:
        a=np.sign(np.cos(d-angle)).astype(int);b=np.sign(np.cos(d+phi-angle)).astype(int)
        cases[int(round(17.5+a@K@b))]+=1
    print('Common cuts by wins',dict(cases))
    assert cases=={22:14,23:14}
    for weights in [(3,0,7,2),(0,0,1,1),(2,4,0,3),(1,1,1,1)]:
        weighted=np.zeros((128,128),int)
        for (d,weight),l,a,b in product(zip((0,2,4,5),weights),range(7),(-1,1),(-1,1)):
            u=(l+d)%7
            weighted+=weight*rules(l,u,a,b,'generic')*np.outer(sig[:,l]==a,sig[:,u]==b)
        base4=np.dot(weights,[2,4,1,3])*7
        only_corr=sum(int(4*v[d])*p*correlations(d) for d,p in zip((0,2,4,5),weights))
        omitted=(weights[2]-weights[3])*(sig.sum(1)[:,None]-sig.sum(1)[None,:])
        assert np.array_equal(4*weighted,base4+only_corr+omitted)
    print('Four weighted referees, all 16384 plans each, including two imbalanced.')
    answers=(-1,0,1); plans3=np.asarray(list(product(answers,repeat=7)))
    best3=np.zeros(len(plans3),int)
    for u in range(7):
        best3+=np.max(np.stack([sum(np.array([rules(l,u,a,b,'generic') for a in answers])[plans3[:,l]+1] for l in range(7)) for b in answers]),axis=0)
    print('Three answers, 2187 lower plans with exact upper best replies:',best3.max(),'/28')
    assert best3.max()==23

def planar(A,B,s):
    corr=np.outer(np.cos(A),np.cos(B))+np.sin(2*s)*np.outer(np.sin(A),np.sin(B))
    m,n=np.cos(2*s)*np.cos(A),np.cos(2*s)*np.cos(B)
    return (17+(np.sum(exactN*corr)+ra@m+rb@n)/4)/27,m,n

def exact_diagonal(M, rows):
    # M doubled block weights; bound on sum Nxy x.y is half the diagonal sum.
    den=10**9
    diag=np.rint(rows*den).astype(np.int64)
    slack=np.diag(diag)-den*M
    shift=max(1,math.ceil(-np.linalg.eigvalsh(slack.astype(float))[0])+2)
    while not positive_integer_pivots(slack+shift*np.eye(len(diag),dtype=int)):
        shift*=2
    return F(int(diag.sum())+len(diag)*shift,2*den)

def corr_bound(N,initial=None):
    n,m=N.shape
    M=np.block([[np.zeros((n,n),int),N],[N.T,np.zeros((m,m),int)]])
    if initial is None:
        rng=np.random.default_rng(42)
        y=rng.normal(size=(m,5));y/=np.linalg.norm(y,axis=1,keepdims=True)
        for _ in range(300):
            x=N@y; x/=np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-100)
            y=N.T@x; y/=np.maximum(np.linalg.norm(y,axis=1,keepdims=True),1e-100)
    else:
        x,y=initial
    rows=np.r_[np.linalg.norm(N@y,axis=1),np.linalg.norm(N.T@x,axis=1)]
    return min(F(int(np.abs(N).sum())),exact_diagonal(M,rows))

def exact_major():
    read=lambda f:json.loads((root/f).read_text())
    un=read('results/e13_cmajor_unbiased_strategy.json')
    ang,bng=map(np.asarray,(un['angles_lower_voice'],un['angles_upper_voice']))
    lower=planar(ang,bng,np.pi/4)[0]
    # Refine independently to get a well-conditioned rational diagonal.
    def obj(t):
        a,b=t[:7],t[7:]
        phase=a[:,None]-b
        grad=exactN*np.sin(phase)
        return -np.sum(exactN*np.cos(phase)),np.r_[grad.sum(1),-grad.sum(0)]
    sol=minimize(obj,np.r_[ang,bng],jac=True,method='BFGS',options={'gtol':1e-12})
    angles=sol.x
    vec=np.stack([np.cos(angles),np.sin(angles)],1)
    U=corr_bound(exactN,(vec[:7],vec[7:]))
    unbiased=(17+U/4)/27
    assert lower<=float(unbiased)<.8651671
    opt=read('qharmony/data/cmajor_planar_strategy.json')
    value,m,n=planar(np.array(opt['angles_A']),np.array(opt['angles_B']),opt['state_angle'])
    print('Unbiased strategy',lower,'exact upper',unbiased,float(unbiased),
          'biased strategy',value,'down B, up F',(1-m[6])/2,(1+n[3])/2)
    sets=[np.flatnonzero(np.array([(t>>i)&1 for i in range(7)])) for t in range(128)]
    maximum=F(0); solved=0; target=F(85441799,10**8)
    for i,A in enumerate(sets):
        u=sets[127-i]
        for j,B in enumerate(sets):
            if not (i or j):continue
            v=sets[127-j]
            f=signs(len(A))
            deterministic=int(np.max(f@ra[A]+np.abs(f@exactN[np.ix_(A,B)]+rb[B]).sum(1)))
            block=exactN[np.ix_(u,v)]
            room=F(int(np.abs(block).sum()))
            bound=(17+(room+deterministic)/4)/27
            if bound>target and block.size and room>0:
                room=corr_bound(block);solved+=1
                bound=(17+(room+deterministic)/4)/27
            maximum=max(maximum,bound)
    print('All 16384 Bell-pair projective patterns: nonempty fixed mask upper',maximum,float(maximum),
          'refined blocks',solved,'all fixed',F(23,27))
    assert maximum<F(854418,10**6)
    vis=(23/27-17/27)/(value-17/27)
    print('Exact C white-noise crossover for published planar settings',vis)

def profiles():
    rng=np.random.default_rng(12914)
    total=0
    for n in range(3,13):
        ix=(np.arange(n)[None,:]-np.arange(n)[:,None])%n
        real=[np.zeros(n),np.ones(n),np.eye(n)[n//2],(-1.)**np.arange(n)]
        for _ in range(80):
            real.append(rng.integers(-2,3,size=n))
        real.extend(rng.normal(size=(35,n)))
        if n%4==0:
            t=np.arange(n)*np.pi/2
            real.extend(np.cos(t+phase) for phase in (0,np.pi/4,np.pi/2,1e-4))
        for v in real:
            hat=n*np.fft.ifft(v);top=abs(hat).max()
            D=set(np.flatnonzero(np.isclose(abs(hat),top,rtol=1e-12,atol=1e-12)))
            k=min(D); state_angles=2*np.pi*k*np.arange(n)/n
            corr=np.cos(state_angles[None,:]-state_angles[:,None]-np.angle(hat[k]))
            assert abs(np.sum(v[ix]*corr)-n*top)<2e-10
            values=np.abs(signs(n)@v[ix]).sum(1)
            adv=values.max()<n*top-1e-10
            if 0 in D or n%2==0 and n//2 in D:assert not adv
            elif n%2 or n%4==2:assert adv
            if n%8==4 and not D.intersection({0,n//4,n//2,3*n//4}):assert adv
            if n%4==0 and D=={n//4,3*n//4}:
                assert adv==(min(abs(hat[k].real),abs(hat[k].imag))>1e-10)
            if D=={k,n-k} and n//math.gcd(n,2*k)>=3:assert adv
            total+=1
    print('Real matrices tested (zero, ties, axes, near-axis and random):',total)
    groups={}; counts=Counter(); lab=Counter()
    for data in product(range(3),repeat=7):
        tags=np.array(data); count=np.count_nonzero(tags)
        if count==0:continue
        v=kprofile(tags); hat=7*np.fft.ifft(v); freq=int(np.argmax(abs(hat[:4])))
        classical=np.abs(signs(7)@v[(np.arange(7)[None,:]-np.arange(7)[:,None])%7]).sum(1).max()/7
        gain=(abs(hat).max()-classical)/count
        groups[min(tuple(np.roll(tags,k)) for k in range(7))]=gain
        if gain>1e-9:lab[freq]+=1
        if tags[0]==2:counts['eligible']+=1;counts['adv']+=int(gain>1e-9)
    gs=np.array(list(groups.values()))
    print('7-degree census: labelled advantage by frequency',lab,'unison',counts,'translation orbits',
          len(gs),np.sum(gs>1e-9),'above diatonic',np.sum(gs>gen-23/28+1e-9))
    assert counts['adv']==373 and len(gs)==314 and np.sum(gs>gen-23/28+1e-9)==112

def near_optimum():
    angles=np.arange(7)*4*np.pi/7
    x0=np.r_[angles,angles+phi]
    def probability(t):
        return .625+np.sum(K*np.cos(t[:7,None]-t[None,7:]))/28
    best=(0,None)
    for d,direction in product(range(7),(-1,1)):
        def cost(t):
            return direction*np.cos(t[7+d]-t[0])
        r=minimize(cost,x0,method='SLSQP',constraints=[dict(type='ineq',fun=lambda x:probability(x)-gen+.00099998)],
                   options={'ftol':2e-14,'maxiter':200})
        t=np.round(r.x,8);change=abs(cost(t)-cost(x0))
        if probability(t)>=gen-.001 and change>best[0]:
            best=(change,(d,probability(t),t.tolist()))
    print('Near-optimum planar witness (question C, degree d; probability; 14 angles radians)',best)
    assert best[0]>.45

def statistics():
    for n,p in [(4*4096,F(3,4)),(9*4096,F(8,9)),(28*4096,F(23,28)),(27*4096,F(23,27)),(2,F(251,20000))]:
        def exponent(c):
            a=c/n
            return n*((a*math.log(a/float(p)) if a else 0)+((1-a)*math.log((1-a)/(1-float(p))) if a<1 else 0))
        c=next((k for k in range(math.floor(n*p)+1,n+1) if exponent(k)>=math.log(40)),n+1)
        b=int(binom.isf(.025,n,float(p)))+1
        print('Trials, null, binomial and upper-branch Chernoff',n,p,b,c)
    for probs in product([F(0),F(1,8),F(1,2),F(7,8),F(1)],repeat=4):
        dist=[F(1)]
        for q in probs:
            ext=[F(0)]*(len(dist)+1)
            for j,x in enumerate(dist):ext[j]+=x*(1-q);ext[j+1]+=x*q
            dist=ext
        mean=sum(probs);p=mean/4
        for c in range(5):
            base=sum(math.comb(4,k)*p**k*(1-p)**(4-k) for k in range(c+1))
            if c>=mean:assert sum(dist[:c+1])>=base
            if c<=mean-1:assert sum(dist[:c+1])<=base
    print('Hoeffding (24)/(26): 625 four-trial rational laws; equality boundary elementary: n=1,beta=alpha=1/40, c=1.')
if __name__=='__main__':
    base();exact_major();profiles();near_optimum();statistics()
