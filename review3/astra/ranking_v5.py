"""Independent rational quantum bounds for the limited-range search.
Uses sign observables, positivity of probabilities and selected AB words.
"""
from ranged_v5 import *
from repeat_bound import propose_dual, positive_integer_pivots
from scipy.linalg import eigvalsh
import math
from itertools import combinations
def reduce_game(edges,n):
    # Choose a dominating sign if one exists for this question. Remove it from
    # other questions' comparisons and iterate. All win predicates are monotone
    # under these replacements, also for quantum/no-signalling conditional laws.
    A=[{0,1} for _ in range(n)];B=[{0,1} for _ in range(n)]
    changed=True
    while changed:
        changed=False
        for local,other,side in [(A,B,0),(B,A,1)]:
            for i in range(n):
                if len(local[i])==1:continue
                cases=[]
                for (x,y),block in edges.items():
                    l,u=(x,y) if side==0 else (y,x)
                    if l!=i:continue
                    mat=block if side==0 else block.T
                    cases.extend((mat[1,j]-mat[0,j]) for j in other[u])
                if all(d>=0 for d in cases) or all(d<=0 for d in cases):
                    local[i]={int(all(d>=0 for d in cases))};changed=True
    return A,B

def make_sdp(edges,n,extra):
    A,B=reduce_game(edges,n);identity=((),())
    a=lambda i:((i,),())
    b=lambda j:((),(j,))
    activeA=[i for i in range(n) if len(A[i])==2];activeB=[j for j in range(n) if len(B[j])==2]
    words=[identity]+[a(i) for i in activeA]+[b(j) for j in activeB]+[((i,),(j,)) for i,j in extra]
    size=len(words)
    def elem(i,j):
        M=np.zeros((size,size),int);M[i,j]+=1;M[j,i]+=1;return M
    def reduce(w):
        ans=[]
        for k in w:
            if ans and ans[-1]==k:ans.pop()
            else:ans.append(k)
        return tuple(ans)
    def wordkey(x,y):
        reduced=tuple(reduce(s[::-1]+t) for s,t in zip(x,y))
        return min(reduced,tuple(t[::-1] for t in reduced))
    reps={identity:(0,0)}
    eq=[elem(0,0)]
    # Norms first for a strictly feasible initial dual.
    for i in range(1,size):
        eq.append(elem(i,i)-eq[0])
    for i,j in combinations(range(size),2):
        key=wordkey(words[i],words[j])
        if key in reps:eq.append(elem(i,j)-elem(*reps[key]))
        else:reps[key]=(i,j)
    pos=[];payoff=np.zeros((size,size),int)
    for (i,j),M in edges.items():
        ai=words.index(a(i)) if i in activeA else 0
        bi=words.index(b(j)) if j in activeB else 0
        sa=1 if ai else 2*next(iter(A[i]))-1
        sb=1 if bi else 2*next(iter(B[j]))-1
        for x,y in product(A[i],B[j]):
            ax=(2*x-1)*sa;by=(2*y-1)*sb
            block=eq[0]+ax*elem(0,ai)+by*elem(0,bi)+ax*by*elem(ai,bi)
            if ai and bi:pos.append(-block)
            if M[x,y]:payoff+=block
    prog=np.array(eq+pos)
    return prog,payoff,len(eq),activeA,activeB

def upper(edges,n,extra=(),precise=False):
    mat,payoff,start,aa,bb=make_sdp(edges,n,extra)
    m=len(payoff)
    p=np.zeros(len(mat));p[1:m]=4*len(edges)+10;p[0]=p[1]*(2*m+2);p[start:]=.001
    barriers=[.1,.01,.001,.0001,.00001,.000001,1e-7]
    if precise:barriers.extend([1e-8,1e-9,1e-10])
    v=propose_dual(mat,payoff,p,start,barriers)
    den=10**9
    w=np.rint(v*den).astype('int64')
    assert min(w[start:],default=0)>=0
    slack=(w@mat.reshape(len(w),-1)).reshape(m,m)-den*payoff
    shift=max(1,math.ceil(-eigvalsh(slack.astype(float))[0])+2)
    while not positive_integer_pivots(slack+shift*np.eye(m,dtype=int)):shift*=2
    return (F(int(w[0]),den)+F(shift*m,2*den))/4,aa,bb

def rankings():
    allgames,leaders,witness,rivals=main()
    from exact_witness import exact_score
    # Names index the author-exported witness only. All scores and competitor bounds are rebuilt.
    files={'none':'none_8_E3-E4_C4-C5','perfect twelfth':'perfect-twelfth_8_E3-E4_C4-C5',
           'major tenth':'major-tenth_10_E3-G4_A3-C5'}
    for name,keys in rivals.items():
        _,n,s,off=leaders[name];cap={'major tenth':16,'perfect twelfth':19,'none':100}[name]
        e,L,U=game(s,s+off,n,cap)
        lower=exact_score(root/'results/e10_strategies'/(files[name]+'.json'),e,L,U)-F(classical(e,n),len(e))
        room=[t[0] for k,t in allgames.items() if k[0]==name and k!=leaders[name] and k not in keys]
        for key in keys:
            _,n,s,off=key;e,L,U=game(s,s+off,n,cap);_,cw,V=allgames[key]
            bound,aa,bb=upper(e,n);tight=(bound-cw)/V
            if tight>=lower:
                active=[(i,j) for i,j in e if i in aa and j in bb]
                extra=active[::3]
                bound,_,_=upper(e,n,extra);tight=(bound-cw)/V
                print('Additional AB words for',key,extra,flush=True)
            print('Rival',key,'rational gain upper',tight,float(tight),flush=True)
            assert tight<lower
            room.append(tight)
        print('Certified leader',name,'gain at least',float(lower),'all 119 rivals gain at most',max(room),float(max(room)),flush=True)
if __name__=='__main__':rankings()
