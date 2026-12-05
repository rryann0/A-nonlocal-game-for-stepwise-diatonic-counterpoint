"""Independent pitch-range rule tables, exact no-signalling LP bounds, ranking checks.
Run with the archive root as argument. No imports from qharmony.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import sys,csv,json
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('qsound-paper')
S=(0,2,4,5,7,9,11)
def midi(i):return 48+i//7*12+S[i%7]
def valid(l,u,cap):return 0<u-l<=cap and (u-l)%12 in (0,3,4,7,8,9)
def game(s,t,n,cap):
    L=[midi(s+i) for i in range(n)];U=[midi(t+i) for i in range(n)]
    edges={}
    for i,l in enumerate(L):
        for j,u in enumerate(U):
            if not valid(l,u,cap):continue
            block=np.zeros((2,2),int)
            for a,b in product(range(2),repeat=2):
                x,y=i+2*a-1,j+2*b-1
                if 0<=x<n and 0<=y<n:
                    l2,u2=L[x],U[y]
                    block[a,b]=valid(l2,u2,cap) and not((u2-l2)%12 in (0,7) and
                                         (a==b or (u2-l2)%12==(u-l)%12))
            edges[i,j]=block
    return edges,L,U
@lru_cache(None)
def binary(n):return np.array(list(product(range(2),repeat=n)))
def classical(edges,n):
    plans=binary(n)
    pay=np.zeros((len(plans),n,2),int)
    for (i,j),M in edges.items():pay[:,j,:]+=M[plans[:,i],:]
    return int(pay.max(2).sum(1).max())
def ns(edges,n):
    # Variables A_i=P(up), B_j=P(up), Z_ij=P(up,up). Keep box bounds on all.
    cols=2*n+len(edges);ineq=np.zeros((3*len(edges),cols),int);rhs=np.zeros(3*len(edges),int)
    obj=np.zeros(cols,int);c=0
    for k,((i,j),M) in enumerate(edges.items()):
        z=2*n+k
        c+=M[0,0];obj[i]+=M[1,0]-M[0,0];obj[n+j]+=M[0,1]-M[0,0]
        obj[z]=M[1,1]-M[0,1]-M[1,0]+M[0,0]
        ineq[3*k,[z,i]]=[1,-1];ineq[3*k+1,[z,n+j]]=[1,-1]
        ineq[3*k+2,[i,n+j,z]]=[1,1,-1];rhs[3*k+2]=1
    opt=linprog(-obj,A_ub=ineq,b_ub=rhs,bounds=(0,1),method='highs')
    assert opt.success
    weight=np.maximum(0,np.rint(-2*opt.ineqlin.marginals)).astype(int)
    # All variables in [0,1]: repair any reduced-cost residual exactly.
    upper=F(int(2*c+rhs@weight+np.maximum(2*obj-weight@ineq,0).sum()),2)
    z=np.rint(2*opt.x).astype(int)
    assert (ineq@z<=2*rhs).all() and min(z)>=0 and max(z)<=2 and upper==c+F(int(obj@z),2)
    return upper
def mirror(s,off,n):return (2-s-off-n+1)%7
def born(path,edges,L,U):
    content=json.loads(path.read_text())
    def num(x):
        ar=np.asarray(x);return ar[...,0]+1j*ar[...,1]
    psi=num(content['psi']).flatten();psi/=np.linalg.norm(psi)
    def label(x):return 'CDEFGAB'[S.index(x%12)]+str(x//12-1)
    def effects(side,notes):
        all_effects={}
        for i,q in enumerate(notes):
            P=content[side].get(label(q),{})
            if not P:continue
            shape=int(round(np.sqrt(len(psi))))
            for a in range(2):
                j=i+2*a-1
                all_effects[i,a]=num(P[label(notes[j])]) if 0<=j<len(notes) and label(notes[j]) in P else np.zeros((shape,shape))
            # The archive rounds matrices. Repair the first effect by spectral clipping
            # and define the second by completeness. This gives an admissible binary POVM.
            E=all_effects[i,0];w,B=np.linalg.eigh((E+E.conj().T)/2)
            assert min(w)>-1e-7 and max(w)<1+1e-7 and np.max(abs(E+all_effects[i,1]-np.eye(shape)))<1e-7
            E=(B*np.clip(w,0,1))@B.conj().T
            all_effects[i,0]=E;all_effects[i,1]=np.eye(shape)-E
        return all_effects
    A=effects('lower_voice',L);B=effects('upper_voice',U)
    return sum(np.vdot(psi,np.kron(A[i,a],B[j,b])@psi).real for (i,j),M in edges.items() for a,b in product(range(2),repeat=2) if M[a,b])/len(edges)
def main():
    rows=list(csv.DictReader((root/'results/e10_placement_search.csv').open()))
    all_games={}; kinds=Counter(); witnesses={};leaders={};rivals=defaultdict(list)
    for row in rows:
        n=int(row['notes per voice']);s=S.index(int(row['lower from (MIDI)'])%12);off=int(row['upper starts (scale steps above)']);name=row['limit']
        cap={'perfect twelfth':19,'major tenth':16,'none':100}[name]
        edges,L,U=game(s,s+off,n,cap);V=len(edges)
        wins=classical(edges,n);ub=ns(edges,n)
        assert wins==int(row['classical wins']) and V==int(row['verticals'])
        advertised=row['no-signalling wins (exact upper bound)']
        if advertised:assert ub==F(advertised)
        assert (row['advantage']=='no')==(wins==ub)
        kinds[name,row['advantage']]+=1
        sm=mirror(s,off,n)
        # Inversion negates both moves and exchanges the voices.
        m_edges,_,_=game(sm,sm+off,n,cap)
        assert len(m_edges)==len(edges) and all(np.array_equal(M,m_edges[n-1-j,n-1-i][::-1,::-1].T) for (i,j),M in edges.items())
        key=name,n,min(s,sm),off
        all_games[key]=((ub-wins)/V, wins,V)
        file=row['strategy file']
        if file and row['advantage']=='yes' and (root/file).is_file():
            data=json.loads((root/file).read_text())
            br=list(data['lower_voice'])
            if br and set(data['lower_voice'])<=set('CDEFGAB'[S.index(x%12)]+str(x//12-1) for x in L) and set(data['upper_voice'])<=set('CDEFGAB'[S.index(x%12)]+str(x//12-1) for x in U):
                achieved=born(root/file,edges,L,U)
                assert achieved-wins/V>1e-6 and abs(achieved-float(row['entangled strategy x verticals'])/V)<3e-7
                witnesses[key]=max(witnesses.get(key,0),achieved-wins/V)
    for name in ('none','perfect twelfth','major tenth'):
        leader=max((k for k in witnesses if k[0]==name),key=witnesses.get)
        others=[(k,val) for k,val in all_games.items() if k[0]==name and k!=leader]
        assert len(others)==119
        hard=[k for k,(room,_,_) in others if room>=witnesses[leader]]
        leaders[name]=leader;rivals[name]=hard
        print(name,dict((k[1],v) for k,v in kinds.items() if k[0]==name),'leader',leader,
              'witness gain',witnesses[leader], 'positive orbits rescored',sum(k[0]==name for k in witnesses),'rivals above using NS alone',hard,flush=True)
    for cap in range(1,25):
        e,_,_=game(0,7,8,cap)
        if not e:continue
        w,u=classical(e,8),ns(e,8)
        print('Declared cap',cap,'V',len(e),'classical',w,'NS',u)
    assert len(witnesses)==31
    return all_games,leaders,witnesses,rivals
if __name__=='__main__':main()
