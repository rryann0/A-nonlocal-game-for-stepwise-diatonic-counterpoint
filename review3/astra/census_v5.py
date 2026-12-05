"""All n=3..12 rule systems, with exact integer best-response maximization.
Use rotations of ternary labels and rotations/sign flips of binary plans to reduce work.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, math
from fractions import Fraction as F
from collections import Counter
from census_exact import classify

def representatives(n,base,flip):
    codes=np.arange(base**n)
    smaller=codes.copy();r=codes.copy();p=base**(n-1)
    for _ in range(n):
        np.minimum(smaller,r,out=smaller)
        if flip:np.minimum(smaller,base**n-1-r,out=smaller)
        r=(r%p)*base+r//p
    group=np.bincount(smaller,minlength=base**n)
    keep=np.flatnonzero(group)
    tags=keep[:,None]//(base**np.arange(n))%base
    return tags,group[keep]
def main():
    total=0;wins=Counter()
    for n in range(3,13):
        tags,multiplicity=representatives(n,3,False);tags=tags[1:];multiplicity=multiplicity[1:]
        signs=2*representatives(n,2,True)[0]-1
        # columns order (plan, output u); rows are d in sum_d k_d a_(u-d).
        rotated=signs[:,(np.arange(n)[None,:]-np.arange(n)[:,None])%n].transpose(1,0,2).reshape(n,-1)
        maxgap=-1;gaincount=0;second=0;bestrow=None;global_ties=0
        for start in range(0,len(tags),250):
            lab=tags[start:start+250];weights=multiplicity[start:start+250]
            C=lab>0;m=C.sum(1)
            v=2*(lab==1)-C*(np.roll(C,2,axis=1).astype(int)+np.roll(C,-2,axis=1))
            # Integer scalar products max 24, exact here.
            sums=np.abs(v.astype(np.int16)@rotated.astype(np.int16)).reshape(len(v),-1,n).sum(2)
            classical=sums.max(1)
            h=np.abs(np.fft.fft(v,axis=1)).max(1)
            gap=(h-classical/n)/(4*m)
            adv,hit=classify(n,v,classical,m)
            assert np.array_equal(adv,gap>1e-9)
            gaincount+=weights[adv].sum()
            global_ties+=weights[hit].sum()
            for z in np.unique(np.round(gap,12)):
                if z>maxgap+1e-10:second=maxgap;maxgap=z;bestrow=lab[np.argmin(abs(gap-z))]
                elif second<z<maxgap-1e-10:second=z
        print('n',n,'labelled',sum(multiplicity),'advantage',gaincount,'max',maxgap,'next distinct',second,
              'a representative',bestrow.tolist(),'labelled exact global-ceiling ties',global_ties,flush=True)
        total+=sum(multiplicity);wins[n]=maxgap
    assert total==797138 and {n for n,v in wins.items() if abs(v-(math.sqrt(2)-1)/5)<1e-10}=={8,12}
    print('Census',total,'max gain as a fraction of one', (math.sqrt(2)-1)/5)
if __name__=='__main__':main()
