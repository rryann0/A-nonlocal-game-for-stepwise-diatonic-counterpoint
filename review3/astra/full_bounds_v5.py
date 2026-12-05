"""Regenerate printed general quantum upper bounds with the independent word-matrix dual."""
from ranking_v5 import *
from verify_v5 import rules
def report(e,n,target,label):
    aa,bb=reduce_game(e,n)
    words=[(i,j) for i,j in product(range(n),range(n)) if len(aa[i])==len(bb[j])==2]
    bound,_,_=upper(e,n,words,precise=True)
    print(label, len(words),'product words, rational score upper',bound/len(e),
          float(bound/len(e)),'printed ceiling',target,'passed',bound/len(e)<target,flush=True)
    assert bound/len(e)<target
def main_full():
    for s,t,n in [(2,7,8),(2,8,10),(3,8,10)]:
        e,_,_=game(s,t,n,19)
        target=F(7923571,10**7) if n==8 else F(classical(e,n),len(e))+F(1,10**6)
        report(e,n,target,f'ranged {s} {t} {n} twelfth')
    e={}
    for i,j in product(range(7),repeat=2):
        if (i==6 and j==3) or (j-i)%7 not in (0,2,4,5):continue
        e[i,j]=np.array([[rules(i,j,a,b,'exact') for b in (-1,1)] for a in (-1,1)])
    print('Exact C major optimal no-signalling wins:',ns(e,7),'of',len(e),flush=True)
    report(e,7,F(8654816,10**7),'exact C major')
if __name__=='__main__':main_full()
