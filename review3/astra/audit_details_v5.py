"""Additional audit details. Reads two declared implementation examples separately at the end."""
from ranged_v5 import *
from exact_witness import exact_score
from verify_v5 import signs,kprofile
def run():
    rows=list(csv.DictReader((root/'results/e10_placement_search.csv').open()))
    exact_positives=set();gaps={};by_name=defaultdict(dict)
    for row in rows:
        name=row['limit'];cap={'none':100,'major tenth':16,'perfect twelfth':19}[name]
        s=S.index(int(row['lower from (MIDI)'])%12);off=int(row['upper starts (scale steps above)']);n=int(row['notes per voice'])
        key=(name,n,min(s,mirror(s,off,n)),off);e,L,U=game(s,s+off,n,cap)
        if s<=mirror(s,off,n):
            a=(n,tuple((ij,tuple(block.ravel())) for ij,block in e.items()))
            by_name[name].setdefault(a,[]).append((n,s,off))
        if key in exact_positives or row['advantage']!='yes':continue
        path=root/row['strategy file']
        if not path.is_file():continue
        data=json.loads(path.read_text())
        def labels(arr):return set('CDEFGAB'[S.index(x%12)]+str(x//12-1) for x in arr)
        if not(set(data['lower_voice'])<=labels(L) and set(data['upper_voice'])<=labels(U)):continue
        score=exact_score(path,e,L,U)
        gain=score-F(classical(e,n),len(e))
        assert gain>F(1,10**6);gaps[key]=gain;exact_positives.add(key)
    assert len(exact_positives)==31
    print('Exact admissible witnesses for',len(exact_positives),'positive mirror orbits; smallest gain',float(min(gaps.values())))
    for name,groups in by_name.items():
        duplicates=next(group for group in groups.values() if len(group)>1)
        print('Distinct literal indexed tables among 120 mirror representatives',name,len(groups),'example',duplicates)
    for cap in (21,22,23,24):
        e,L,U=game(0,7,8,cap)
        score=exact_score(root/'results/e09_adjacent_octaves_strategy.json',e,L,U)
        print('Same archived uncapped strategy on declared cap',cap,'score',float(score),'classical',classical(e,8)/len(e))
    for n in (8,12):
        tag=np.zeros(n,int);tag[[0,1,2,4,5]]=1;tag[2]=2
        v=kprofile(tag);h=n*np.fft.ifft(v)
        K=v[(np.arange(n)[None,:]-np.arange(n)[:,None])%n]
        print('Census leader',n,'profile',v.tolist(),'constant',
              (.5*(tag==1)+.25*(tag>0)*(np.roll(tag>0,2).astype(int)+np.roll(tag>0,-2))).sum()/5,
              'quarter coefficient',h[n//4],'classical correlation sum',np.abs(signs(n)@K).sum(1).max())
    # Deliberately inspect the implementation here only, to check descriptions of its method.
    sys.path.insert(0,str(root.resolve()))
    from qharmony import rulegame as rg,states
    from math import prod
    for rule in list(rg.RULE_VARIANTS)[:2]:
        low,high=rg.PITCH_SPACES['shared two octaves C3-C5']
        g=rg.private_note_game(low,high,rg.RULE_VARIANTS[rule])
        a,b=rg._useful_answers(g)
        print('Author implementation branch, shared C3-C5',rule,min(prod(map(len,a)),prod(map(len,b))),'threshold 3000000')
    print('Author elementary_threshold(1,.025,.025)',states.elementary_threshold(1,.025,.025),'mathematical minimum 1')
if __name__=='__main__':run()
