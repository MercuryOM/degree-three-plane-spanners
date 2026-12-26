"""Nine-site stress. Integer coordinates. Additional y shifts change cuts."""
from stress import main_trial,sq
from collections import Counter
from itertools import product
if not __debug__:raise SystemExit('need assertions')
def case(yshift,den,seed):
    K=8**4;l=8**13;s=8**9;t=s//K
    X=-t;Y=yshift*s//4
    w=(X-l,Y)
    A=[(X+i*t//100,Y+(2*j-5)*s//2) for j,i in enumerate((50,40,0,10,45,55))]
    e={2:(X+2*t,Y-s//2+t//10),3:(X+21*t//10,Y+s//2-t//10)}
    P=[w]+A+list(e.values())
    T=[];S=main_trial(P,8,seed,den=den,J=16,trace=T)
    edges={frozenset((p,q)):(d,j,k,c) for p,q,d,j,k,c in T}
    def get(x,y):return edges.get(frozenset((x,y)))
    old=0
    for i in (1,2,3):
        edge=get(A[i],A[i+1])
        assert edge and edge[0]==1,(i,T)
        old+=int(edge[1]==0)
    cand=[i for i in (2,3) if get(w,A[i])]
    assert len(cand)==1
    i=cand[0];p=A[i]
    assert get(w,p)[3]=='ordinary'
    deg=sum(p in F for F in edges)
    assert deg>=3
    if deg==3:
        assert not get(p,e[i])
        assert min(sq(p,q) for q in (A[i-1],A[i+1],w))*10000>=sq(p,e[i])*(33*K)**2
    else:assert S['degree4'] and S['strip']
    out=Counter({('forced_v'+str(i)):1,'total':1,'early_rich_contact':old})
    out['high' if den==16 else 'low']+=1
    out['target_degree4' if deg==4 else 'forced_long_first_step']+=1
    out['actual_subcubic' if not S['degree4'] else 'actual_degree4']+=1
    return out,T
if __name__=='__main__':
    S=Counter();shown=set()
    for y,d,k in product(range(-14,15),(16,10**12),range(5)):
        Z,T=case(y,d,k);S.update(Z)
        if y==0 and k==0:print('sample shift',y,'denominator',d,T)
    print(dict(sorted(S.items())))
    assert all(S[k] for k in ('forced_v2','forced_v3','early_rich_contact','target_degree4','forced_long_first_step','actual_subcubic'))
    print('PASS')
