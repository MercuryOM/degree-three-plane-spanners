"""Algebra cross-checks of the constants used in the independent report.
No sampling to estimate probabilities. See Sections 5 to 8 of the accompanying manuscript.
"""
from fractions import Fraction as Q
from itertools import product

assert __debug__
def check():
    b=16
    assert 1/(Q(4,3)+Q(2,b))-Q(2,100)>Q(1,2)
    assert Q(3,4)+Q(2,100)<1
    assert 50*Q(b,b-1)<60
    assert 50**2*(1+Q(1,b-1))<3600
    assert Q(1,5)+Q(1,1000)<Q(1,2)
    assert 4*Q(14,1000)<Q(1,5)
    assert 12*(1-(Q(12,500*b))**2/6)>1
    assert 1+Q(1,500*b)+Q(1,200*b)<2
    # T=N L^2 b^4 eta^2. Charge even the smaller terms at full cost.
    align=2*(4*60)**2*50
    near=8*50*60**2*1000
    far=8*50*4*630*8*60*6*(120+2*4*3600)
    assert align+near+far<10**14
    print("coefficients of T (inflated)",align,near,far,"total",align+near+far)
    assert 2*60==120 and 24*2*2*60==5760
    assert 2*(16*Q(32,15))**2<50**2
    assert (2*50+3)*16*10**12<2*10**15
    # Check log inequalities without rounded library logs.
    def esum(x,m):
        t=s=Q(1)
        for i in range(1,m+1):
            t*=x/i
            s+=t
        return s
    def upper(x,m):
        # The first omitted term and a geometric bound for its tail.
        import math
        return esum(x,m)+x**(m+1)/math.factorial(m+1)/(1-x/(m+2))
    assert upper(Q(2,3),15)<2<esum(Q(7,10),15)
    assert esum(Q(7,3),20)>10
    assert esum(Q(1),12)>Q(8,3)
    assert esum(Q(5),15)>101
    assert Q(101,100)<100*Q(101,1000)**2
    assert Q(101,1000)+Q(7,1000)<Q(11,100)
    assert Q(12*7,3)+Q(1,20)*100+3*Q(11,100)*100 < 150
    assert Q(8,3)*Q(45,2)==60
    print("grid, angular, cutoff and diameter numerical margins PASS")
    # Radius in [100000,200000] and H=1, no assumption of sorted radii.
    count=0; rebounded=0
    for m in range(2,8):
        for seq in product((100000,100001,100002,141000,200000),repeat=m):
            actual=sum(max(0,min(seq[:i])-seq[i]+1) for i in range(1,m))
            assert actual<=seq[0]-min(seq)+m-1<=100000+m
            if any(seq[i]>min(seq[:i]) for i in range(1,m)):
                rebounded+=1
            count+=1
    print("prefix tests",count,"with at least one rise above previous minimum",rebounded)
if __name__=="__main__":
    check()
