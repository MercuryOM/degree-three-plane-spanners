"""Exact arithmetic margins. No numerical integration or external packages."""
from fractions import Fraction as F
if not __debug__:raise SystemExit('need assertions')
A=F(1,100000);b=10**10;D=A/4
assert A*b>=10**5
assert F(1,1)/(F(4,3)+1/(A*b))-F(8,100)>F(1,2)
assert F(3,4)+F(8,100)<1
assert F(1,1000)-F(2,10000)>A
assert 12*5000*F(b,b-1)<10**5
assert F(1,100)+F(4,10**5)<F(1,50)
assert 4*(4/D+1)**2 * (D/2)*20 + 8*2*(4/D+1)*4 < 10**14
assert 2*10**5/D+8*10**9*120*400<10**16
assert 2*200*8*10**16<10**22
assert 20*3*10**15<10**18
assert (4*10**18)**2 * 10**22 * (10**14*144)<10**80
# L>=10000, e>2, b>=e^sqrt(L); L b^(-12.5) decreasing.
assert F(10**40*10000,2**1250)<F(1,1000)
# lower-bound construction: dimensionless slack in 05-06
assert A*(10**9)/8>100
assert (1+F(1,100))*2/A<F(10**8,3)
assert F(1,16)+F(1,64)+F(2,10)<F(28,100)
assert F(28,100)**2*2<F(4,10)**2
assert F(1,32)+15*F(4,1000*100)<F(4,100)
assert F(15,100)+F(28,100)<F(1,2)
assert F(2,1000)*3<F(1,100)
print('mesh gaps, density, volume and local lemma budget, 05-06 selected margins PASS')

