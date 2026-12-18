"""Use enclosure logs from the stated grid. Verify thresholds with padding."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
root=Path('.')
lines=(root/'anchor.txt').read_text().splitlines()
assert lines[0]=='anchor -9 20'
bounds=[[F(float.fromhex(v)) for v in z.split()[1:]] for z in lines[1:]]
# All parameter intervals follow by monotonicity or interval products.
class I:
    def __init__(self,a,b=None):
        self.a=F(a);self.b=F(b if b is not None else a)
        assert self.a<=self.b
    def __add__(self,o):
        if not isinstance(o,I):o=I(o)
        return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+(-o)
    def __mul__(self,o):
        if not isinstance(o,I):o=I(o)
        a=[t*v for t,v in product([self.a,self.b],[o.a,o.b])]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,o):
        assert 0<o.a
        return self*I(1/o.b,1/o.a)
    def check(self,a,b,p=1):
        assert F(a)**p < self.a <= self.b < F(b)**p
s,t,nu,lam,chi,eta=[I(*x) for x in bounds];r=F(-9,20)
k=-r*chi; j=r*eta/s;mu=lam*t*t
s.check('.756894','.756896');nu.check('.763047','.763049')
k.check('.235860','.235862');chi.check('.52413','.52414')
j.check('.020601','.020604');(mu-j*j).check('.198000','.198003',2)
(lam+k*k).check('.474777','.474780',2)
(lam*(1+s*s-t*t)+k*(chi+2*eta)).check('.578530','.578534',2)
(chi-k).check('.28826','.28829')
print('PASS root padding')
v=(root/'moments512.log').read_text().splitlines()
assert v[0]=='mesh = 1/512'
D={row.split()[0]:[F(x) for x in row.split()[1:]] for row in v[1:]}
for name,lo,hi in [('HC','.713','.740'),('KC','.394','.410'),('HK','0','.715'),
                   ('E0^2','0','.36'), ('E1^2','0','.1225'),('E2^2','0','1'),('E3^2','0','6.76'),
                   ('X^4','0','10'),('X^8','0','25000')]:
    assert F(lo)+F('0.000001')<D[name][0]<=D[name][1]<F(hi)-F('0.000001')
for name,cap in [('QT^2','2.2'),('QX^2','4.1'),('QXQT','2.2')]:
    assert D[name][1]+F('.018')<F(cap)**4
print('PASS padded moment bounds')
x,y=(root/'marginal.log').read_text().splitlines()
assert F(x.split()[-1])>F('.079771')
assert F(y.split()[-2])<F('.1449') and F(y.split()[-1])<F('.3649')
# Endpoint scalar checks. H(3.5)<7.32 and H(2)<4.17.
assert F('.19785')-F('.026')-F('.666')*F('.0303')-F('.335')*F('.136')> F('.0201')*(F('.145')*F('7.32')/F('.578')+F('.730')*F('4.17'))
print('PASS Frechet and endpoint')
count=rows=0
with (root/'unresolved.csv').open() as f:
    for row in list(csv.reader(f))[1:]:
        a,b,c,d,x,y,g,h=map(int,row)
        assert -4940<=a<b<=9998 and -4940<=c<d<=9998 and a>=c
        assert -31<=x<y<=31 and y-x==1 and 0<=g<h<=20
        count+=h-g;rows+=1
assert count==1496379 and rows==81560
print('PASS unresolved boxes',count,'merged rows',rows)
