"""Rational certificate for the common-payoff support cap. Python 3, standard library only."""
from fractions import Fraction as F

def ck(condition):
    if not condition:
        raise ArithmeticError('certificate failed')

def arctan(x, n=25):
    terms = [(-1)**i*x**(2*i+1)/(2*i+1) for i in range(n+2)]
    return sorted([sum(terms[:-1]), sum(terms)])

def logbounds(x):
    # 2 atanh((x-1)/(x+1)), with an absolute geometric tail
    z = (x-1)/(x+1)
    ck(abs(z) < F(3,5))
    n = 12
    value = 2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    err = 2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z))
    return value-err, value+err

# Check the rational normal density and distribution bounds.
xlo,xhi = arctan(F(1,5)); ylo,yhi = arctan(F(1,239))
pilo,pihi=16*xlo-4*yhi,16*xhi-4*ylo
bl,bh=F('0.79788'),F('0.79789')
ck(bl**2*pihi < 2 < bh**2*pilo)
v=F('0.45')
terms=[F(1)]
for i in range(1,10):
    terms.append(-terms[-1]*v*v/(2*i))
philo=bl*sum(terms)/2
phihi=bh*sum(terms[:-1])/2
Plo=F(1,2)+bl*sum(v*x/(2*i+1) for i,x in enumerate(terms))/2
Phi=F(1,2)+bh*sum(v*x/(2*i+1) for i,x in enumerate(terms[:-1]))/2
ml,mh=F('0.53518'),F('0.53520')
ck(ml*Phi < philo and phihi < mh*Plo)
# concavity of log uses only the single upper bound Phi < 0.67365
ck(Phi < F('0.67365'))
lp=logbounds(F('0.67365'))[1]
p=F(33,50); w=F(1,10); d0=1-2*w; dp=d0+2*w*p
ck(-F('0.116') < p*v-(1-p)*mh < p*v-(1-p)*ml < F('0.116'))
H2=-2*p*logbounds(2*p)[0]-2*(1-p)*logbounds(1-p)[0]
C0=H2+2*(1-p)*(lp-v*ml)-w-(1-p)*logbounds(d0)[0]/2
print('PASS normal bounds and constants')
# Upper bounds on both quadratics on t>=0. Keep a in [a0,a1].
N=400
for sign in [-1,1]:
    u=F('0.116')-sign*v
    B=2*(1-p)*mh+2*w*sign*u/dp
    vals=[]
    for i in range(N):
        a0=F(i,N); a1=F(i+1,N)
        dl=d0+2*w*p*a0**2; dh=d0+2*w*p*a1**2
        dist=max(F(0),a0-bh,bl-a1)
        C=C0-2*p*dist**2-p*logbounds(dl)[0]/2+w*u*u/dp
        A=p*(1-a1**2/2-w*p/dp+w*p*a0**4/dh)-w/dp
        ck(A>0)
        vals.append(C+B*B/(4*A))
    ck(max(vals)<-F(1,250))
    print('PASS sign', sign, 'boxes', N, 'maximum < -0.004, signed rational upper rounded up to 1e-6:', -((-max(vals)*10**6)//1)/10**6)
print('PASS p >= 0.66 at r = 1')
# The annealed comparison trial uses p=33/50, a=b=sqrt(2/pi), t=u=.42.
t=F('0.42')
trialP=F(1,2)+bl*(t-t**3/6)/2
ck(trialP>F('.662'))
trial=-2*p*logbounds(2*p)[1]-2*(1-p)*logbounds(1-p)[1]+2*(1-p)*logbounds(F('.662'))[0]-p*(1-bl**2/2)*t**2
ck(trial>F('.006'))
print('PASS untilted trial > 0.006')
