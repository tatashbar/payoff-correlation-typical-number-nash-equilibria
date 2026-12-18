"""Untrusted predictors only, no floating point output is used without interval checking."""
from continuation import *
from scipy.optimize import root
def makepatches():
 result=[]
 for a,b,h in [(-450,-350,10),(-350,-200,15),(-200,0,25),(0,400,40),(400,1000,40)]:
  for l in range(a,b,h): result.append((l,l+h))
 return result
def create():
 N=24;m=fun(96)
 seed=initial
 for step in range(1,46):
  r=-step/100;seed=root(lambda p:m(p,r),seed,tol=1.e-13).x
 with open('path_seeds.dat','w') as f:
  for lo,hi in makepatches():
   print(lo,hi,file=f)
   for i in range(N):
    r=(lo+hi-(hi-lo)*np.cos((i+.5)*np.pi/N))/2000
    seed=root(lambda p:m(p,r),seed,tol=1.e-13).x
    s,t,v,p,c,e=seed
    L=(p+r*c*(c+2*e))/(1+s*s-t*t)
    assert np.linalg.norm(m(seed,r))<2e-14
    print(*(x.hex() for x in [s,t,v,L,c,e]),file=f)
if __name__=='__main__':create()
