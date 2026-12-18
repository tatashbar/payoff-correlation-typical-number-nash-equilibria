from continuation import *
m=fun(144)
seed=initial
for step in range(1,61):
 r=-step/100;seed=root(lambda p:m(p,r),seed,tol=1.e-13).x
with open("extra.dat","w") as f:
 for lo in range(-600,-450,5):
  hi=lo+5
  print(lo,hi,file=f)
  for i in range(24):
   r=(lo+hi-(hi-lo)*np.cos((i+.5)*np.pi/24))/2000
   seed=root(lambda p:m(p,r),seed,tol=1.e-13).x
   s,t,v,p,c,e=seed
   L=(p+r*c*(c+2*e))/(1+s*s-t*t)
   assert np.linalg.norm(m(seed,r))<2e-14
   print(*(x.hex() for x in [s,t,v,L,c,e]),file=f)
  print(lo,flush=True)
