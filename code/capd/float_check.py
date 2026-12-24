"""Independent non-rigorous check: DOP853 on the original 4-oscillator theta equations (not the reduced
p-equations) from each h-set centre; the image must agree with CAPD's enclosure (center.txt)."""
import json, sys, numpy as np
from scipy.integrate import solve_ivp
H=json.load(open('../hsets.json'))
w=np.array([-1,-1/3,1/3,1]); K=1.15
f=lambda t,x: w+K/4*np.sin(x[None,:]-x[:,None]).sum(1)
ev=lambda t,x: np.sin((x[2]-x[1])/2) if t>1e-3 else 1.0
ev.terminal=True
worst=0
for l in open(sys.argv[1]):
    _,n,*v=l.split(); v=list(map(float,v)); c=[float(z) for z in H[n]['center']]
    r=solve_ivp(f,(0,30),[0,c[0],c[0],c[0]+c[1]],method='DOP853',rtol=1e-13,atol=1e-14,events=ev)
    x=r.y_events[0][0]; t=r.t_events[0][0]; p=(x[1]-x[0],x[2]-x[1],x[3]-x[2])
    d=max(abs(p[0]-(v[0]+v[1])/2),abs(p[2]-(v[2]+v[3])/2),abs(t-(v[4]+v[5])/2),abs(p[1]-2*np.pi)); worst=max(worst,d)
print('FLOAT max |DOP853 - CAPD midpoint| over centres (p1,p3,T,p2-2pi):',worst)
