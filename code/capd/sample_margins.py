"""NON-rigorous estimate of the true margins (vectorised RK4 on the reduced equations, dense samples of each h-set)."""
import json,sys,numpy as np
H=json.load(open('../hsets.json'))
k=1.15/4; s=np.sin
def f(x):
    p,q,r=x; a,b,c=s(p+q),s(q+r),s(p+q+r)
    return np.array([2/3+k*(-2*s(p)+s(q)+b-a-c),2/3+k*(-2*s(q)+s(p)+s(r)-a-b),2/3+k*(-2*s(r)+s(q)+a-b-c)])
def rk(x,h):
    k1=f(x);k2=f(x+h/2*k1);k3=f(x+h/2*k2);k4=f(x+h*k3); return x+h/6*(k1+2*k2+2*k3+k4)
def P(p,r):
    x=np.array([p,0*p,r]); h=.01; out=np.full((3,p.size),np.nan); tp=2*np.pi
    for n in range(4000):
        y=rk(x,h); c=(x[1]<tp)&(y[1]>=tp)&np.isnan(out[0])
        if c.any():
            z=x[:,c]; d=np.zeros(c.sum())
            for _ in range(6): w=rk(z,d); d=d-(w[1]-tp)/f(w)[1]
            out[:,c]=rk(z,d)
        x=y
        if not np.isnan(out).any(): break
    return out[0],out[2]
def F(h): return np.array(H[h]['center'],float),np.array(H[h]['frame_cols_eu_es'],float).T*np.array(H[h]['half_widths_u_s'],float)
for a,b in [sys.argv[1].split(":")]:
    c,A=F(a); d,B=F(b)
    U,S=np.meshgrid(np.linspace(-1,1,801),np.linspace(-1,1,5)); q=c[:,None]+A@np.array([U.ravel(),S.ravel()])
    y=np.array(P(*q))-d[:,None]; y-=2*np.pi*np.round(y/(2*np.pi)); u,v=np.linalg.solve(B,y); g=np.abs(u)<=1
    m=S.ravel()==0; e=np.abs(U.ravel())==1
    print(f"SAMPLE {a} => {b} i={1-abs(v[g&m]).max():.4f} ii={abs(u[e]).min()-1:.4f} iii={1-abs(v[g]).max():.4f} s'-range=[{v[g].min():.4f},{v[g].max():.4f}]")
