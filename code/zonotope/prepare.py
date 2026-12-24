"""Convert chart data to enclosing binary64 endpoints and check disjointness."""
import itertools, json, os, math
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
raw = (Path(os.environ['D'])/'hsets.json').read_bytes()
data = json.loads(raw)
print('hsets.json sha256',sha256(raw).hexdigest())
names=['N1']+['H'+str(i) for i in range(-2,5)]
assert set(data)==set(names+['s'+s for s in names])
def read(n):
    d=data[n]
    center=tuple(map(Q,d['center']))
    widths=tuple(map(Q,d['half_widths_u_s']))
    cols=[tuple(Q(v)*w for v in col) for col,w in zip(d['frame_cols_eu_es'],widths)]
    (a,c),(b,d)=cols
    det=a*d-b*c
    inverse=[(d/det,-b/det),(-c/det,a/det)]
    return center,cols,inverse,widths
sets={n: read(n) for n in data}
for n in names:
    c,A,I,w=sets[n]
    assert sets['s'+n]==(c[::-1],[x[::-1] for x in A],[x[::-1] for x in I],w)
extremes=[c[i]+sgn*sum(abs(a[i]) for a in A)
          for c,A,_,_ in sets.values() for i in range(2) for sgn in [-1,1]]
assert min(extremes)>0 and max(extremes)<Q('6.28')
print('all coordinates in (0,6.28)',float(min(extremes)),float(max(extremes)))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
mins=[]
for n,m in itertools.combinations(sets,2):
    c,A,I,_=sets[n]
    d,B,J,_=sets[m]
    def gap(v):
        return (abs(dot(v,c)-dot(v,d))-sum(abs(dot(v,a)) for a in A+B))/sum(map(abs,v))
    mins.append((max(map(gap,I+J)),n,m))
assert min(mins)[0]>Q('0.0001')
print('min separation lower bound',float(min(mins)[0]),min(mins)[1:],len(mins),'pairs')
def interval(x):
    z=float(x)
    l=math.nextafter(z,-math.inf) if z>x else z
    r=math.nextafter(z, math.inf) if z<x else z
    assert Q(l)<=x<=Q(r)
    return 'I('+l.hex()+','+r.hex()+')'
def expand(a):
    return '{'+','.join(map(expand,a))+'}' if isinstance(a,(list,tuple)) else interval(a)
def atan_inv(d):
    p=sum(Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(30))
    return p,p+Q(1,61*d**61)
a,b=atan_inv(5)
c,d=atan_inv(239)
l,r=8*a-2*d,8*b-2*c # Machin, pi/2
h=Q(float(l))
u=Q(math.nextafter(float(l),math.inf))
assert Q('1.57')<h<=l<=r<=u
with open('charts.inc','w') as f:
    print('const I halfPi('+float(h).hex()+','+float(u).hex()+');', file=f)
    print('const Chart charts[] = {',file=f)
    for n in names+['sN1']:
        c,A,B,w=sets[n]
        print('{"'+n+'",'+','.join(map(expand,(c,A,B,w)))+'},',file=f)
    print('};',file=f)
