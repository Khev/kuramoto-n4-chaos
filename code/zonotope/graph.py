"""Exact graph and log bounds, with x = 1.23 and with the Perron root."""
from fractions import Fraction as Q
# Vertices 0..7 = N1,H-2,...,H4. Add 8 for sigma. Directed cycle + 2 loops.
A=[[int(j==(i+1)%16 or i==j in (0,8)) for j in range(16)] for i in range(16)]
assert sum(map(sum,A))==18
# Faddeev-LeVerrier, integer arithmetic
B=[[int(i==j) for j in range(16)] for i in range(16)]
p=[1]
for k in range(1,17):
    C=[[sum(A[i][l]*B[l][j] for l in range(16)) for j in range(16)] for i in range(16)]
    tr=sum(C[i][i] for i in range(16))
    assert tr%k==0
    p.append(-tr//k)
    for i in range(16):C[i][i]+=p[-1]
    B=C
assert p==[1,-2,1]+[0]*13+[-1] and not any(map(any,B))
print('characteristic polynomial (descending)',p)
lo,hi=Q('1.23205463142857229593'),Q('1.23205463142857229594')
assert 1<(Q('1.23'))<lo<hi and (lo-1)*lo**7<1<(hi-1)*hi**7
def logs(x):
    z=(x-1)/(x+1)
    assert 0<z<1
    t=sum(2*z**i/i for i in range(1,30,2))
    return t,t+2*z**31/(31*(1-z*z))
for a,b in [(Q('1.23'),Q('1.23')),(lo,hi)]:
    l,r=logs(a)[0],logs(b)[1]
    assert l>Q('.207') and l/Q('12.782')>Q('.016')
    if a==lo:assert l>Q('.20868320782') and l/Q('12.782')>Q('.01632633451')
    for label,left,right in [('x',a,b),('log(x)',l,r),('log(x)/12.782',l/Q('12.782'),r/Q('12.782'))]:
        def dec(y):return '%d.%020d'%divmod(y,10**20)
        print(label,'in',dec(int(left*10**20)),dec(int(right*10**20)+1))
