"""Exact scaled Chebyshev recurrence. No numerical libraries."""
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent/'certificates'
D = 10**14

def require(condition):
    if not condition:
        raise ValueError("certificate rejected")

def ldl(a):
    b = [list(map(Q,row)) for row in a]
    require(b == list(map(list,zip(*b))))
    for k,row in enumerate(b):
        require(row[k] >= 0)
        if not row[k]:
            require(not any(row[k:]))
            continue
        for r in b[k+1:]:
            t = r[k]/row[k]
            for j in range(k,len(r)):
                r[j] -= t*row[j]

def lower(c):
    # corner coordinate a+b sqrt(2) of (1,s); s+1=sqrt(2)
    a,b = c['corner']
    require((a+1,b)==(0,1) and c['radius_denominator']==2 and c['sectors']==8)
    ldl([[Q(1,8)]*8 for _ in range(8)])
    require(Q(c['sectors'],c['radius_denominator']**2)==2)
    g = c['gram']
    require(len(g)==4 and all(len(r)==4 for r in g))
    ldl(g)
    h = [sum(g[i][i+k] for i in range(4-k)) for k in range(4)]
    require(h==[32,3,0,0] and g[0][2]!=0)
    n=c['grid']
    require(n==3)
    for i,x in enumerate(h):
        for j,y in enumerate(h):
            if x*y:
                require(max(i,j)+1<=n and (i+j+2)**2<=2*n*n)
    require(Q((h[0]+2*sum(h[1:]))**2,n*n*h[0]**2)==Q(361,2304))

def values(x,n):
    t=[1,x]
    for _ in range(2,n):
        t.append(2*x*t[-1]-D*D*t[-2])
    return t

def dual(rows,n,tent,cap):
    pairs=[(i,j) for i in range(1,n) for j in range(i+1)
           if (i+j+2*tent)**2 < 2*n*n]
    require(rows and all(-D<=x<=y<=D and w>0 for x,y,w in rows))
    mass = D+sum(w for x,y,w in rows)
    require(mass*10**9<=cap*n*n*D)
    r=[2*D**(1+i+j) for i,j in pairs]
    for x,y,w in rows:
        a,b=values(x,n),values(y,n)
        for k,(i,j) in enumerate(pairs):
            r[k]+=w*(a[i]*b[j]+a[j]*b[i])
    m=max(i+j for i,j in pairs)
    error=sum(abs(v)*(4 if j==0 or i==j else 8)*D**(m-i-j)
              for (i,j),v in zip(pairs,r))
    total=Q(2*mass*D**m+error,2*D**(m+1)*n*n)
    require(total<=Q(cap,10**9))
    return total

def read(name):
    return [tuple(map(int,line.split())) for line in (ROOT/(name+'.txt')).read_text().splitlines()]

def reject(label,fn,*args):
    try:
        fn(*args)
    except ValueError:
        print('rejected',label)
        return
    raise RuntimeError(label)

if __name__=='__main__':
    c=json.loads((ROOT/'lower.json').read_text())
    lower(c)
    print('lower 2*(sqrt(2)-1), auxiliary tent 361/2304')
    for key,v in [('corner',[-1,2]),('sectors',7),('radius_denominator',1),('grid',2)]:
        reject(key,lower,c|{key:v})
    for i,j,value in [(0,0,-1),(0,1,2),(1,3,-3)]:
        g=[r[:] for r in c['gram']]
        g[i][j]=g[j][i]=value
        reject(('gram',i,j),lower,c|{'gram':g})
    require(Q(1,4)<Q(8284,10000) and (1+Q(8284,20000))**2<2)
    require([i for i in range(2) for j in range(i+1) if (i+j+2)**2<=8]==[0])
    cases=[(n,1,{12:805413000,24:804909000}.get(n,828400000)) for n in range(3,42)]
    for n,t,cap in cases+[(24,0,836752000),(41,0,834603208)]:
        name=('tent' if t else 'n')+str(n)
        rows=read(name)
        b=dual(rows,n,t,cap)
        print(name,len(rows),'upper ceil(1e12*bound)',-(-b.numerator*10**12//b.denominator))
        if n==41 and not t:
            reject('n41 overweight',dual,rows+[(0,0,D)],n,t,cap)
            reject('n41 missing atom',dual,rows[1:],n,t,cap)
        if n==12:
            for k,row in enumerate([(-D-1,0,1),(0,D+1,1),(0,0,-1),(0,0,D**2),(0,0,1)]):
                reject(('node',k),dual,[row]+rows[1:],n,t,cap)
            reject('lost node',dual,rows[1:],n,t,cap)
            reject('false support',dual,rows,n,0,cap)

    a=1+Q(1,10**10)
    width=Q(1,4*10**10)
    R=10**12
    require(2*width**2<(a-1)**2 and 2*(R+width)*41/a+1 < 4*41*R)
    require(a*a*b+Q(8,R)<Q(834603208,10**9))
    variation=2*R+2*(4*41*R)**2*(2/width+Q(1,R))
    require(variation/10**50+Q(8,R)<Q(1,2))
    require((2*Q(1007456,1000000)/Q(834603208,10**9)-1)**2>2)
    print('compact dual support, global bound, tail and ratio verified')
