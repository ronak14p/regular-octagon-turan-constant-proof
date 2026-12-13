"""Independent check using interval angle doubling and integer Schur complements."""
from pathlib import Path
from fractions import Fraction
from math import isqrt
import json

base=Path(__file__).with_name('certificates')
P=10**14
S=10**32

def check(x):
    if not x:
        raise ArithmeticError('invalid')

def psd(A):
    while A:
        p=A[-1][-1]
        check(p>=0)
        if not p:
            check(all(x==0 for x in A[-1]))
            A=[row[:-1] for row in A[:-1]]
        else:
            A=[[p*a-u[-1]*v for a,v in zip(u[:-1],A[-1][:-1])] for u in A[:-1]]

def primal(z):
    check(z['corner']==[-1,1])
    check(z['sectors']==8 and z['radius_denominator']==2)
    # Coordinates at twice the half-body scale in Z[sqrt(2)].
    def mul(x,y):
        a,b=x;c,d=y
        return a*c+2*b*d,a*d+b*c
    def sub(x,y):
        return x[0]-y[0],x[1]-y[1]
    a=(1,0); b=tuple(z['corner']); c=(1,-1)
    V=[(a,c),(a,b),(b,a),(c,a),((-1,0),b),((-1,0),c),(c,(-1,0)),(b,(-1,0))]
    area=[sub(mul(x,v),mul(y,u)) for (x,y),(u,v) in zip(V,V[1:]+V[:1])]
    check(tuple(sum(t) for t in zip(*area))==(-16,16))
    psd([[1]*8 for _ in V])
    M=z['gram']
    check(len(M)==4 and all(len(r)==4 for r in M) and M==list(map(list,zip(*M))))
    psd(M)
    check(M[1][3]!=0)
    n=z['grid']
    check(n==3)
    sums={}
    for i in range(16):
        for j in range(16):
            dx=i//4-j//4;dy=i%4-j%4
            sums[dx,dy]=sums.get((dx,dy),0)+M[i//4][j//4]*M[i%4][j%4]
    for (x,y),v in sums.items():
        if v:
            for i in (x-1,x+1):
                for j in (y-1,y+1):
                    check(abs(i)<=n and abs(j)<=n and max((i+j)**2,(i-j)**2)<=2*n*n)
    check(sums[0,0]==1024 and sum(sums.values())*2304==361*n*n*sums[0,0])

def cosines(x,n):
    # T_(2k)=2T_k^2-1; T_(2k+1)=2T_k T_(k+1)-x.
    # Clip to [-1,1]. Lipschitz error at most 4 times preceding max + 1.
    f=[S,x*(S//P)]
    e=[0,0]
    for m in range(2,n):
        i=m//2;j=m-i
        v=2*f[i]*f[j]//S-f[m%2]
        f.append(min(S,max(-S,v)))
        e.append(2*(e[i]+e[j])+1)
    return f,max(e)

def certify(nodes,n,is_tent,target):
    check(len(nodes)>0)
    terms=[]
    total=P
    for a,b,c in nodes:
        check(abs(a)<=P and abs(b)<=P and a<=b and c>0)
        u,e=cosines(a,n);v,h=cosines(b,n)
        total+=c
        terms.append((u,v,c))
    check(total*10**9<=target*n*n*P)
    budget=0
    d=isqrt(2*n*n)-2*int(is_tent)
    for y in range(n):
        for x in range(max(1,y),min(n,d-y+1)):
            z=2*P*S*S+sum(c*(u[x]*v[y]+u[y]*v[x]) for u,v,c in terms)
            radius=2*(e+h)*S*(total-P)
            orbit={(i*s,j*t) for i,j in [(x,y),(y,x)] for s in (-1,1) for t in (-1,1)}
            budget+=len(orbit)*(abs(z)+radius)
    bound=Fraction(2*S*S*total+budget,2*S*S*P*n*n)
    check(bound<=Fraction(target,10**9))
    return (bound*10**12).__ceil__()

def bad(desc,fun,*args):
    try:
        fun(*args)
    except ArithmeticError:
        print('failed as intended',desc)
        return
    raise RuntimeError('accepted '+desc)

if __name__=='__main__':
    z=json.loads((base/'lower.json').read_bytes())
    primal(z)
    print('half area (-16+16 sqrt(2))/8; tent 361/2304')
    for key,v in [('corner',[1,-1]),('sectors',9),('grid',4),('radius_denominator',3)]:
        bad(key,primal,z|{key:v})
    for k in range(4):
        A=[r.copy() for r in z['gram']]
        A[k][k]=0
        bad('zero pivot '+str(k),primal,z|{'gram':A})
    check(isqrt(8)-2==0 and Fraction(1,4)<Fraction(8284,10000) and 141420**2<2*100000**2)
    cases=[('tent'+str(j),805413000 if j==12 else 804909000 if j==24 else 828400000)
           for j in range(41,2,-1)]
    for name,limit in [('n24',836752000),('n41',834603208)]+cases:
        rows=[list(map(int,line.split())) for line in (base/(name+'.txt')).read_bytes().splitlines()]
        n=int(name.lstrip("tentn"))
        ub=certify(rows,n,name.startswith('t'),limit)
        print(name,'upper in trillionths',ub)
        if name=='n41':
            bad('n41 removed maximum',certify,sorted(rows,key=lambda r:r[2])[:-1],41,False,limit)
            bad('n41 mass surplus',certify,rows+[[P,P,P]],41,False,limit)
            # sqrt(2)<1.414214; 2b<a-1; |m_i| <= 41(R+1).
            check(1414214**2>2*10**12 and 2<4)
            check(ub*2414214<2*10**12*1007456)
            check((10**10+1)**2*ub+8*10**20 < 834603208*10**23)
            check(2*41*(10**12+1)+1<=164*10**12)
            check(2*10**12+2*(164*10**12)**2*(8*10**10+1)+8*10**38<5*10**49)
            print('support, compact global estimate, tail and ratio pass')
        if name=='tent12':
            for j,p in enumerate([[P+1,P+1,1],[-P,-P,0],[0,P,-5],[0,0,10**20]]):
                bad('extra atom '+str(j),certify,rows+[p],12,True,limit)
            bad('empty',certify,[],12,True,limit)
            bad('reflected half',certify,[[-b,-a,c] for a,b,c in rows],12,True,limit)
            bad('wrong grid',certify,rows,13,True,limit)
