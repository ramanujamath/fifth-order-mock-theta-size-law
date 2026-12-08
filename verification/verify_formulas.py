"""Numerical checks for Section 3 of the paper (Python 3, standard library only).

1. The coefficients of (q;q)_oo f_0 and (q;q)_oo f_1, computed from the q-series
   definitions, are compared with the signed cone count x^2 - 40 y^2 = m (N <= 1500).
2. The sign character s is computed for split primes p < 400, p != 31.
3. Lemma 3.4 (Fourier coefficients of S_r) is tested for random r.
4. Lemma 3.2(2), |a_i(N)| = 2 |S_r(theta(P))|, is tested for random r and p.

The proofs in the paper do not depend on these computations.
"""
import math,cmath,random
from fractions import Fraction
# (a) q-series from definition vs cone formula
Q=1500
def mul1(a,k,s): # multiply by (1+s q^k)
    for n in range(Q,k-1,-1): a[n]+=s*a[n-k]
def div1(a,k,s):
    for n in range(k,Q+1): a[n]-=s*a[n-k]
def coeffs(i):
    tot=[0]*(Q+1); cur=[0]*(Q+1); cur[0]=1; n=0
    while n*n+i*n<=Q:
        sh=n*n+i*n
        for t in range(Q+1-sh): tot[t+sh]+=cur[t]
        n+=1; div1(cur,n,1)
    for k in range(1,Q+1): mul1(tot,k,-1)
    return tot
def cone(m,i):
    s=0;r=0
    res={0:(1,9),1:(3,7)}[i]
    for x in range(1,int(math.sqrt(m/.6))+2):
        if x%10 in res and (x*x-m)>=0 and (x*x-m)%40==0:
            y=math.isqrt((x*x-m)//40)
            if y*y*40==x*x-m and 10*y<x:
                s+=(1 if x%10==res[0] else -1)*(-1)**y*(1 if y==0 else 2)
    return s
for i in (0,1):
    a=coeffs(i); print(i,a[:14],all(a[N]==cone(40*N+[1,9][i],i) for N in range(Q+1)))
# (b) ideals
L=math.log(19+6*math.sqrt(10)); h=math.atanh(math.sqrt(.4)); s10=math.sqrt(10)
print("L,h",L,h)
def chi(p): return 0 if p in(2,5) else (1 if pow(10,(p-1)//2,p)==1 else -1)
def isp(n): return n>1 and all(n%d for d in range(2,math.isqrt(n)+1))
def rt(p): return next(r for r in range(p) if (r*r-10)%p==0)
def gen(facs):
    """tot. pos. generator x+z sqrt10 of product of (p,root)^e (distinct primes, coprime to conj); None if non-principal"""
    n=1;M=[]
    for p,r,e in facs:
        n*=p**e
        # hensel
        R=r;q=p
        while q<p**e:
            q=min(q*q,p**e); R=(R-(R*R-10)*pow(2*R,-1,q))%q
        M.append((p**e,R))
    z=0; lim=int(math.sqrt(n)*math.sinh(L/2)/s10)+3
    for z in range(-lim,lim+1):
        v=n+10*z*z; x=math.isqrt(v)
        if x*x==v and all((x+z*R)%q==0 for q,R in M): return x,z,n
    return None
def w(x,z):
    assert z%2==0 and x%10 in(1,9); return (1 if x%10==1 else -1)*(-1)**(z//2)
def th(x,z): return math.atanh(z*s10/x)
# p3 with 7+2sqrt10 = p3^2
r3=next(r for r in (1,2) if (7+2*pow(1,1)*(next(R for R in range(9) if (R*R-10)%9==0 and R%3==r)))%9==0)
g=gen([(3,r3,2)]); print("p3^2 gen",g)
psi3=cmath.exp(1j*(0 if w(*gen([(3,r3,4)])[:2])==1 else math.pi)/4)
r31=rt(31); psi31=cmath.sqrt(w(*gen([(31,r31,2)])[:2])); 
th3=h
g=gen([(31,r31,1)]); 
th31=th(*g[:2]) if g else th(*gen([(31,r31,1),(3,r3,1)])[:2])-th3
def data(p,r):
    if p==3:
        a=(th3,psi3); return a if r==r3 else (-th3,psi3)  # s(3)=1 tested below through a_i
    if p==31: 
        if r==r31: return th31,psi31
    g=gen([(p,r,1)])
    t=th(*g[:2]) if g else th(*gen([(p,r,1),(3,r3,1)])[:2])-th3
    for i in range(4):
        for k in range(2):
            if p*3**i*31**k%40==1 and not(p==31 and k):
                f=[(p,r,1)]+([(3,r3,i)] if i else [])+([(31,r31,k)] if k else [])
                G=gen(f); return t,w(G[0],G[1])/(psi3**i*psi31**k)
    # p==31 conj
    n=31
    return -th31, None
split=[p for p in range(3,400) if isp(p) and chi(p)==1 and p!=31]
D={}
for p in split:
    r=rt(p); D[p]=[data(p,r3 if p==3 else r),data(p,(3-r3) if p==3 else p-r)]
sv={}
for p in split:
    q=D[p][0][1]/D[p][1][1]; assert abs(q.imag)<1e-9 and abs(abs(q.real)-1)<1e-9
    sv.setdefault(p%40,set()).add(round(q.real))
print("s by class",sv)
inert=[7,11,17,19,23]; inert=[p for p in inert if chi(p)==-1]
def inertpsi(p): # ideal (p), norm p^2
    i=next((i,k) for i in range(4) for k in range(2) if p*p*3**i*31**k%40==1)
    G=gen(([(3,r3,i[0])] if i[0] else [])+([(31,r31,i[1])] if i[1] else [])) if i!=(0,0) else (1,0,1)
    return w(p*G[0],p*G[1])/(psi3**i[0]*psi31**i[1])
def ideals(f):
    L0=[(0.,1.+0j)]
    for p,e in f.items():
        if chi(p)==-1:
            c=inertpsi(p)**(e//2); L0=[(t,s*c) for t,s in L0]
        else:
            (t1,s1),(t2,s2)=D[p]
            L0=[(t+n*t1+(e-n)*t2,s*s1**n*s2**(e-n)) for t,s in L0 for n in range(e+1)]
    return L0
def nrm(t): t=math.fmod(t,L); return min(abs(t),L-abs(t))
def S(f,t): return sum(s for a,s in ideals(f) if nrm(t+a)<h)
def rr():
    f={}
    if random.random()<.6: f[3]=random.randint(1,5)
    for p in random.sample(split[1:],random.randint(0,3)): f[p]=random.choice([1,1,1,2,3])
    if random.random()<.4: f[random.choice(inert)]=2
    return f
random.seed(1); mx=0;T=0
for _ in range(400):
    f=rr(); I=ideals(f)
    for j in (1,2,3,5,17,100):
        d=abs(sum(s*cmath.exp(2j*math.pi*j*a/L) for a,s in I)*math.sin(2*math.pi*j*h/L)/(math.pi*j))
        F=abs(math.sin(math.pi*j*(f.get(3,0)+1)*2*h/L))/(math.pi*j)
        for p,e in f.items():
            if p!=3 and chi(p)==1:
                sp=list(sv[p%40])[0]; ph=D[p][0][0]-D[p][1][0]
                F*=abs(sum(sp**n*cmath.exp(2j*math.pi*n*j*ph/L) for n in range(e+1)))
        mx=max(mx,abs(d-F)); T+=1
print("fourier tests",T,"max diff",mx)
cnt=[0,0];bad=0;nz=0
for _ in range(60000):
    f=rr(); r=math.prod(p**e for p,e in f.items()); 
    if r>4*10**7: continue
    p=random.choice(split[1:])
    if p in f: continue
    m=p*r
    if m%40 not in(1,9) : continue
    i=0 if m%40==1 else 1
    if cnt[i]>=600: continue
    a=cone(m,i); v=abs(S(f,D[p][0][0])); cnt[i]+=1; nz+=a!=0
    if abs(abs(a)-2*v)>1e-6: bad+=1; print("BAD",f,p,a,v)
    if min(cnt)>=600: break
print("Lemma 3.2(2) tests",cnt,"nonzero",nz,"bad",bad)
