"""Independent checks for R14. Exact rational tests plus numerical LP corroboration."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from random import Random
from math import prod
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, eye, hstack, vstack

rng=Random(20261201)

def pmf(prior,x,y):
    return sum((w*prod(g[i] if v else 1-g[i] for i,v in zip(x,y)) for w,g in prior),F(0))
def num(prior,p,x,y):
    return sum((w*g[p]*prod(g[i] if v else 1-g[i] for i,v in zip(x,y)) for w,g in prior),F(0))
def mom(prior,x):
    return sum((w*prod(g[i] for i in x) for w,g in prior),F(0))
def prior(k):
    weights=[rng.randrange(1,10) for _ in range(3)]
    return [(F(w,sum(weights)),tuple(sorted(F(rng.randrange(9),8) for _ in range(k)))) for w in weights]

def check(n,k,w,G,H):
    patterns=list(product((0,1),repeat=n))
    d=F(0); risk=F(0); ndiff=F(0); zeros=0
    for x in product(range(k),repeat=n):
        px=prod(w[i] for i in x)
        for y in patterns:
            z=pmf(G,x,y); zh=pmf(H,x,y)
            d+=px*abs(z-zh)/2
            zeros+=bool(z and not zh)
            for p in range(k):
                a=num(G,p,x,y); b=num(H,p,x,y)
                ndiff+=px*w[p]*abs(a-b)
                if z:
                    oracle=a/z; plug=b/zh if zh else F(1,2)
                    assert z*(oracle-plug)**2<=abs(a-b)+abs(z-zh)
                    risk+=px*w[p]*z*(oracle-plug)**2
    for r in range(1,n+1):
        im=sum((prod(w[i] for i in x)*abs(mom(G,x)-mom(H,x)) for x in product(range(k),repeat=r)),F(0))
        assert im<=d
    top=sum((prod(w[i] for i in x)*abs(mom(G,x)-mom(H,x)) for x in product(range(k),repeat=n+1)),F(0))
    assert top<=F(1,4**n)+(2**(n+1)-2)*d
    C=2**n*(3*2**n-3)+2
    assert ndiff<=F(1,2**n)+(C-2)*d
    assert risk<=F(1,2**n)+C*d
    return zeros

count=zero=0
for n,k,reps in [(1,2,45),(2,3,35),(3,3,20),(4,2,20)]:
    for _ in range(reps):
        v=[rng.randrange(1,8) for i in range(k)]; w=[F(a,sum(v)) for a in v]
        zero+=check(n,k,w,prior(k),prior(k)); count+=1
    G=[(F(1),tuple(F(1,2) for i in range(k)))]; H=[(F(1),tuple(F(0) for i in range(k)))]
    zero+=check(n,k,[F(1,k)]*k,G,H);count+=1
    zero+=check(n,k,[F(1)]+[F(0)]*(k-1),G,H);count+=1
bins=0
for _ in range(300):
    k=rng.randrange(2,15); cuts=sorted(set([0,k]+[rng.randrange(1,k) for _ in range(5)]))
    v=[rng.randrange(1,20) for i in range(k)]; w=[F(a,sum(v)) for a in v]
    g=sorted(F(rng.randrange(21),20) for i in range(k));err=F(0);maxmass=F(0)
    for l,r in zip(cuts,cuts[1:]):
        mass=sum(w[l:r]); mean=sum(w[i]*g[i] for i in range(l,r))/mass
        err+=sum(w[i]*abs(g[i]-mean) for i in range(l,r));maxmass=max(maxmass,mass)
    assert err<=maxmass; bins+=1
print(f'Exact rational stability checks: {count}; positive conditional true/zero fitted pattern occurrences: {zero} (including zero design mass); bin approximation checks: {bins}; all passed.',flush=True)

# The following independent fit checks are numerical, not universal proofs.
rng=np.random.default_rng(20261201)
count=0; max_lp_residual=0.
for n,K,J,M,reps in [(1,3,4,25,30),(2,2,5,40,30),(2,3,4,50,30),(3,2,4,50,30)]:
    atoms=np.array(list(combinations_with_replacement(np.arange(J+1)/J,K)))
    pat=np.array(list(product(range(2*K),repeat=n)))
    x=pat//2; y=pat%2; S=len(x)
    for rep in range(reps):
        w=rng.dirichlet(np.ones(K)); trueatoms=np.sort(rng.random((4,K)),axis=1); prior_weights=rng.dirichlet(np.ones(4))
        if rep%10==0:
            w[:]=0; w[0]=1; trueatoms[0]=0; trueatoms[1]=1
        def joint(a,weight,design):
            probs=a[:,x]; lik=np.prod(np.where(y[None,:,:],probs,1-probs),axis=-1)
            return (weight@lik)*np.prod(design[x],axis=-1)
        P=joint(trueatoms,prior_weights,w); P=P/P.sum(); Q=rng.multinomial(M,P)/M
        wh=np.bincount(x[:,0],weights=Q,minlength=K)
        d0=np.abs(Q-P).sum()/2
        def designmat(design):
            probs=atoms[:,x]; lik=np.prod(np.where(y[None,:,:],probs,1-probs),axis=-1)
            return lik.T*np.prod(design[x],axis=-1)[:,None]
        A=designmat(wh); B=designmat(w); N=len(atoms)
        C=vstack([hstack([csr_matrix(A),-eye(S)]),hstack([-csr_matrix(A),-eye(S)])]).tocsr()
        sol=linprog(np.r_[np.zeros(N),np.ones(S)/2],A_ub=C,b_ub=np.r_[Q,-Q],A_eq=np.r_[np.ones(N),np.zeros(S)][None,:],b_eq=[1],bounds=(0,None),method='highs')
        assert sol.success,sol.message
        h=sol.x[:N]; assert np.isclose(h.sum(),1)
        fiterr=np.abs(A@h-Q).sum()/2
        trueerr=np.abs(B@h-P).sum()/2
        rounderr=np.abs(joint(np.floor(trueatoms*J)/J,prior_weights,wh)-Q).sum()/2
        assert fiterr<=rounderr+1e-8
        assert fiterr<=n/J+(n+1)*d0+1e-8
        assert trueerr<=n/J+2*(n+1)*d0+1e-8
        max_lp_residual=max(max_lp_residual,abs(fiterr-sol.fun)); count+=1
print(f'Finite-grid LP checks: {count}; maximum difference between LP objective and directly recomputed TV: {max_lp_residual:.3g}; all passed.',flush=True)
