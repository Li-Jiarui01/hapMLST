"""Physical-fragment mixture likelihood on candidate-variable coordinates only."""
import numpy as np
from fragments import layout,coordinates,b62
from scipy.sparse import csr_matrix
from scipy.optimize import minimize
FEATURES=['soft','competitive','mismatch','unique_best','strict','em_mass','mass_rank',
          'drop_cost','swap_margin','joint_support','residual_gain','multi_fraction','multi_n','mean_span']
def mismatch(sp,dbroot,ids,f,n,shuffle=False):
    d=b62.db(sp)
    _,base=layout(sp,dbroot)
    first,inv,_=coordinates(sp)
    x=d['X'][[d['index'][z] for z in ids]].toarray().astype('u1') ^ d['flip'].astype('u1')
    var=(np.ptp(x,axis=0)>0)&(n>0)
    cols=np.flatnonzero(var)
    sites,j=np.unique(inv[cols],return_inverse=True)
    fi,s,v=f[:3]
    keep=np.isin(s,sites)
    fi=fi[keep];s=s[keep];v=v[keep].copy()
    if not len(s):return np.empty((0,len(ids))),np.empty(0,int)
    if shuffle:
        rng=np.random.RandomState(1223)
        for idx in np.split(np.argsort(s,kind='stable'),np.cumsum(np.unique(s,return_counts=True)[1])[:-1]):
            v[idx]=v[rng.permutation(idx)]
    # Categorical states include an implicit other allele. Never count a multi-allelic site twice.
    groups=np.zeros((len(sites),len(ids)),dtype='u1')
    canon=np.zeros((len(sites),5),dtype='u1')
    for c,g in zip(cols,j):
        bit=x[:,c].astype(bool)
        if np.any(groups[g,bit]):raise ValueError('Multi-hot state in ST reference')
        groups[g,bit]=base[c];canon[g,base[c]]=base[c]
    sid=np.searchsorted(sites,s)
    state=canon[sid,v]
    _,row,span=np.unique(fi,return_inverse=True,return_counts=True)
    seen=csr_matrix((np.ones(len(row)),(row,sid*5+state)),shape=(len(span),5*len(sites)))
    signature=(groups[:,None,:]==np.arange(5)[None,:,None]).reshape(-1,len(ids))
    return span[:,None]-seen.dot(signature.astype(float)),span
def emission(mm):
    # Error floor and per-fragment normalization remove candidate-independent factors.
    return np.maximum(np.power(.005/.995,mm-mm.min(1,keepdims=True)),1e-8)
def phase_features(mm,span,x):
    ok=span>=2
    if not ok.any():return np.zeros((len(x),len(FEATURES)))
    m=mm[ok]
    z=emission(m)
    w=np.full(len(x),1./len(x))
    for _ in range(80):
        w*=z.T@(1./(z@w))/len(z)
        w/=w.sum()
    mass=np.maximum(1e-9,z@w)
    cost=np.log(mass[:,None]/np.maximum(1e-9,mass[:,None]-z*w+1e-10)).sum(0)
    # Conditional substitution under the best 7-penalty count mixture.
    a=x[:,37+10].copy()
    if a.sum()==0:a[:]=1.
    a/=a.sum()
    pred=z@a
    scores=[]
    for i in np.where(a>0)[0]:
        ll=np.log(np.maximum(1e-12,pred[:,None]+a[i]*(z-z[:,i,None]))).sum(0)-np.log(pred).sum()
        ll[i]=-np.inf
        scores.append(ll)
    mat=np.array(scores)
    margin=mat.max(0)
    for h,i in enumerate(np.where(a>0)[0]):margin[i]=-mat[h].max()
    gain=np.log(.95+.05*z/pred[:,None]).sum(0)
    best=z==1
    out=np.column_stack([z.mean(0),(z/z.sum(1,keepdims=True)).mean(0),
        (m/span[ok,None]).mean(0),(best&(best.sum(1,keepdims=True)==1)).sum(0),
        (m==0).mean(0),w,np.searchsorted(np.sort(-w),-w),cost,margin,a*w,gain,
        np.full(len(w),ok.mean()),np.full(len(w),np.log1p(ok.sum())),np.full(len(w),span[ok].mean())])
    assert np.isfinite(out).all()
    return out

def quantify(sp,ids,chosen,n,b,m,h,alpha):
    d=b62.db(sp)
    k=len(chosen)
    mat=d['X'][[d['index'][ids[i]] for i in chosen]].toarray()
    a,it,rank,gap=b62.em(n,b,mat)
    flags=[]
    if gap>1e-7:flags.append('fit_check')
    if rank<k:flags.append('nonunique')
    mm=m[:,chosen].astype(float)
    use=np.ptp(mm,axis=1)>0
    nlink=int((use&(h>=2)).sum())
    if alpha and nlink and k>1:
        # Each informative physical fragment contributes once in this alternative fit.
        z=emission(mm[use])
        z,c=np.unique(z,axis=0,return_counts=True)
        w=c/c.sum()
        t=np.full(k,1./k)
        for _ in range(500):
            g=z.T@(w/(z@t))
            u=t*g;u/=u.sum()
            if abs(u-t).max()<1e-10 and max(g)<1.0000001:break
            t=u
        if (z.T@(w/(z@t))).max()>1.0000001:
            sol=minimize(lambda v:-w@np.log(z@v),t,jac=lambda v:-z.T@(w/(z@v)),
                method='SLSQP',bounds=[(0.,1.)]*k,constraints=[dict(type='eq',fun=lambda v:v.sum()-1,jac=lambda v:np.ones(k))],options=dict(ftol=1e-13,maxiter=300))
            if sol.success:t=sol.x/sol.x.sum()
        if (z.T@(w/(z@t))).max()>1.000001:flags.append('fit_check')
        a=(1-alpha)*a+alpha*t
    if min(a)<1e-6:flags.append('near_zero')
    assert np.isfinite(a).all() and abs(a.sum()-1)<1e-7 and min(a)>=0
    return a,'+'.join(sorted(set(flags))) or 'ok',nlink
def score_model(x,obj):
    from scipy.special import expit
    def one(row):
        v=obj['intercept']
        for tree in obj['trees']:
            node=tree[0]
            while len(node)>1:
                i,cut,l,r=node
                node=tree[l if row[i]<=cut else r]
            v+=node[0]
        return v
    return expit([one(row) for row in x])

