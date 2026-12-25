"""Adapted from the 20261217 expansion and joint caches and pinned B evaluation."""
import numpy as np

def expand(N,B,X,Xd,idmap,old,keys,labels):
 def shortlist(score,k):
  k=min(len(score),k)
  return np.argpartition(score,k-1)[:k]
 def candidate(row):
  n=N[row].astype(float);b=B[row].astype(float)
  den=max(1.,n[n>0].mean());w=n/den; y=b/den
  r=np.divide(b,n,out=np.zeros_like(n),where=n>0)
  xx=X.dot(w);xy=X.dot(y)
  # Greedy constrained least squares. New labels compete on the remaining residual.
  act=[]; coef=np.empty(0);G=[]; proposals=[];fit={}
  v=xx-2*xy
  a=int(v.argmin())
  for it in range(13):
   proposals.extend(shortlist(v,12))
   if a in act:break
   act.append(a)
   g=X.dot(w*Xd[a]);G.append(g)
   ids=np.asarray(act);gram=np.stack([u[ids] for u in G])
   # equality-constrained fit, dropping inactive coefficients
   use=np.arange(len(ids))
   for j in range(len(ids)):
    A=gram[np.ix_(use,use)]+1.e-7*np.eye(len(use))
    z=np.linalg.solve(A,np.c_[xy[ids[use]],np.ones(len(use))])
    t=z[:,0]+z[:,1]*((1-z[:,0].sum())/z[:,1].sum())
    if min(t)>-1.e-9:break
    use=np.delete(use,np.argmin(t))
   coef=np.zeros(len(ids));coef[use]=np.maximum(t,0)
   if it>0 and coef[-1]<1.e-8:break
   if it in (1,2,4,7):fit[it]=dict(zip(act,coef))
   pred=np.dot(coef,np.stack(G)); pp=pred[ids]@coef;py=xy[ids]@coef
   d2=np.maximum(1.e-10,xx-2*pred+pp)
   u=xy-pred-py+pp
   t=np.clip(u/d2,0.,1.)
   v=-(2*u-t*d2)*t
   v[ids]=1.
   a=int(v.argmin())
   if v[a]>-1.e-7:break
  active=dict(zip(act,coef))
  # Each component is re-evaluated conditional on the others.
  # Evidence is aggregated from archived numeric observations, not reconstructed reads.
  baseids=[idmap[x] for x in old[row] if x in idmap]
  ext=list(dict.fromkeys(act+proposals))
  sidx=sorted(set(baseids)|set(ext));I=np.array(sidx)
  L=np.array([active.get(j,0.) for j in I])
  weighted=Xd[I]
  fhat=L@weighted
  diff=y-w*fhat
  norm=xx[I];scores=xy[I];pred=weighted@(w*fhat)
  err=weighted@diff
  diag=np.maximum(0.,L*L*norm+2*L*err)
  dev=np.dot(diff,diff)/(1e-9+w.sum())
  mismatch=weighted@(w*(b==0))+np.sum(w*((b==n)&(n>0)))-weighted@(w*((b==n)&(n>0)))
  loss=weighted@(w*(r<.05))+np.sum(w*(r>.95))-weighted@(w*(r>.95))
  first=norm-2*scores
  order=np.argsort(-L);rank=np.argsort(order);sortL=np.r_[L[order],0.]
  gap=L-sortL[rank+1]
  def context(x):
   return [x, x-x.min(),np.searchsorted(np.sort(x),x)]
  def broad(x):return np.full(len(I),x)
  fs=[L,gap,rank,np.cumsum(sortL)[rank],norm,scores,err,diag,err/(1+norm),scores/(1+norm),broad(den),broad(dev),broad(len(baseids)),broad(L.max()),broad(L@L),broad(sum(L>.04)),broad(sum(L>.10)),np.isin(I,baseids).astype(float)]
  fs+=context(mismatch)+context(loss)+context(first)
  for step in [1,2,4,7]:
   fs.append(np.array([fit.get(step,active).get(i,0.) for i in I]))
  # Distances to the current fitted components; features do not include any label IDs.
  for k in range(3):
   if k<len(order):
    q=order[k];di=norm+norm[q]-2*(weighted@(w*weighted[q]))
    fs.extend([broad(L[q]),di])
   else:fs.extend([broad(0.),broad(0.)])
  return [str(keys[row]),[labels[i] for i in sidx],np.column_stack(fs).round(8).tolist()]
 return candidate(0)

def joint(N,B,X,index,inputs):
 def build(i):
  k,names,features=inputs[i]
  ii=np.array([index[v] for v in names])
  XX=X[ii];incl=(np.ptp(XX,axis=0)>0)&(N[i]>0)
  a=np.asarray(XX[:,incl],float,order='C');n=N[i,incl];b=B[i,incl];p=len(a)
  if not n.size:return [k,np.zeros((p,25)).tolist()]
  eps=.005
  def loglike(z):
   w=eps+(1-2*eps)*np.clip(z,0.,1.)
   return np.log(w)*b+np.log1p(-w)*(n-b)
  def losses(v,weights):
   base=loglike(v);alt=loglike(v+weights[:,None])
   return a@(alt-base).T+np.sum(base,axis=1)
  def solve(start,fixed=False):
   h=np.array(start,dtype=int);size=len(h);z=np.ones(size)/size
   for itr in range(9):
    last=h.copy();prev=z.copy()
    for j in range(size):
     if size==1:
      scores=losses(np.zeros((1,len(n))),np.ones(1));h[0]=np.argmax(scores[:,0]);break
     other=np.arange(size)!=j
     base=z[other]@a[h[other]]/(1-z[j])
     if fixed:w=np.array([1/size])
     else:
      w=np.unique(np.r_[z[j],1/size,np.linspace(.025,min(.97,2.1/size),20),np.clip(z[j]+np.array([-.015,.015]),.015,.98)])
     scores=losses((1-w[:,None])*base,w)
     scores[h[other],:]=-np.inf
     row,col=np.unravel_index(np.argmax(scores),scores.shape)
     z[other]*=(1-w[col])/(1-z[j]);z[j]=w[col];h[j]=row
    if np.array_equal(h,last) and np.max(np.abs(z-prev))<1.e-6:break
   ll=loglike(z@a[h]).sum()
   return ll,h,z
  def initadd(h,z):
   w=np.array([1./(1+len(h))]);base=(z@a[h])[None,:]*(1-w[0])
   score=losses(base,w)[:,0];score[h]=-np.inf
   return list(h)+[int(score.argmax())]
  weights=np.array(features)[:,0]
  ss=np.argsort(-weights,kind='stable')
  feats=[];trials=[]
  for size in range(1,min(p,7)+1):
   seeds=[ss[:size]]
   if size>1:seeds.append(initadd(h,z))
   solutions=[solve(seed,True) for seed in seeds]
   eq=max(solutions,key=lambda t:t[0])
   solutions.extend([solve(eq[1])])
   if size>1:solutions.append(solve(seeds[-1]))
   score,h,z=max(solutions,key=lambda t:t[0])
   r=np.zeros(p);r[h]=z
   eqmass=np.zeros(p);eqmass[eq[1]]=1./size
   trials.append((score,r,eq[0],eqmass))
  s=np.array([u[0] for u in trials]);wmat=np.array([u[1] for u in trials])
  smat=np.array([u[3] for u in trials]);eqs=np.array([u[2] for u in trials])
  cols=[wmat.mean(0),wmat.max(0),smat.mean(0),smat.max(0),(wmat>0).sum(0),(smat>0).sum(0)]
  for penalty in [3.,7.,14.]:
   sc=s-penalty*np.arange(len(s));j=sc.argmax()
   probs=np.exp((sc-sc.max())/2);probs/=probs.sum()
   cols.extend([wmat[j],probs@wmat,probs@(wmat>0),np.full(p,j+1)])
  j=(s-7*np.arange(len(s))).argmax()
  w=wmat[j];sel=np.where(w>0)[0];sz=len(sel);zhat=w@a
  data=losses(zhat-w[sel,None]*a[sel],w[sel])
  margins=data-s[j];margins[sel,np.arange(sz)]=-np.inf
  best=margins.max(0)
  diff=margins.max(1);diff[sel]=-best
  cols.extend([diff,smat[(eqs-7*np.arange(len(s))).argmax()],np.full(p,s[j]-eqs[j])])
  for penalty in [3.,7.]:
   sc=eqs-penalty*np.arange(len(s));probs=np.exp((sc-sc.max())/2);probs/=probs.sum()
   cols.extend([probs@smat,probs@(smat>0)])
  return [k,np.column_stack(cols).round(7).tolist()]
 return build(0)[1]

def em(n,b,mat):
 # Conditional abundance on fixed selected set. Marginal count likelihood.
 k=len(mat)
 if k==1:return np.ones(1),0,1,0.
 use=(np.ptp(mat,axis=0)>0)&(n>0)
 rows=mat[:,use].T
 rank=np.linalg.matrix_rank(np.vstack((rows,np.ones(k))))
 if not use.any():return np.ones(k)/k,0,rank,0.
 pat,key=np.unique(rows,axis=0,return_inverse=True)
 h=np.bincount(key,weights=b[use]);l=np.bincount(key,weights=n[use]-b[use])
 W=np.r_[h,l];Z=np.vstack([pat,1-pat])*.99+.005
 Z=Z[W>0];W=W[W>0];W/=W.sum()
 x=np.ones(k)/k
 for it in range(1,50001):
  g=Z.T@(W/(Z@x))
  y=x*g;y/=y.sum()
  if np.max(abs(y-x))<1e-10 and g.max()-1<1e-7: x=y;break
  x=y
 gap=(Z.T@(W/(Z@x))).max()-1
 if gap>1.e-7:
  from scipy.optimize import minimize
  sol=minimize(lambda v:-W@np.log(Z@v),x,method='SLSQP',jac=lambda v:-Z.T@(W/(Z@v)),bounds=[(0.,1.)]*k,constraints=[dict(type='eq',fun=lambda v:v.sum()-1,jac=lambda v:np.ones(k))],options=dict(ftol=1.e-14,maxiter=500))
  if sol.success and sol.fun<=-W@np.log(Z@x)+1e-13:
   x=sol.x/sol.x.sum();gap=(Z.T@(W/(Z@x))).max()-1
 assert np.all(x>=0) and np.isfinite(x).all()
 return x,it,rank,float(gap)
