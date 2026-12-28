"""Independent Gaussian ML check on Mplus printed sample statistics.
This is a Python covariance fit, not a lavaan run. The raw data are not used.
"""
import numpy as np, pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from pathlib import Path
import json
base=Path(__file__).parent
S=pd.read_csv(base/'mplus_sample_covariance.csv',index_col=0)
names=S.index.tolist(); assert list(S.columns)==names
ref=pd.read_csv(base/'mplus_parameter_reference.csv',keep_default_na=False)
factors=list(dict.fromkeys(ref.loc[ref.op=='=~','lhs']))
ix={x:i for i,x in enumerate(names)};jx={x:i for i,x in enumerate(factors)}
q=len(names);k=len(factors);n=542
S=S.to_numpy()
use=ref[ref.op!='~1'];free=sorted(set(use.mplus_id)-{0});nfree=len(free)
ii={j:i for i,j in enumerate(free)}
start=np.array([float(use.loc[use.mplus_id==j,'estimate'].iloc[0]) for j in free])
se=np.array([float(use.loc[use.mplus_id==j,'se'].iloc[0]) for j in free])
# Scale parameter steps, using SEs as conditioning information only.
scale=np.maximum(se,0.004)
Ls=np.zeros((q,k));Ps=np.zeros((k,k));Rs=np.zeros((q,q));maps=[[],[],[]]
for r in use.itertuples():
  if r.op=='=~':
    m=0;a,b=ix[r.rhs],jx[r.lhs]
  elif r.lhs in jx:
    m=1;a,b=jx[r.lhs],jx[r.rhs]
  else:
    m=2;a,b=ix[r.lhs],ix[r.rhs]
  mat=[Ls,Ps,Rs][m]
  if r.mplus_id:
    maps[m].append((a,b,ii[r.mplus_id]))
    if m!=0 and a!=b: maps[m].append((b,a,ii[r.mplus_id]))
  else:
    mat[a,b]=float(r.estimate)
    if m!=0:mat[b,a]=float(r.estimate)
maps=[tuple(np.array(v,dtype=int).T) for v in maps]
def matfun(x):
 mats=[a.copy() for a in [Ls,Ps,Rs]]
 for mat,(a,b,i) in zip(mats,maps):mat[a,b]=x[i]
 return mats
I=np.eye(q);sign,logdet_s=np.linalg.slogdet(S);assert sign>0
def stats(x):
 L,P,R=matfun(x);V=L@P@L.T+R
 c,lower=cho_factor(V,lower=True,check_finite=False)
 inv=cho_solve((c,lower),I,check_finite=False)
 logdet_v=2*np.log(np.diag(c)).sum()
 f=logdet_v+np.sum(inv*S.T)-logdet_s-q
 G=inv-inv@S@inv
 gradm=[2*G@L@P,L.T@G@L,G]
 g=np.zeros(nfree)
 for grad,(a,b,i) in zip(gradm,maps):g+=np.bincount(i,weights=grad[a,b],minlength=nfree)
 return f,g,V
def objective(z):
 x=start+scale*z
 try:
  f,g,V=stats(x);return f*n/2,g*scale*n/2
 except np.linalg.LinAlgError:
  return 1e12,np.zeros_like(z)
baseline=n*(np.log(np.diag(S)).sum()-logdet_s)
df0=q*(q-1)/2;df=q*(q+1)/2-nfree
def fit(x):
 f,g,V=stats(x);chi=n*f
 ll=-(n/2)*(q*(np.log(2*np.pi)+1)+logdet_s+f)
 return dict(chisq=chi,df=df,loglik=ll,baseline_chisq=baseline,cfi=1-max(chi-df,0)/max(baseline-df0,chi-df,0),rmsea=np.sqrt(max((chi-df)/(df*n),0)),max_gradient=float(np.max(abs(g*scale*n/2))),min_eigenvalues=[float(np.linalg.eigvalsh(m).min()) for m in matfun(x)[1:]])
print('nfree (covariance only)',nfree,'total',nfree+q,'input moments eigenvalue',np.linalg.eigvalsh(S).min(),flush=True)
init=fit(start);print('Mplus printed estimates evaluated at printed sample stats',init,flush=True)
iteration=0
def cb(z):
 global iteration
 iteration+=1
 if iteration%20==0:print('iteration',iteration,'chi2',round(2*objective(z)[0],5),flush=True)
res=minimize(objective,np.zeros(nfree),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':2000,'ftol':1e-13,'gtol':1e-5,'maxcor':20,'maxls':40})
x=start+scale*res.x
final=fit(x)
print(res.message,res.nit,res.nfev,flush=True)
print('refitted',final,flush=True)
print('parameter RMSE',np.sqrt(np.mean((x-start)**2)),'max difference',np.max(abs(x-start)),flush=True)
pd.DataFrame({'mplus_id':free,'mplus_printed':start,'scipy_refit':x,'difference':x-start}).to_csv(base/'python_refit_parameters.csv',index=False)
summary={'source':'Rounded Mplus sample moments; independent Python ML fit, not lavaan','mplus_exact':{'chisq':20298.072,'df':13619,'loglik':-99859.197,'baseline_chisq':70255.221,'cfi':.881,'rmsea':.030},'printed_parameters':init,'refitted':final,'optimizer':str(res.message),'iterations':int(res.nit),'parameter_rmse':float(np.sqrt(np.mean((x-start)**2))),'max_absolute_difference':float(np.max(abs(x-start)))}
(base/'python_refit_summary.json').write_text(json.dumps(summary,indent=2))
# Compare the intended cross-rater variance of every scale in the report.
L,P,R=matfun(x)
V=L@P@L.T+R
D='neoac'
sets={
 'B10':dict(n=[2,8],e=[2,8],o=[4,9],a=[1,5],c=[1,5]),
 'B15':dict(n=[2,4,8],e=[1,2,8],o=[1,4,6],a=[4,7,8],c=[1,5,7]),
 'B44':dict(n=range(1,9),e=range(1,9),o=range(1,11),a=range(1,10),c=range(1,10))}
valid=[]
for ins,ss in sets.items():
 for r in 'sp':
  for d in D:
   ids=[ix[r+'_'+d+str(i)] for i in ss[d]];f=jx[d]
   pct=100*L[ids,f].sum()**2*P[f,f]/V[np.ix_(ids,ids)].sum()
   valid.append(dict(instrument=ins,rater=r.upper(),domain=d.upper(),python_intended=pct))
valid=pd.DataFrame(valid).merge(pd.read_csv(base/'mplus_reference_validity.csv')[['instrument','rater','domain','intended']],on=['instrument','rater','domain'])
valid['diff']=valid.python_intended-valid.intended
valid[['instrument','rater','domain','intended','python_intended','diff']].to_csv(base/'python_refit_validity.csv',index=False)
print('Max absolute intended-variance difference (percentage points):',valid['diff'].abs().max())
