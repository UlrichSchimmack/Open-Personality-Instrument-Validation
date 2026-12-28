"""BFI-10, BFI-S, BFI-44 validation report — ESCS MTMM analysis.

Requirements: Python 3, numpy, pandas. Install with:
    python -m pip install numpy pandas

Run from the repository's BFI folder:
    python BFI_variance_decomposition.py

The script reads the final Mplus text output containing model estimates,
estimated and observed covariance matrices, and MODEL CONSTRAINT results.
It does not refit the model. It reconstructs the implied covariance matrix
and verifies the variance decomposition. Values are conditional on the
specified orthogonal common-domain measurement model and rounded estimates.

Outputs: variance_decomposition.csv, self_peer_agreement.csv,
metatrait_correlations.csv, correlation_decomposition.csv, matching_domain.csv.
Instrument codes: B10=BFI-10, B15=BFI-S, B44=BFI-44, M40=Mini-Markers,
A84=all 84 items. S=self, P=average peer, L=pooled broad-only component.
Percentages are on the 0–100 scale; correlations/alpha on the 0–1 scale
(with negative values possible for correlations).
"""
from pathlib import Path
import re,itertools, numpy as np, pandas as pd
import argparse

parser = argparse.ArgumentParser(description="Reproduce the BFI validation report's scale-score variance and covariance decompositions.")
parser.add_argument("mplus_output", nargs="?", type=Path,
    default=Path(__file__).resolve().parent / "escs_bfi_mm_mtmm_eval_revised_with_ci.out",
    help="Path to the final Mplus output (default: alongside this script).")
parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent,
    help="Directory for generated CSV files.")
args = parser.parse_args()
p = args.mplus_output
s=p.read_text()
model=s.split('\nMODEL RESULTS\n')[1].split('\nNew/Additional Parameters\n')[0]
# Identify blocks from nonindented headings and numeric estimates in indented rows.
est={}
for l in model.splitlines():
 t=l.split()
 if len(t)==2 and t[1] in ['BY','WITH','ON']:
  block,op=t
 elif len(t)==1 and t[0] in ['Intercepts','Means','Variances']:
  block,op=t[0],t[0]
 elif t==['Residual','Variances']:
  block,op='Residual','Residual'
 elif len(t)==5 and re.fullmatch(r'[A-Z][A-Z0-9_]*',t[0]):
  try: vals=list(map(float,t[1:]))
  except ValueError: continue
  est.setdefault(op,{})[(block,t[0])]=vals[0]
print({k:len(v) for k,v in est.items()})
def matrix_by_header(s,header):
  values={}
  heads=[]
  lines=s.splitlines()
  for i,l in enumerate(lines):
    if l.strip()!=header: continue
    cols=lines[i+1].strip().split()
    assert lines[i+2].strip().startswith('_')
    heads+=cols
    j=i+3
    while j<len(lines) and lines[j].strip():
      t=lines[j].split()
      for c,v in zip(cols,t[1:]):
        try: values[t[0],c]=values[c,t[0]]=float(v)
        except ValueError: raise ValueError((header,lines[j]))
      j+=1
  assert len(heads)==len(set(heads))
  return pd.DataFrame([[values[a,b] for b in heads] for a in heads],index=heads,columns=heads)
P=matrix_by_header(s,'ESTIMATED COVARIANCE MATRIX FOR THE LATENT VARIABLES')
V=matrix_by_header(s,'Model Estimated Covariances')
obs=matrix_by_header(s.split('MODEL FIT INFORMATION')[0],'Covariances')
print(P.shape,V.shape,obs.shape)
assert list(V.index)==list(obs.index)
items=V.index.tolist(); factors=P.index.tolist()
L=pd.DataFrame(0.,index=items,columns=factors)
for (f,i),val in est['BY'].items(): L.loc[i,f]=val
R=pd.DataFrame(0.,index=items,columns=items)
for (_,i),val in est['Residual'].items(): R.loc[i,i]=val
for (a,b),val in est['WITH'].items():
 if a in items and b in items: R.loc[a,b]=R.loc[b,a]=val
check=L@P@L.T+R
print('matrix max deviation',abs(check-V).to_numpy().max(), 'rms',np.sqrt(np.mean((check-V).to_numpy()**2)), 'min eigen P, R, V',[np.linalg.eigvalsh(x).min() for x in [P,R,V]])
assert np.max(np.abs(check-V).to_numpy())<.009
D='NEOAC'
gsets={
 'B10':dict(N=[2,8],E=[2,8],O=[4,9],A=[1,5],C=[1,5]),
 'B15':dict(N=[2,4,8],E=[1,2,8],O=[1,4,6],A=[4,7,8],C=[1,5,7]),
 'B44':dict(N=range(1,9),E=range(1,9),O=range(1,11),A=range(1,10),C=range(1,10))}
sets={}
for g,items_ in gsets.items():
 sets[g]={d:[f'{d}{i}' for i in items_[d]] for d in D}
sets['M40']={d:[f'MM_{d}{i}' for i in range(1,9)] for d in D}
sets['A84']={d:sets['B44'][d]+sets['M40'][d] for d in D}
cats={
 'common':list(D),
 'eval':[f for f in factors if f.endswith('_EVAL')],
 'rater_domain':[f for f in factors if re.fullmatch(r'[SP]_[NEOAC]',f)],
 'facet':[f for f in factors if re.fullmatch(r'[SP]_[NEOAC]+_F\d+',f)],
 'item':[f for f in factors if f.startswith('I_')],
 'rset':[f for f in factors if f.endswith('_RSET')]}
assert sorted(f for l in cats.values() for f in l)==sorted(factors)
# Verify orthogonality between the different categories, which is needed for
# an additive decomposition; cross-rater covariance exists within facets.
for a,b in itertools.combinations(cats,2):
 assert not np.any(P.loc[cats[a],cats[b]].values)
def component(w,category):
 k=cats[category]; x=w[k].values
 return x @ P.loc[k,k].values @ x.T
rows=[]; agreements=[]; rawcorrs=[]
derived=s.split('New/Additional Parameters',1)[1].split('QUALITY OF NUMERICAL RESULTS')[0]
cis=s.split('CONFIDENCE INTERVALS OF MODEL RESULTS')[1].split('New/Additional Parameters')[1].split('CONFIDENCE INTERVALS OF STANDARDIZED MODEL RESULTS')[0]
corr={x[0]:list(map(float,x[1:])) for l in derived.splitlines() if (x:=l.split()) and re.fullmatch(r'R(?:B10|B15|B44|M40|A84)[SPL][NEOAC]{2}',x[0])}
ci={x[0]:list(map(float,x[1:])) for l in cis.splitlines() if (x:=l.split()) and x[0] in corr}
corrrows=[]
for g,sets_ in sets.items():
 for r in 'SP':
  for d in D:
   ix=[r+'_'+i for i in sets_[d]]
   w=L.loc[ix].sum(axis=0)
   var=check.loc[ix,ix].values.sum()
   true=w[d]**2*P.loc[d,d]
   v={key:component(w,key) for key in cats}
   z={'instrument':g,'rater':r,'domain':d,'items':len(ix),'score_variance':var,'intended':100*true/var,'other_domains':100*(v['common']-true)/var}
   for k in ['eval','rater_domain','facet','item','rset']: z[k]=100*v[k]/var
   z['residual']=100*R.loc[ix,ix].values.sum()/var
   z['sum_pct']=sum(z[k] for k in ['intended','other_domains','eval','rater_domain','facet','item','rset','residual'])
   z['all_common']=z['intended']+z['other_domains']
   # Observed alpha and model implied alpha, just for descriptive comparison.
   n=len(ix)
   for nm,mat in [('alpha_observed',obs),('alpha_model',V)]:
    M=mat.loc[ix,ix].values
    z[nm]=n/(n-1)*(1-np.trace(M)/M.sum())
   rows.append(z)
  for a,b in itertools.combinations(D,2):
   x=[r+'_'+i for i in sets_[a]]; y=[r+'_'+i for i in sets_[b]]
   def scale_corr(mat): return mat.loc[x,y].values.sum()/np.sqrt(mat.loc[x,x].values.sum()*mat.loc[y,y].values.sum())
   key='R'+g+r+a+b
   rawcorrs.append(dict(instrument=g,rater=r,pair=a+b,observed_sumscore_r=scale_corr(obs),model_sumscore_r=scale_corr(V),common_component_r=corr[key][0]))
 for d in D:
  ix=['S_'+i for i in sets_[d]]; iy=['P_'+i for i in sets_[d]]
  ws=L.loc[ix].sum(axis=0); wp=L.loc[iy].sum(axis=0)
  std=np.sqrt(check.loc[ix,ix].values.sum()*check.loc[iy,iy].values.sum())
  agree={'instrument':g,'domain':d,'observed_r':obs.loc[ix,iy].values.sum()/np.sqrt(obs.loc[ix,ix].values.sum()*obs.loc[iy,iy].values.sum()),'model_r':V.loc[ix,iy].values.sum()/np.sqrt(V.loc[ix,ix].values.sum()*V.loc[iy,iy].values.sum()),'intended':ws[d]*wp[d]*P.loc[d,d]/std}
  for ct in cats:
   fs=cats[ct]; agree[ct]=ws[fs].values@P.loc[fs,fs].values@wp[fs].values/std
  agree['residual']=R.loc[ix,iy].values.sum()/std
  agreements.append(agree)
 for r in 'SPL':
  for a,b in itertools.combinations(D,2):
   key='R'+g+r+a+b
   row=dict(instrument=g,rater=r,pair=a+b,r=corr[key][0],se=corr[key][1],p_printed=corr[key][3],lower95=ci[key][1],upper95=ci[key][5])
   corrrows.append(row)
   # Numerical confirmation: perform same math from raw loadings + latent matrix
   # instead of MODEL CONSTRAINT values.
   rr='SP' if r=='L' else r
   x=L.loc[[rr1+'_'+i for rr1 in rr for i in sets_[a]],list(D)].sum(axis=0)
   y=L.loc[[rr1+'_'+i for rr1 in rr for i in sets_[b]],list(D)].sum(axis=0)
   ph=P.loc[list(D),list(D)].values
   val=x@ph@y / np.sqrt((x@ph@x)*(y@ph@y))
   assert abs(val-row['r'])<.003,(key,val,row)
df=pd.DataFrame(rows)
ag=pd.DataFrame(agreements)
rc=pd.DataFrame(rawcorrs)
cr=pd.DataFrame(corrrows)
assert (df.sum_pct-100).abs().max()<.00001
print('\nVALIDITY');print(df.pivot(index=['instrument','rater'],columns='domain',values='intended').round(1).to_string())
print('\nMEANS');print(df.groupby(['instrument','rater'])[['intended','other_domains','eval','rater_domain','facet','item','rset','residual','all_common','alpha_observed']].mean().round(2).to_string())
print('\nFULL BFI');print(df.query("instrument=='B44'")[['rater','domain','intended','other_domains','eval','rater_domain','facet','item','rset','residual','alpha_observed']].round(1).to_string(index=False))
print('\nAGREEMENT');print(ag.groupby('instrument').mean(numeric_only=True).round(3).to_string())
print('\nAGREEMENT BY BFI DOMAIN');print(ag.query('instrument=="B44"').round(3).to_string(index=False))
print('\nObserved and implied sum score metatrait correlations');print(rc.query('pair in ["EO","NA","NC","AC"]').round(3).to_string(index=False))
out=args.output_dir
out.mkdir(parents=True, exist_ok=True)
df.to_csv(out/'variance_decomposition.csv',index=False,float_format='%.5f')
cr.merge(rc,on=['instrument','rater','pair'],how='left').to_csv(out/'metatrait_correlations.csv',index=False,float_format='%.5f')
ag.to_csv(out/'self_peer_agreement.csv',index=False,float_format='%.5f')

cd=[]
for g in sets:
 for r in 'SP':
  for a,b in itertools.combinations(D,2):
   ix=[r+'_'+i for i in sets[g][a]]; iy=[r+'_'+i for i in sets[g][b]]
   w1=L.loc[ix].sum(axis=0); w2=L.loc[iy].sum(axis=0)
   den=np.sqrt(check.loc[ix,ix].values.sum()*check.loc[iy,iy].values.sum())
   row=dict(instrument=g,rater=r,pair=a+b)
   for k,fs in cats.items(): row[k]=w1[fs].values@P.loc[fs,fs].values@w2[fs].values/den
   row['residual']=R.loc[ix,iy].values.sum()/den
   row['total']=sum(row[k] for k in list(cats)+['residual'])
   cd.append(row)
cov=pd.DataFrame(cd)
cov.to_csv(out / 'correlation_decomposition.csv',index=False,float_format='%.5f')

rr=[]
for g,ss in sets.items():
 for r in 'SP':
  for d in D:
   ix=[r+'_'+i for i in ss[d]]
   w=L.loc[ix].sum(axis=0); v=check.loc[ix,ix].values.sum()
   tr=w[d]**2*P.loc[d,d]/v*100
   m=r+'_'+d; unique=w[m]**2*P.loc[m,m]/v*100
   rr.append(dict(instrument=g,rater=r,domain=d,intended=tr,matching=unique,apparent=tr+unique))
pd.DataFrame(rr).to_csv(out / 'matching_domain.csv', index=False, float_format='%.5f')

print("\nSaved all five CSV files to", out.resolve())
