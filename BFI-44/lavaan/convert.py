from pathlib import Path
import re,itertools,json
import numpy as np,pandas as pd
import argparse
parser=argparse.ArgumentParser(description="Translate the final ESCS Mplus model and verify TECH1 parameter constraints.")
parser.add_argument("input",type=Path)
parser.add_argument("output",type=Path)
parser.add_argument("--directory",type=Path,default=Path(__file__).resolve().parent)
args=parser.parse_args()
inp=args.input
rawout=args.output
out=args.directory
out.mkdir(parents=True,exist_ok=True)
s=rawout.read_text()
text=re.sub(r'!.*','',inp.read_text()).lower()
fields=lambda pat:re.search(pat,text,re.S).group(1).split()
obsnames=fields(r'names are\s+(.*?);')
use=fields(r'usevariables are\s+(.*?);')
reverse=re.findall(r'\b(\w+)\s*=\s*6\s*-\s*\1\s*;',text)
assert len(obsnames)==178 and len(use)==168
assert len(reverse)==64,len(reverse)
def sections(header, text):
 lines=text.splitlines()
 for i,line in enumerate(lines):
  if line.strip()==header:
   cols=lines[i+1].lower().split()
   assert lines[i+2].strip().startswith('_')
   yield cols, [r.lower().split() for r in itertools.takewhile(lambda l:l.strip()!='',lines[i+3:])]
def matrix(header, text, symmetric=False):
 m={};rows=[];columns=[]
 for cols,body in sections(header,text):
  columns.extend(cols)
  for r in body:
   if r[0] not in rows:rows.append(r[0])
   for c,v in zip(cols,r[1:]):
    m[r[0],c]=float(v)
    if symmetric:m[c,r[0]]=float(v)
 return pd.DataFrame([[m.get((r,c),np.nan) for c in columns] for r in rows],index=rows,columns=columns)
tech=s.split('TECHNICAL 1 OUTPUT')[1].split('PARAMETER SPECIFICATION FOR THE ADDITIONAL PARAMETERS')[0]
T=matrix('LAMBDA',tech)
P=matrix('PSI',tech,True)
R=matrix('THETA',tech,True)
assert list(T.index)==use
factors=T.columns.tolist()
assert len(factors)==102
# Parse syntax: each Mplus statement has a variable/list followed by a fixed
# value @x or free starting value *x, and optional (label). Last declaration wins.
spec={}
def expand(v1,v2):
 i,j=use.index(v1),use.index(v2); assert i<=j
 return use[i:j+1]
def setpar(k,mode,val,label):
 spec[k]=(mode,val,label)
tokpat=re.compile(r'\s*(\w+)(?:\s*-\s*(\w+))?(?:\s*([@*])\s*([+-]?\s*(?:\d+(?:\.\d*)?|\.\d+))?)?(?:\s*\(\s*(\w+)\s*\))?')
for cmd in text.split('model:')[1].split('model constraint:')[0].split(';'):
 cmd=' '.join(cmd.split())
 if not cmd:continue
 if ' by ' in cmd or ' with ' in cmd:
  lhs,op,rhs=re.split(r'\s+(by|with)\s+',cmd,maxsplit=1)
  pos=0
  while pos<len(rhs):
   m=tokpat.match(rhs,pos)
   assert m,(cmd,rhs[pos:])
   v1,v2,mode,val,label=m.groups();pos=m.end()
   for v in expand(v1,v2) if v2 else [v1]:
    if op=='by':
     assert lhs in factors and v in use
     setpar((lhs,'=~',v),mode or '*',float(val.replace(" ","")) if val else None,label)
    else:
     # canonicalize undirected covariances.
     a,b=sorted((lhs,v))
     assert (a in factors and b in factors) or (a in use and b in use)
     setpar((a,'~~',b),mode or '*',float(val.replace(" ","")) if val else None,label)
 else:
  m=re.fullmatch(r'(\w+)\s*\(\s*(\w+)\s*\)',cmd)
  assert m,cmd
  lhs,label=m.groups();setpar((lhs,'~~',lhs),'*',None,label)
# Defaults: all variances and observed intercepts are free; latent means fixed at 0.
for v in factors+use:
 spec.setdefault((v,'~~',v),('*',None,None))
for v in use:spec[v,'~1','']=('*',None,None)
# Mplus parameter estimates as printed.
model=s.split('\nMODEL RESULTS\n')[1].split('\nNew/Additional Parameters\n')[0]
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
  a=block.lower();b=t[0].lower()
  if op=='BY':k=(a,'=~',b)
  elif op=='WITH':k=(*[sorted((a,b))[0],'~~',sorted((a,b))[1]],)
  elif op in ('Variances','Residual'):k=(b,'~~',b)
  elif op=='Intercepts':k=(b,'~1','')
  else:raise ValueError((op,t))
  est[k]=vals
assert len(est)==len(spec),(len(est),len(spec),set(est)-set(spec),set(spec)-set(est))
# Compare every explicit parameter and every free-parameter equality grouping with TECH1.
pnums={}
for cols,body in sections('NU',tech):
 for v,i in zip(cols,body[0]):pnums[v,'~1','']=int(i)
for v in use:
 for f in factors:
  n=int(T.loc[v,f])
  if n:pnums[f,'=~',v]=n
for mat in [P,R]:
 for a,b in itertools.combinations_with_replacement(mat.index,2):
  n=int(mat.loc[a,b])
  if n:
   a,b=sorted((a,b));pnums[a,'~~',b]=n
free={k for k,v in spec.items() if v[0]=='*'}
assert free==set(pnums),(free-set(pnums),set(pnums)-free)
group={}
for k,n in pnums.items():
 label=spec[k][2] or str(k)
 group.setdefault(n,set()).add(label)
assert all(len(x)==1 for x in group.values()),{n:x for n,x in group.items() if len(x)!=1}
assert len({next(iter(x)) for x in group.values()})==len(group)==745
for k,(mode,val,label) in spec.items():
 if mode=='@': assert abs(est[k][0]-val)<1e-9,(k,est[k],val)
print('Validated',len(spec),'explicit parameters; ',len(free),'free entries, ',len(group),'unique free parameters.')
records=[]
for k,(mode,val,label) in spec.items():
 n=pnums.get(k,0)
 records.append(dict(lhs=k[0],op=k[1],rhs=k[2],fixed=mode=='@',fixed_value=val if mode=='@' else None,label=label or '',mplus_id=n,estimate=est[k][0],se=est[k][1],original_start=val if mode=='*' else None))
df=pd.DataFrame(records);df.to_csv(out/'mplus_parameter_reference.csv',index=False)
# Group latent measurement statements in input order, and explicitly specify all free variances, covariances and means.
lines=['# ESCS BFI + Mini-Markers MTMM — translated from the final Mplus model','',
       '# Loadings: every equality label from Mplus is retained.','']
def term(r,indicator=True):
 if r.fixed:return f'{r.fixed_value:g}*'+r.rhs
 pre=r.label+'*' if r.label else 'NA*'
 return pre+r.rhs
for f in factors:
 sub=df[(df.lhs==f)&(df.op=='=~')]
 lines.append(f+' =~ '+' + '.join(term(r) for r in sub.itertuples()))
lines+=['','# Explicit variance and covariance parameters; all unspecified covariances are zero.']
for r in df[df.op=='~~'].itertuples():
 lines.append(f'{r.lhs} ~~ {term(r)}')
lines+=['','# Observed intercepts are freely estimated; latent means are fixed at zero.']
for r in df[df.op=='~1'].itertuples():lines.append(f'{r.lhs} ~ 1')
for f in factors:lines.append(f'{f} ~ 0*1')
lines+=['','# MODEL CONSTRAINT quantities: identical expressions; := defines a derived parameter.']
constraints=text.split('model constraint:')[1].split('output:')[0]
for stmt in constraints.split(';'):
 stmt=' '.join(stmt.split())
 if not stmt or stmt.startswith('new('):continue
 assert '=' in stmt,stmt
 lines.append(stmt.replace('=',':=',1))
(out/'BFI_MTMM.lavaan').write_text('\n'.join(lines)+'\n')
# Sample moments before any MODEL FIT section; these are printed (rounded).
sample=s.split('MODEL FIT INFORMATION')[0]
S=matrix('Covariances',sample,True)
mu={}
for cols,body in sections('Means',sample):
 for v,x in zip(cols,body[0]):mu[v]=float(x)
assert S.shape==(168,168) and set(mu)==set(use)
S.loc[use,use].to_csv(out/'mplus_sample_covariance.csv')
pd.DataFrame({'variable':use,'mean':[mu[v] for v in use]}).to_csv(out/'mplus_sample_means.csv',index=False)
(out/'data_columns.txt').write_text('\n'.join(obsnames)+'\n')
(out/'analysis_columns.txt').write_text('\n'.join(use)+'\n')
(out/'reverse_key.txt').write_text('\n'.join(reverse)+'\n')
print('Done',len(lines), 'lavaan syntax lines')

# Reconstruct each derived quantity and export the Mplus printed reference.
import math
vals={r.label:float(r.estimate) for r in df.itertuples() if r.label}
derived={}
for line in s.split('New/Additional Parameters',1)[1].split('QUALITY OF NUMERICAL RESULTS')[0].splitlines():
 t=line.split()
 if len(t)==5 and re.fullmatch(r'[A-Z][A-Z0-9_]*',t[0]):
  try: derived[t[0].lower()]=list(map(float,t[1:]))
  except ValueError: pass
rows=[]
for line in lines:
 if ':=' in line and not line.startswith('#'):
  key,expr=(x.strip() for x in line.split(':='))
  vals[key]=eval(expr,{'__builtins__':{},'sqrt':math.sqrt},vals)
  rows.append(dict(label=key,estimate=derived[key][0],se=derived[key][1],
                   reconstructed=vals[key],diff=vals[key]-derived[key][0]))
pd.DataFrame(rows).to_csv(out/'mplus_derived_reference.csv',index=False)
