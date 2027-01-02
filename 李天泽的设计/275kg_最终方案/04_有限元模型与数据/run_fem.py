from pathlib import Path
import json, math, numpy as np
from scipy.integrate import quad
P=Path(__file__).resolve().parent
a=json.loads((P/'design_selected.json').read_text())['pressure']
src=(P/'axisym_fem.py').read_text()
src=src.replace('Lc=875.;TRANS=20.;TC=20.;TH=12.',f"Lc={a['L']};TRANS=85.;TC={a['t']-.5};TH={a['th']-.5};RO={a['ro']};BW={a['b']};RH={a['h']-.5};NR={a['nr']};FL=30.")
i=src.index('def profiles');j=src.index('def solve',i)
src=src[:i]+'''def profiles(s,kind):
 d=max(0,-s,s-Lc);ro=RO if d==0 else math.sqrt(max(0,RO**2-d*d))
 if d==0:ri=RO-TC
 else:
  rs=math.sqrt(max(0,(RO-(11.5 if s<0 else TH))**2-d*d))
  u=min(1,max(0,(d-12)/TRANS));u=u*u*(3-2*u);ri=(RO-TC)*(1-u)+rs*u
 e=abs(s-Lc)
 if e<30:
  u=min(1,max(0,(e-22)/8));u=u*u*(3-2*u);ro=ro+(RO+12-ro)*(1-u)
 if 0<=s<=Lc:
  for c in np.arange(1,NR+1)*Lc/(NR+1):
   e=abs(s-c);u=min(1,max(0,(e-BW/2+4)/4));u=u*u*(3-2*u);ro=max(ro,RO+RH*(1-u))
 return ri,ro
''' +src[j:]
src=src.replace('start,end=-215.,Lc+215;','start,end=-RO,Lc+RO;')
i=src.index("  ss+=[-(215-TH)");j=src.index(' ss=np.unique',i)
src=src[:i]+'''  ss +=[-(RO-11.5),-12-TRANS,-30,-22,-12,0,22,30,Lc-30,Lc-22,Lc,Lc+12,Lc+12+TRANS,Lc+RO-TH]
  for c in np.arange(1,NR+1)*Lc/(NR+1):ss += [c-BW/2,c-BW/2+4,c,c+BW/2-4,c+BW/2]
'''+src[j:]
src=src.replace("P/f'inspect/fem_{kind}_T{TRANS}_t{TC}_{dx}_{nr}.npz'","P/f'fem_{dx}_{nr}.npz'").replace("P=Path('/workspace/scratch/e2ccefdf136e')","P=Path(__file__).resolve().parent")
ns={'__name__':'reopt','__file__':str(P/'run_fem.py')};exec(src,ns)
out=[]
for dx,nr in [(1.,8),(.5,10)]:
 r=ns['solve']('hull',dx,nr);out.append(r);print(r,flush=True)
(P/'fem_summary.json').write_text(json.dumps(out,indent=2))
