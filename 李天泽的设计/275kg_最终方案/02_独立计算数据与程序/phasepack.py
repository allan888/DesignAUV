import math
import numpy as np
from functools import lru_cache
import recalculate as r
from packing import capacity,pattern
# Precompute radius thresholds independent of bore; capacity matches exact layout patterns.
_rad=[np.sort(np.hypot(*np.array(pattern(1000.,float(o))).T)) for o in np.arange(0,16.72,1)]
def fastcap(ri,step):return max(np.searchsorted(x,ri-17.15,side="right") for x in _rad)//step*step
# Through-flange rack, no internal lip in pressure profile; pack remains separate from central electronics.
@lru_cache(None)
def phasegrid(ro,t,th,step):
 out=[]
 for phase in np.arange(0,r.BAT["axial_pitch_mm"],1.6):
  a=np.arange(-ro+(r.BAT["cell_length_mm"]/2)+phase,700,r.BAT["axial_pitch_mm"])
  rr=[min(r.prof(float(v),ro,t,th,1000,20,10,3)[0] for v in [s-(r.BAT["cell_length_mm"]/2),s+(r.BAT["cell_length_mm"]/2)]) for s in a]
  cap=np.array([fastcap(float(v),step) if v>26 else 0 for v in rr]);valid=cap>0
  a=a[valid];cap=cap[valid];rs=np.array(rr)[valid];cum=np.cumsum(cap)
  out.append((a,cap,rs,cum))
 return out
@lru_cache(None)
def sideopts(ro,t,th,n,step):
 q=[]
 for a,cap,rs,cum in phasegrid(ro,t,th,step):
  i=np.searchsorted(cum,n)
  if i>=len(a):continue
  ns=list(cap[:i])+[n-(cum[i-1] if i else 0)]
  q.append((float(a[i]+(r.BAT["cell_length_mm"]/2)),list(map(int,ns)),list(map(float,a[:i+1])),list(map(float,rs[:i+1]))))
 return min(q,key=lambda x:x[0])
@lru_cache(None)
def packphase(ro,t,th,cp,pp,st):
 cf,C,F,RF=sideopts(ro,t,th,r.BAT["control_series"]*cp,r.BAT["control_series"]);cr,Q,A,RQ=sideopts(ro,t,th,st*pp,pp)
 main=(cf+16,cf+416);lv=(main[0]+180,main[0]+380);hv=lv
 L=float(math.ceil(cf+cr+432));A=[L-v for v in A[::-1]];Q=Q[::-1];RQ=RQ[::-1]
 return C,Q,F,A,lv,main,hv,L,RF+RQ
