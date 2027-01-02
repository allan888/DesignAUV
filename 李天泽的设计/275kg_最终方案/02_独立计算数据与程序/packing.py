import math,numpy as np
from functools import lru_cache
import recalculate as r
# optimize hole pattern phase; exact distance to insulated 25x30 mm conduit, preserve 4 mm clearance to cells.
@lru_cache(None)
def pattern(ri,offset):
 pitch=r.BAT["pitch_mm"]
 ps=[]
 for j in range(-14,15):
  z=j*pitch*math.sqrt(3)/2+offset
  for i in range(-14,15):
   y=(i+(j%2)*.5)*pitch
   if math.hypot(y,z)>ri-r.BAT["cell_diameter_mm"]/2-8:continue
   if min(math.hypot(max(abs(y-a)-12.5,0),max(abs(z)-15,0)) for a in [-90,90])<r.BAT["cell_diameter_mm"]/2+4:continue
   ps.append((y,z))
 return tuple(ps)
@lru_cache(None)
def points(ri,n):
 best=None
 for off in np.arange(0,16.72,1):
  ps=pattern(ri,float(off));p=[(y,z) for y,z in ps if y>1e-5];z=[(y,z) for y,z in ps if abs(y)<1e-5];p.sort(key=lambda q:-q[1]);z.sort(key=lambda q:-q[1])
  for c in range(n%2,min(n,len(z))+1,2):
   k=(n-c)//2
   if k>len(p):continue
   a=[pt for y,v in p[:k] for pt in [(y,v),(-y,v)]]+z[:c]
   score=sum(v for y,v in a)
   if best is None or score>best[0]:best=(score,a)
 return None if best is None else best[1]
@lru_cache(None)
def capacity(ri,step):
 n=max(len(pattern(ri,float(off))) for off in np.arange(0,16.72,1))
 return n//step*step
