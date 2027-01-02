import recalculate as r, numpy as np, math, json
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.integrate import quad

def shape(ln,lt):
 r.Ln=ln;r.Lt=lt
 x,y=np.loadtxt(r.P/'tail_input.csv',delimiter=',',skiprows=1,unpack=True)
 xx=x*lt/.44;yy=y*.5/.26;yy[0]=.06;r.tail=PchipInterpolator(xx,yy)
 r.Vn=2/3*math.pi*r.R*r.R*ln;r.Vt=quad(lambda z:math.pi*r.tail(z)**2,0,lt)[0];r.tailX=quad(lambda z:z*math.pi*r.tail(z)**2,0,lt)[0]/r.Vt
 r.Sends=r.nose(ln,r.R)+r.surf(r.tail,lt)
 root=np.linspace(.105,.315,101)
 if lt<=.315 or max(r.tail(root))>=.245:return False
 r.poly=np.array(list(zip(root,r.tail(root)))+[(.268,.245),(.118,.245)])
 r.Af,r.xf,r.rf=r.area_centroid(r.poly);r.span=.245-min(r.tail(root));r.AR=r.span**2/r.Af;r.lift=2*math.pi*r.AR/(2+math.sqrt(4+r.AR**2));r.finV=4*r.Af*r.ch*.12*.65;r.finm=2700*r.finV
 r.minca.cache_clear()
 return True
