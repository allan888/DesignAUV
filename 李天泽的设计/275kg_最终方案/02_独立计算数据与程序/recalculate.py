"""Course concept design search; no claim of fabrication approval. SI except shell dimensions mm."""
import math,json,csv
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import quad
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
CFG=json.loads((P/'design_inputs.json').read_text())
ENV=CFG['environment']; BAT=CFG['battery']; MOD=CFG['model']; HULL=CFG['hull']; SHELL=CFG['shell']; LAYOUT=CFG['layout']
Sdrive=BAT['drive_series']
rho0=ENV["surface_density"];K=ENV["bulk_modulus_Pa"];G=ENV["gravity"];H=ENV["depth_m"];pw=-K*math.log(1-rho0*G*H/K);rho=rho0*math.exp(pw/K);p=ENV["pressure_factor"]*pw/1e6
R=HULL["diameter_m"]/2;Ln=HULL["nose_length_m"];Lt=HULL["tail_length_m"];foam=CFG["foam"]["density_kg_m3"];eps=CFG["foam"]["compression_fraction"];E=CFG["material"]["E_MPa"]*1e6;nu=CFG["material"]["poisson"];kv=1852/3600
x,y=np.loadtxt(P/'tail_input.csv',delimiter=',',skiprows=1,unpack=True);tm=PchipInterpolator(x,y);xx=x*Lt/.44;yy=y*2*R/.26;yy[0]=HULL["tail_tip_radius_m"];tail=PchipInterpolator(xx,yy)
Vn=2/3*math.pi*R**2*Ln;Vt=quad(lambda z:math.pi*tail(z)**2,0,Lt)[0];tailX=quad(lambda z:z*math.pi*tail(z)**2,0,Lt)[0]/Vt
def nose(a,b):
 e=math.sqrt(1-(b/a)**2);return math.pi*b*b*(1+a/b/e*math.asin(e))
def surf(t,L):return quad(lambda z:2*math.pi*t(z)*math.sqrt(1+t.derivative()(z)**2),0,L,points=t.x)[0]
Sm=nose(.21,.13)+2*math.pi*.13*1.69+surf(tm,.44);Sends=nose(Ln,R)+surf(tail,Lt)
ks=np.array(MOD["mother_speed_kn"]);rr=np.array(MOD["mother_drag_N"]);cf=lambda k,L:.075/(np.log10(k*kv*L/ENV["viscosity_m2_s"])-2)**2
cr=PchipInterpolator(ks,rr/(.5*rho0*(ks*kv)**2*Sm)-cf(ks,2.34))
# Fixed tail-fin contour. x = distance forward of tail plane, r from axis; follow actual local hull.
# Root .105-.315, tip .118-.268, joins at same chord ends.
root_x=np.linspace(.105,.315,101);root_r=tail(root_x)
poly=np.array(list(zip(root_x,root_r))+[(.268,.245),(.118,.245)])
def area_centroid(poly):
 x=poly[:,0];y=poly[:,1];c=x*np.roll(y,-1)-np.roll(x,-1)*y;A=c.sum()/2
 return abs(A),((x+np.roll(x,-1))*c).sum()/(6*A),((y+np.roll(y,-1))*c).sum()/(6*A)
Af,xf,rf=area_centroid(poly);ch=.18;span=.245-min(root_r);AR=span**2/Af;lift=2*math.pi*AR/(2+math.sqrt(4+AR**2));eos=.75; finV=4*Af*ch*.12*.65;finm=2700*finV
# Fairing root collar (4 streamlined pieces), sonar faces flush, DVL cavity flush; 2 small external screw/connector covers.
# q=.5 rho V^2. PPT uses plan area for fin, wet area for larger streamlined, frontal area for bluff.
def perf(k,L,bg,m,cp,pp,drag=1,pc=LAYOUT["control_power_W"],ef=BAT["efficiency"],headcurrent=0):
 k=np.asarray(k);v=k*kv;q=.5*rho*v*v
 hull=q*(Sends+math.pi*2*R*(L-Ln-Lt))*(cf(k,L)+cr(k*np.sqrt(2.34/L)))
 Cff=.08/(np.log10(v*ch/ENV["viscosity_m2_s"])-2)**2;Cfin=(2+8*.12+120*.12**4.5)*Cff
 fin=4*q*Af*Cfin
 Cfr=.08/(np.log10(v*.16/ENV["viscosity_m2_s"])-2)**2
 collar=4*q*.006*(2+8*.15+120*.15**4.5)*Cfr
 # small streamlining around flush-mounted side transducers and DVL aperture; explicitly reserved areas
 Cfs=.08/(np.log10(v*.5/ENV["viscosity_m2_s"])-2)**2
 sail=q*.10*(Cfs+0.001+10*.15**1.75*Cfs)
 bluff=q*.0012*1.05
 base=(hull+fin+collar+sail+bluff)*drag
 # conservative torque estimate from catalogue 3-kn RPM curve read approximate; low speed unverified.
 # iterate required roll lift/induced drag, with delta capped at 15 deg and residual static heel reported.
 r=base.copy() if hasattr(base,'copy') else base
 for _ in range(10):
  kg=r/G;pin=np.polynomial.polynomial.polyval(kg,MOD["prop_power_coefficients"])
  rpm=MOD["rpm_multiplier"]*np.interp(kg,MOD["prop_rpm_thrust_kg"],MOD["prop_rpm"])
  torque=pin/(rpm*2*math.pi/60)
  cl=np.minimum(torque/(2*q*Af*rf),lift*math.radians(MOD["max_roll_delta_deg"]))
  froll=2*q*Af*cl**2/(math.pi*eos*AR)
  res=np.maximum(0,torque-2*q*Af*rf*cl)
  heel=np.degrees(np.arcsin(np.minimum(1,res/(m*G*bg))))
  r=base+froll*drag
 pin=np.polynomial.polynomial.polyval(r/G,MOD["prop_power_coefficients"])
 tc=BAT["control_series"]*cp*BAT["cell_energy_Wh"]*ef/pc;tp=Sdrive*pp*BAT["cell_energy_Wh"]*ef/pin;ran=np.minimum(tc,tp)*(k-headcurrent)*1.852
 return dict(kn=k,hull_N=hull,fin_N=fin,root_fairing_N=collar,streamlined_N=sail,bluff_N=bluff,roll_N=froll,total_N=r,power_W=pin,torque_Nm=torque,delta_deg=np.degrees(cl/lift),residual_heel_deg=heel,Tc_h=tc,Tp_h=tp,range_km=ran)
def best(L,bg,m,cp,pp,**kw):
 k=np.linspace(2,3,1001);a=perf(k,L,bg,m,cp,pp,**kw);i=int(np.argmax(a['range_km']));return {key:float(np.broadcast_to(v,k.shape)[i]) for key,v in a.items()}

def prof(s,ro,t,th,L,b,h,nr,front_th=None,flange_front=False):
 # Nominal profile; front flange excluded in the selected design.
 if s<0 and front_th is not None: th=front_th
 D=max(0,-s,s-L);ro1=ro if D==0 else math.sqrt(max(0,ro*ro-D*D));ri=ro-t
 if D:
  u=min(1,max(0,(D-SHELL["flange_extension_mm"])/SHELL["transition_mm"]));u=u*u*(3-2*u);ri=ri*(1-u)+math.sqrt(max(0,(ro-th)**2-D*D))*u
 e=min(abs(s),abs(s-L)) if flange_front else abs(s-L)
 if e<30:
  u=min(1,max(0,(e-22)/8));u=u*u*(3-2*u);ro1=ro1+(ro+SHELL["flange_extension_mm"]-ro1)*(1-u)
 if 0<=s<=L:
  for i in range(1,nr+1):
   e=abs(s-i*L/(nr+1));u=min(1,max(0,(e-b/2+4)/4));u=u*u*(3-2*u);ro1=max(ro1,ro+h*(1-u))
 return ri,ro1

@lru_cache(None)
def minca(ro):
 # geometric hemisphere inserted into nose (3 mm nominal radial clearance)
 ss=np.linspace(-ro,0,301)
 rs=np.sqrt(np.maximum(0,ro**2-ss**2))
 for ca in np.arange(.25,.55,.001):
  x=ca+ss/1000
  if min(x)<0:continue
  rr=np.where(x<Ln,R*np.sqrt(np.clip(1-(1-x/Ln)**2,0,1)),R)
  if np.all(rr-rs/1000>=.003):return float(ca)
 return .55

def geometry(a,pk,cp,pp,keel,extra=0,full=False):
 C,Q,fr,ar,lv,main,hv,Lc,radii=pk;ro=a['ro']/1000;lc=Lc/1000
 cells=(BAT["control_series"]*cp+Sdrive*pp)*BAT["cell_mass_kg"];tray=2+cells*.045
 # retained three servos; compact heat spreaders, 2 kg adjustable lead, no extra large wet bay.
 fixed=a['mass']+cells+tray+15+5+2.5+4+2.6+2.6+2.8+8+7.5+.9+4.5+3.2+2+.3+finm+2+keel+2.5+1.5+.8+.8
 # transducers outside body in slim fairings; exclude their volume from interior displaced blocks.
 vd=a['volume']+math.pi*.055**2*.134+math.pi*.056**2*.17+3*math.pi*.035**2*.151+4/2700+.9/2700+3.2/2700+.3/2700+.001+(2+keel)/11340+2.5/2700+.8/2700
 vw=.008;vext=finV+.0006+.001+2*.5*.046*.032+.0008
 m0=fixed
 vb=(m0-foam*(vd+vw)-rho*(vext-vw+eps*(vd+vw)-a['shrink']))/(rho*(1-eps)-foam)
 vw+=extra*math.pi*R**2;vb+=extra*math.pi*R**2
 lm=(vb-Vn-Vt)/(math.pi*R**2);bodyL=Ln+lm+Lt;be=bodyL-Lt
 low=max(minca(a['ro']),Ln);minbe=low+lc+ro+.215
 if be<minbe:
  addV=(minbe-be)*math.pi*R**2;vw+=addV;vb+=addV
  lm=(vb-Vn-Vt)/(math.pi*R**2);bodyL=Ln+lm+Lt;be=bodyL-Lt
 high=be-lc-ro-.190
 if high<low or vw>.09:return None
 vf=vb-vd-vw;mass=m0+foam*vf
 if vf<=0 or mass>350:return None
 if not full:return mass,bodyL,be,vf
 bodybar=(Vn*Ln*.625+math.pi*R**2*lm*(Ln+lm/2)+Vt*(bodyL-tailX))/vb
 ppdata=[]
 for kind,counts,positions in [('control',C,fr),('power',Q,ar)]:
  for n,s in zip(counts,positions):
   ri=radii[len(ppdata)];aux=main[0]<s<main[1];cell=disk_points(ri,n) if not aux else None
   if cell is None:return None
   ppdata.append(dict(kind=kind,n=n,srel=s/1000,points=cell,ri=ri,aux=bool(aux),z=sum(z for y,z in cell)/n/1000))
 def build(ca,leadfore,fw,zw):
  ce=ca+lc;center=ca+lc/2;wet=be-.105;wetrear=wet;sf=.10;sa=be-.025;frontwater=(Ln+ca)/2;rearwater=wet
  tw=min(.025,max(.005,(vw-fw-.002)*LAYOUT["tail_flood_fraction"])); rw=vw-fw-.002-tw; tailwater=bodyL-tailX
  rows=[];disp=[]
  def add(name,m,s,z=0,v=0):
   rows.append(dict(name=name,mass=m,s=s,z=z))
   if v:disp.append((v,s,z))
  for idx,q in enumerate(ppdata):
   add(q['kind']+str(idx+1),q['n']*BAT["cell_mass_kg"],ca+q['srel'],q['z'])
   add('tray'+str(idx+1),tray*q['n']/(BAT["control_series"]*cp+Sdrive*pp),ca+q['srel'],q['z'])
  add('pressure shell',a['mass'],ca+a['s_mass_m'],0);disp.append((a['volume'],ca+a['s_volume_m'],0))
  add('main control',15,ca+sum(main)/2000,STACKZ);add('INS',5,ca+(main[0]+87)/1000,STACKZ-.1835)
  add('LV converter/BMS',2.5,ca+sum(lv)/2000,STACKZ-.17);add('HV converter/BMS',4,ca+sum(hv)/2000,STACKZ-.17)
  add('DVL',2.6,wet,.13,math.pi*.056**2*.17);add('sonar electronics',2.6,wet,-.145,math.pi*.055**2*.134)
  sonar_s=min(max(Ln+.25,center),be-.25)
  add('sonar transducers',2.8,sonar_s,0);add('sonar fairings',.8,sonar_s,0)
  add('thruster',8,bodyL-.05,0,.001);add('internal frames',3.5,center,.10);add('light outer skin/frame',4.0,bodybar,0,4/2700);add('sensor supports',.9,wet,.08,.9/2700)
  add('three actuators',4.5,wetrear,-.01,3*math.pi*.035**2*.151)
  add('rudder linkage and roots',3.2,bodyL-.23,0,3.2/2700);add('cables',2,center,0);add('depth sensor',.3,wet,0,.3/2700)
  add('four fins',finm,bodyL-xf,0)
  add('fore trim',leadfore,sf,.11,leadfore/11340);add('aft trim',2-leadfore,sa,.15,(2-leadfore)/11340)
  add('keel ballast',keel,center,.22,keel/11340)
  add('variable buoyancy system',2.5,wet,.12,2.5/2700);add('thermal bridges',1.5,ca+sum(lv)/2000,STACKZ-.17);add('trim mounts',.8,(sf+sa)/2,.15,.8/2700)
  Fs=(vb*bodybar-sum(v*s for v,s,z in disp)-(fw*frontwater+rw*rearwater+tw*tailwater+.002*center))/vf
  Fz=(-sum(v*z for v,s,z in disp)-vw*zw)/vf
  add('foam',foam*vf,Fs,Fz)
  bu=[(Vn,Ln*.625,0),(math.pi*R**2*lm,Ln+lm/2,0),(Vt,bodyL-tailX,0),(finV,bodyL-xf,0),(.0006,bodyL+.09,0),(.001,wet,.12),(2*.5*.046*.032+.0008,sonar_s,0),(-fw,frontwater,zw),(-rw,rearwater,zw),(-tw,tailwater,zw),(-.002,center,zw),(-eps*vf,Fs,Fz),(-a['shrink'],center,0)]
  sg=sum(q['mass']*q['s'] for q in rows)/mass;zg=sum(q['mass']*q['z'] for q in rows)/mass;volume=sum(x[0] for x in bu);sb=sum(v*s for v,s,z in bu)/volume;zb=sum(v*z for v,s,z in bu)/volume
  assert abs(sum(q['mass'] for q in rows)-mass)<1e-6
  return dict(rows=rows,buoy=bu,sg=sg,zg=zg,sb=sb,zb=zb,bg=zg-zb,volume=volume,ca=ca,ce=ce,wet=wet,wetrear=wetrear,leadfore=leadfore,sonar_s=sonar_s,wet_z=zw,tail_flood_m3=tw,rear_flood_m3=rw)
 result=None
 for leadfore in np.linspace(.25,1.75,7):
  for fw in np.linspace(0,vw-.002,13):
   for zw in (.055,.065,.075):
    f=lambda ca:build(ca,leadfore,fw,zw)['sg']-build(ca,leadfore,fw,zw)['sb']
    if f(low)*f(high)>0:continue
    ca=brentq(f,low,high);r=build(ca,leadfore,fw,zw)
    # verify rear bay volume and front free-volume capacity by actual hull/pressure profiles.
    rear=math.pi*R**2*(be-(ca+lc+ro))
    if r["rear_flood_m3"]<0 or r["rear_flood_m3"]>rear-.012 or be-(ca+lc+ro)<.205:continue
    # calculate nose and front cap free volume, conservative allowance for brackets.
    ss=np.linspace(0,ca,301);rad=np.where(ss<Ln,R*np.sqrt(np.clip(1-(1-ss/Ln)**2,0,1)),R)
    cap=np.sqrt(np.maximum(0,ro**2-(ca-ss)**2))
    vfront=np.trapezoid(math.pi*np.maximum(0,rad*rad-cap*cap),ss)
    if fw>max(0,vfront-.003):continue
    if r['bg']<.010:continue
    if result is None or r['bg']>result['bg']:result={**r,'front_flood_m3':float(fw)}
 if result is None:return None
 result.update(mass=mass,L=bodyL,be=be,Ln=Ln,Lt=Lt,Lm=lm,vf=vf,vb=vb,keel=keel,vd=vd,vw=vw,pressure=a,cp=cp,pp=pp,groups=ppdata,lv=lv,main=main,ins=(main[0]+12,main[0]+162),hv=hv,pack=pk,trim_range_kgm=1.5*(be-.025-.10))
 return result
