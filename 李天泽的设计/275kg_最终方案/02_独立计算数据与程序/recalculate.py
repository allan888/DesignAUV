"""Course concept design search; no claim of fabrication approval. SI except shell dimensions mm."""
import math,json,csv
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import quad
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
Sdrive=64
rho0=1025.;K=2.25e9;G=9.81;H=1000.;pw=-K*math.log(1-rho0*G*H/K);rho=rho0*math.exp(pw/K);p=1.5*pw/1e6
R=.25;Ln=.21*.5/.26;Lt=.45;foam=390.;eps=.01;E=71e9;nu=.33;kv=1852/3600
x,y=np.loadtxt(P/'tail_input.csv',delimiter=',',skiprows=1,unpack=True);tm=PchipInterpolator(x,y);xx=x*Lt/.44;yy=y*.5/.26;yy[0]=.06;tail=PchipInterpolator(xx,yy)
Vn=2/3*math.pi*R**2*Ln;Vt=quad(lambda z:math.pi*tail(z)**2,0,Lt)[0];tailX=quad(lambda z:z*math.pi*tail(z)**2,0,Lt)[0]/Vt
def nose(a,b):
 e=math.sqrt(1-(b/a)**2);return math.pi*b*b*(1+a/b/e*math.asin(e))
def surf(t,L):return quad(lambda z:2*math.pi*t(z)*math.sqrt(1+t.derivative()(z)**2),0,L,points=t.x)[0]
Sm=nose(.21,.13)+2*math.pi*.13*1.69+surf(tm,.44);Sends=nose(Ln,R)+surf(tail,Lt)
ks=np.arange(1,5.1,.5);rr=np.array([3.72,8.13,14.2,21.89,31.21,42.12,54.64,68.74,84.42]);cf=lambda k,L:.075/(np.log10(k*kv*L/1.3e-6)-2)**2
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
def perf(k,L,bg,m,cp,pp,drag=1,pc=162,ef=.81,headcurrent=0):
 k=np.asarray(k);v=k*kv;q=.5*rho*v*v
 hull=q*(Sends+math.pi*.5*(L-Ln-Lt))*(cf(k,L)+cr(k*np.sqrt(2.34/L)))
 Cff=.08/(np.log10(v*ch/1.3e-6)-2)**2;Cfin=(2+8*.12+120*.12**4.5)*Cff
 fin=4*q*Af*Cfin
 Cfr=.08/(np.log10(v*.16/1.3e-6)-2)**2
 collar=4*q*.006*(2+8*.15+120*.15**4.5)*Cfr
 # small streamlining around flush-mounted side transducers and DVL aperture; explicitly reserved areas
 Cfs=.08/(np.log10(v*.5/1.3e-6)-2)**2
 sail=q*.10*(Cfs+0.001+10*.15**1.75*Cfs)
 bluff=q*.0012*1.05
 base=(hull+fin+collar+sail+bluff)*drag
 # conservative torque estimate from catalogue 3-kn RPM curve read approximate; low speed unverified.
 # iterate required roll lift/induced drag, with delta capped at 15 deg and residual static heel reported.
 r=base.copy() if hasattr(base,'copy') else base
 for _ in range(10):
  kg=r/G;pin=38*kg+.69*kg**2+8
  rpm=.75*np.interp(kg,[0,4,8,12,16,20,24,30,42],[570,820,1030,1180,1300,1420,1530,1730,1750])
  torque=pin/(rpm*2*math.pi/60)
  cl=np.minimum(torque/(2*q*Af*rf),lift*math.radians(15))
  froll=2*q*Af*cl**2/(math.pi*eos*AR)
  res=np.maximum(0,torque-2*q*Af*rf*cl)
  heel=np.degrees(np.arcsin(np.minimum(1,res/(m*G*bg))))
  r=base+froll*drag
 pin=38*r/G+.69*(r/G)**2+8
 tc=8*cp*8.14*ef/pc;tp=Sdrive*pp*8.14*ef/pin;ran=np.minimum(tc,tp)*(k-headcurrent)*1.852
 return dict(kn=k,hull_N=hull,fin_N=fin,root_fairing_N=collar,streamlined_N=sail,bluff_N=bluff,roll_N=froll,total_N=r,power_W=pin,torque_Nm=torque,delta_deg=np.degrees(cl/lift),residual_heel_deg=heel,Tc_h=tc,Tp_h=tp,range_km=ran)
def best(L,bg,m,cp,pp,**kw):
 k=np.linspace(2,3,1001);a=perf(k,L,bg,m,cp,pp,**kw);i=int(np.argmax(a['range_km']));return {key:float(np.broadcast_to(v,k.shape)[i]) for key,v in a.items()}
# compactly reproduce previous shell analytical screening using depth corrected pressure
s=Path(P.parent/'diameter_opt_fine.py').read_text() if (P.parent/'diameter_opt_fine.py').exists() else (P/'strength_source.txt').read_text()
ns={'math':math,'np':np,'E':71000.,'sy':380.,'p':p};exec(s[s.index('def strength('):s.index('old=json.load')].replace('160/sc','(380/1.5)/sc').replace('160/sh','(380/1.5)/sh').replace('144/sr','228/sr'),ns)
strength=ns['strength']
# symmetric triangular cell lattice, downward offset, 12 mm bare wall gap, separate 40x40 mm insulated cable channel.
@lru_cache(None)
def pts(ri,offset):
 pitch=19.3
 ps=[(i*pitch+(j%2)*pitch/2,j*pitch*math.sqrt(3)/2+offset) for j in range(-13,14) for i in range(-13,14)]
 # side channel y=90 ±20, z=0±20 plus cell radius and allowance
 ps=[(y,z) for y,z in ps if math.hypot(y,z)<=ri-9.15-8 and not (abs(y-90)<23 and abs(z)<25)]
 # preferential low centre of mass, choose lowest; enforce symmetric on left/right using alternate mirrored cable conduit? choose symmetric exclusion both sides
 ps=[(y,z) for y,z in ps if not (abs(y+90)<23 and abs(z)<25)]
 return sorted(ps,key=lambda yz:(yz[1],abs(yz[0]),yz[0]))
# Full circle pads but cells selected in +/- y pairs about centreline. separate modules. each group uses only wholly straight section.
def disk_points(ri,n,offset=12):
 ps=pts(ri,offset)
 # mirrored pairs, optionally central points; choose paired cells horizontally and even numbers
 S=set((round(y,6),round(z,6)) for y,z in ps);pairs=[]
 for y,z in ps:
  if y>1e-5 and (round(-y,6),round(z,6)) in S:pairs.append(((y,z),(-y,z)))
 pairs.sort(key=lambda pair:(-pair[0][1],abs(pair[0][0])))
 arr=[point for pair in pairs[:n//2] for point in pair]
 return arr if len(arr)==n else None
@lru_cache(None)
def module_capacity(ri,step):
 ps=pts(ri,12);S=set((round(y,6),round(z,6)) for y,z in ps);N=2*sum(y>1e-5 and (round(-y,6),round(z,6)) in S for y,z in ps)
 return N//step*step
# pressure cap profile: generous 20 mm head; longer transition 85 mm; external flange 12 mm.
def prof(s,ro,t,th,L,b,h,nr):
 D=max(0,-s,s-L);ro1=ro if D==0 else math.sqrt(max(0,ro*ro-D*D));ri=ro-t
 if D:
  u=min(1,max(0,(D-12)/85));u=u*u*(3-2*u);ri=ri*(1-u)+math.sqrt(max(0,(ro-th)**2-D*D))*u
 e=min(abs(s),abs(s-L))
 if e<30:
  u=min(1,max(0,(e-22)/8));u=u*u*(3-2*u);ro1=ro1+(ro+12-ro1)*(1-u)
 if 0<=s<=L:
  for i in range(1,nr+1):
   e=abs(s-i*L/(nr+1));u=min(1,max(0,(e-b/2+4)/4));u=u*u*(3-2*u);ro1=max(ro1,ro+h*(1-u))
 return ri,ro1
@lru_cache(None)
def shell(ro,t,th,L):
 opts=[]
 for nr in range(3,15):
  for b in (30,35,40,45,50,55,60,65,70):
   if L/(nr+1)-b<25:continue
   for h in range(9, int(246-ro)):
    if ro+h>245 or ro+12>245:continue
    r=strength(ro,L,t,th,nr,b,h)
    if r['margin']<1.06:continue
    # rank approximate ring volume
    opts.append((nr*b*((ro+h)**2-ro**2),b,h,nr,r))
 if not opts:return None
 _,b,h,nr,st=min(opts)
 z=np.linspace(-ro,L+ro,2501);pr=np.array([prof(v,ro,t,th,L,b,h,nr) for v in z]);Vouter=np.trapezoid(math.pi*pr[:,1]**2,z)*1e-9;Vinner=np.trapezoid(math.pi*pr[:,0]**2,z)*1e-9
 # volume strain at working pressure, nominal shells
 r=ro/1000;ri=r-t/1000;A=-pw*r*r/(r*r-ri*ri);B=-pw*r*r*ri*ri/(r*r-ri*ri);sr=A-B/r**2;stt=A+B/r**2;sz=A
 shc=-math.pi*r*r*(L/1000)*(2*(stt-nu*(sr+sz))/E+(sz-nu*(sr+stt))/E)
 ri=r-th/1000;A=-pw*r**3/(r**3-ri**3);B=-pw*r**3*ri**3/(r**3-ri**3);sr=A-B/r**3;stt=A+B/(2*r**3);shh=-4/3*math.pi*r**3*3*(stt-nu*(sr+stt))/E
 return dict(ro=ro,t=t,th=th,L=L,b=b,h=h,nr=nr,volume=Vouter,mass=(Vouter-Vinner)*2800+9,continuous_mass=(Vouter-Vinner)*2800,shrink=shc+shh,**st)
# pack front and aft in straight cylinder; smaller head modules allowed only entirely inside head, independently installed.
# actual centre relative to flange: reserve 30 mm at each flange, pack 80.2/82.2 pitch (17 mm bare axial clearance).
@lru_cache(None)
def auxpoints(ri):
 ps=pts(ri,12)
 S=set((round(y,6),round(z,6)) for y,z in ps)
 pairs=[((y,z),(-y,z)) for y,z in ps if y>1e-5 and z>=57 and (round(-y,6),round(z,6)) in S]
 pairs.sort(key=lambda pair:(-pair[0][1],abs(pair[0][0])))
 return [point for pair in pairs for point in pair]
def packs(ro,t,th,cp,pp):
 ri=ro-t;pitch=77.2; Cs=module_capacity(ri,8);Ps=module_capacity(ri,pp)
 def side(n,step,cap):
  # three cap disks possible, choose most efficient positions on common pitch,
  # external split remains between two disks (5-11 mm bare clearance to plane).
  opts=[]
  for off in np.arange(38.6,44.1,1):
   head=[]
   for k in reversed(range(3)):
    center=off+k*pitch
    hr=min(ri,math.sqrt(max(0,(ro-th-.5)**2-(center+32.6)**2)))
    ct=module_capacity(hr,step)
    if ct>=step:head.append((ct,center,hr))
   for nh in range(len(head)+1):
    hs=head[len(head)-nh:] if nh else []
    rem=n-sum(h[0] for h in hs)
    if rem<=0:continue
    N=math.ceil(rem/cap)
    if N==0:continue
    cnt=[cap]*(N-1)+[rem-cap*(N-1)]
    # front first cylinder disk: from flange 38.6, enough gap to cap disk.
    f=[38.6+k*pitch for k in range(N)]
    end=f[-1]+32.6
    opts.append((end,hs,cnt,f))
  return min(opts,key=lambda q:(q[0],sum(h[0] for h in q[1])))
 ac=0;naux=0
 _,Ch,C,fr=side(8*cp-naux,8,Cs);_,Qh,Q,qr=side(Sdrive*pp,pp,Ps)
 end=fr[-1]+32.6
 main=(end+16,end+416);ins=(main[0]+12,main[0]+162);lv=(main[0]+180,main[0]+380);hv=lv
 A=[main[1]+16+32.6+i*pitch for i in range(len(Q))]
 L=math.ceil((A[-1]+38.6)/1)*1.
 # Q cylinder centers re-align from aft flange with its nearest disk 38.6 mm,
 # preserve >=12 mm between neighboring disks and central bay gap.
 A=[L-v for v in reversed(qr)]
 Cn=[h[0] for h in Ch]+C;Qn=Q+[h[0] for h in reversed(Qh)]
 F=[-h[1] for h in Ch]+fr;A=A+[L+h[1] for h in reversed(Qh)]
 radii=[h[2] for h in Ch]+[ri]*len(C)+[ri]*len(Q)+[h[2] for h in reversed(Qh)]
 return Cn,Qn,F,A,lv,main,hv,L,radii

@lru_cache(None)
def minca(ro):
 # geometric hemisphere inserted into nose (3 mm nominal radial clearance)
 ss=np.linspace(-ro,0,301)
 rs=np.sqrt(np.maximum(0,ro**2-ss**2))
 for ca in np.arange(.25,.55,.001):
  x=ca+ss/1000
  if min(x)<0:continue
  rr=np.where(x<Ln,.25*np.sqrt(np.clip(1-(1-x/Ln)**2,0,1)),.25)
  if np.all(rr-rs/1000>=.003):return float(ca)
 return .55
def geometry(a,pk,cp,pp,keel,extra=0,full=False):
 C,Q,fr,ar,lv,main,hv,Lc,radii=pk;ro=a['ro']/1000;lc=Lc/1000
 cells=(8*cp+Sdrive*pp)*.0455;tray=2+cells*.045
 # retained three servos; compact heat spreaders, 2 kg adjustable lead, no extra large wet bay.
 fixed=a['mass']+cells+tray+15+5+2.5+4+2.6+2.6+2.8+8+7.5+.9+6.15+3.2+2+.3+finm+2+keel+2.5+1.5+.8+.8
 # transducers outside body in slim fairings; exclude their volume from interior displaced blocks.
 vd=a['volume']+math.pi*.055**2*.134+math.pi*.056**2*.17+3*math.pi*.0207**2*.2032+4/2700+.9/2700+3.2/2700+.3/2700+.001+(2+keel)/11340+2.5/2700+.8/2700
 vw=.008;vext=finV+.0006+.001+2*.5*.046*.032+.0008
 m0=fixed
 vb=(m0-foam*(vd+vw)-rho*(vext-vw+eps*(vd+vw)-a['shrink']))/(rho*(1-eps)-foam)
 vw+=extra*math.pi*R**2;vb+=extra*math.pi*R**2
 lm=(vb-Vn-Vt)/(math.pi*R**2);bodyL=Ln+lm+Lt;be=bodyL-Lt
 low=max(minca(a['ro']),Ln);minbe=low+lc+ro+.260
 if be<minbe:
  addV=(minbe-be)*math.pi*R**2;vw+=addV;vb+=addV
  lm=(vb-Vn-Vt)/(math.pi*R**2);bodyL=Ln+lm+Lt;be=bodyL-Lt
 high=be-lc-ro-.235
 if high<low or vw>.09:return None
 vf=vb-vd-vw;mass=m0+foam*vf
 if vf<=0 or mass>350:return None
 if not full:return mass,bodyL,be,vf
 bodybar=(Vn*Ln*.625+math.pi*R**2*lm*(Ln+lm/2)+Vt*(bodyL-tailX))/vb
 ppdata=[]
 for kind,counts,positions in [('control',C,fr),('power',Q,ar)]:
  for n,s in zip(counts,positions):
   ri=radii[len(ppdata)];aux=main[0]<s<main[1];cell=auxpoints(ri)[:n] if aux else disk_points(ri,n)
   if cell is None:return None
   ppdata.append(dict(kind=kind,n=n,srel=s/1000,points=cell,ri=ri,aux=bool(aux),z=sum(z for y,z in cell)/n/1000))
 def build(ca,leadfore,fw,zw):
  ce=ca+lc;center=ca+lc/2;wet=be-.1175;wetrear=wet;sf=.10;sa=be-.025;frontwater=(Ln+ca)/2;rearwater=wet
  tw=min(.025,max(0,(vw-fw-.002)*.60)); rw=vw-fw-.002-tw; tailwater=bodyL-tailX
  rows=[];disp=[]
  def add(name,m,s,z=0,v=0):
   rows.append(dict(name=name,mass=m,s=s,z=z))
   if v:disp.append((v,s,z))
  for idx,q in enumerate(ppdata):
   add(q['kind']+str(idx+1),q['n']*.0455,ca+q['srel'],q['z'])
   add('tray'+str(idx+1),tray*q['n']/(8*cp+Sdrive*pp),ca+q['srel'],q['z'])
  add('pressure shell',a['mass'],center,0,a['volume'])
  add('main control',15,ca+sum(main)/2000,.075);add('INS',5,ca+(main[0]+87)/1000,-.1085)
  add('LV converter/BMS',2.5,ca+sum(lv)/2000,-.095);add('HV converter/BMS',4,ca+sum(hv)/2000,-.095)
  add('DVL',2.6,wet,.13,math.pi*.056**2*.17);add('sonar electronics',2.6,wet,-.145,math.pi*.055**2*.134)
  sonar_s=min(max(Ln+.25,center),be-.25)
  add('sonar transducers',2.8,sonar_s,0);add('sonar fairings',.8,sonar_s,0)
  add('thruster',8,bodyL-.05,0,.001);add('internal frames',3.5,center,.10);add('light outer skin/frame',4.0,bodybar,0,4/2700);add('sensor supports',.9,wet,.08,.9/2700)
  add('three actuators',6.15,wetrear,-.01,3*math.pi*.0207**2*.2032)
  add('rudder linkage and roots',3.2,bodyL-.23,0,3.2/2700);add('cables',2,center,0);add('depth sensor',.3,wet,0,.3/2700)
  add('four fins',finm,bodyL-xf,0)
  add('fore trim',leadfore,sf,.11,leadfore/11340);add('aft trim',2-leadfore,sa,.15,(2-leadfore)/11340)
  add('keel ballast',keel,center,.22,keel/11340)
  add('variable buoyancy system',2.5,wet,.12,2.5/2700);add('thermal bridges',1.5,ca+sum(lv)/2000,-.095);add('trim mounts',.8,(sf+sa)/2,.15,.8/2700)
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
   for zw in (.0,.03,.04):
    f=lambda ca:build(ca,leadfore,fw,zw)['sg']-build(ca,leadfore,fw,zw)['sb']
    if f(low)*f(high)>0:continue
    ca=brentq(f,low,high);r=build(ca,leadfore,fw,zw)
    # verify rear bay volume and front free-volume capacity by actual hull/pressure profiles.
    rear=math.pi*R**2*(be-(ca+lc+ro))
    if r["rear_flood_m3"]>rear-.012 or be-(ca+lc+ro)<.25:continue
    # calculate nose and front cap free volume, conservative allowance for brackets.
    ss=np.linspace(0,ca,301);rad=np.where(ss<Ln,.25*np.sqrt(np.clip(1-(1-ss/Ln)**2,0,1)),.25)
    cap=np.sqrt(np.maximum(0,ro**2-(ca-ss)**2))
    vfront=np.trapezoid(math.pi*np.maximum(0,rad*rad-cap*cap),ss)
    if fw>max(0,vfront-.003):continue
    if r['bg']<.010:continue
    if result is None or r['bg']>result['bg']:result={**r,'front_flood_m3':float(fw)}
 if result is None:return None
 result.update(mass=mass,L=bodyL,be=be,Ln=Ln,Lt=Lt,Lm=lm,vf=vf,vb=vb,keel=keel,vd=vd,vw=vw,pressure=a,cp=cp,pp=pp,groups=ppdata,lv=lv,main=main,ins=(main[0]+12,main[0]+162),hv=hv,pack=pk,trim_range_kgm=1.5*(be-.025-.10))
 return result
if __name__=='__main__':
 # finite coarse scan then fully resolve moments; preserve 210 km nominal & 5% drag reserve, minimum 12 mm BG design target
 allq=[]
 for ro in (220.,223.,226.,229.,232.,233.):
  for t in (13.5,14.,14.5,15.,15.5,16.):
   ri=ro-t
   # main envelope radial check and clearance of central LV/HV conduit.
   if ri<math.hypot(100,173)+5:continue
   for cp in range(125,171,5):
    for pp in range(20,33,2):
     pk=packs(ro,t,12.,cp,pp);a=shell(ro,t,12.,pk[-2])
     if a is None:continue
     for keel in (0,2,4,6,8):
      gg=geometry(a,pk,cp,pp,keel)
      if gg is None:continue
      m,L,be,vf=gg
      if m>370:continue
      B=best(L,.009,m,cp,pp)
      if B['range_km']<205 or B['residual_heel_deg']>5:continue
      if best(L,.009,m,cp,pp,drag=1.05)['range_km']<200:continue
      # conservative 5-kn forward thrust at 1700W, 23kgf
      if float(perf(4,L,.009,m,cp,pp)['total_N'])>=23*G:continue
      allq.append((m,a,pk,cp,pp,keel))
      break
  print('screen',ro,len(allq),flush=True)
 allq.sort(key=lambda q:q[0]);out=[]
 for m,a,pk,cp,pp,keel in allq[:300]:
  for Kb in range(keel,13,2):
   g=geometry(a,pk,cp,pp,Kb,full=True)
   if g is None:continue
   B=best(g['L'],g['bg'],g['mass'],cp,pp)
   if B['range_km']<205 or B['residual_heel_deg']>5 or best(g['L'],g['bg'],g['mass'],cp,pp,drag=1.05)['range_km']<200:continue
   if float(perf(4,g['L'],g['bg'],g['mass'],cp,pp)['total_N'])>=23*G:continue
   g['best']=B;out.append(g);print('PASS',g['mass'],cp,pp, g['bg'],B['range_km'],flush=True);break
  if len(out)>=18:break
 if not out:raise RuntimeError('no candidate')
 out.sort(key=lambda g:g['mass']);(P/'design.json').write_text(json.dumps(out[0],ensure_ascii=False,indent=2));(P/'candidates.json').write_text(json.dumps([{k:q[k] for k in ['mass','L','bg','cp','pp','keel','best','pressure']} for q in out],indent=2))
 print('SELECT',out[0]['mass'],out[0]['L'],out[0]['bg'],out[0]['best'],flush=True)
