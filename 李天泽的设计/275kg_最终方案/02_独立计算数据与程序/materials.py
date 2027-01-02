import math,numpy as np
from functools import lru_cache
import recalculate as r
M=r.CFG['material']; MATS={M['grade']:(M['E_MPa'],M['yield_MPa'],M['density_kg_m3'],M['poisson'])}
@lru_cache(None)
def shell(mat,ro,t,th,L):
 E,sy,dens,nu=MATS[mat];T=t-r.SHELL["deduction_mm"];TH=th-r.SHELL["deduction_mm"];R=ro-T/2;p=r.p
 sc=math.sqrt(3)*p*ro**2/(ro**2-(ro-T)**2);sh=1.5*p*ro**3/(ro**3-(ro-TH)**3)
 C=.93*TH/(ro-TH/2);phe=.84*E*C*C;seh=phe/(2*C);sjh=seh if seh<=sy/2 else sy*(1-sy/(4*seh));ph=.9*phe*sjh/seh
 if min(sy/1.5/sc,sy/1.5/sh,ph/p)<1.06:return None
 a=np.array([(nr,b,h) for nr in range(3,15) for b in (20,25,30,35,40,45,50,55,60,65,70) for h in range(8,int(246-ro)) if L/(nr+1)-b>=25 and ro+h<=245 and ro+12<=245])
 if not a.size:return None
 nr,b0,h0=a.T;b=b0-.5;h=h0-.5;l=L/(nr+1);F=b*h;alpha=1.285/math.sqrt(R*T);N=(np.cosh(alpha*l)-np.cos(alpha*l))/(np.sinh(alpha*l)+np.sin(alpha*l));n=np.arange(2,31,dtype=float)[None,:]
 leff=np.minimum(l[:,None],1.556*math.sqrt(R*T)*N[:,None]/np.sqrt(np.sqrt(1+.5*n**4*(T/R)**2)+n*n*(T/R)/math.sqrt(3)));As=leff*T;zc=(-As*T/2+(F*h/2)[:,None])/(As+F[:,None]);I=leff*T**3/12+As*(-T/2-zc)**2+(b*h**3/12)[:,None]+F[:,None]*(h[:,None]/2-zc)**2
 M=math.pi*R/(L+.8*ro);pe=E/(n*n-1+.5*M*M)*(T/R*(M*M/(M*M+n*n))**2+I*(n*n-1)**2/(R**3*l[:,None]));pei=pe.min(1);se=pei*R/(T+F/l);sj=np.where(se<=sy/2,se,sy*(1-sy/(4*se)));pg=.83*sj*(T+F/l)/R
 u=.643*l/math.sqrt(R*T);pel=np.where(u>.37,E*(T/R)**2*.6/(u-.37),1e5);sel=pel*R/T;sl=np.where(sel<=sy/2,sel,sy*(1-sy/(4*sel)));pl=.75*sl*T/R
 sr=p*R/(T+F/l)
 margin=np.minimum.reduce([np.full(len(a),sy/1.5/sc),np.full(len(a),sy/1.5/sh),.60*sy/sr,pg/(1.2*p),pl/p,np.full(len(a),ph/p)])
 ok=margin>=1.06
 if not ok.any():return None
 i=np.argmin(np.where(ok,nr*b0*((ro+h0)**2-ro**2),np.inf));nr,b,h=map(int,a[i])
 z=np.linspace(-ro,L+ro,2001);pr=np.array([r.prof(v,ro,t,th,L,b,h,nr) for v in z]);Vo=np.trapezoid(math.pi*pr[:,1]**2,z)*1e-9;Vi=np.trapezoid(math.pi*pr[:,0]**2,z)*1e-9
 roM=ro/1000;ri=roM-t/1000;A=-r.pw*roM**2/(roM**2-ri**2);B=-r.pw*roM**2*ri**2/(roM**2-ri**2);sr0=A-B/roM**2;st=A+B/roM**2;sz=A
 shc=-math.pi*roM**2*L/1000*(2*(st-nu*(sr0+sz))/(E*1e6)+(sz-nu*(sr0+st))/(E*1e6))
 ri=roM-th/1000;A=-r.pw*roM**3/(roM**3-ri**3);B=-r.pw*roM**3*ri**3/(roM**3-ri**3);sr0=A-B/roM**3;st=A+B/(2*roM**3)
 shh=-4/3*math.pi*roM**3*3*(st-nu*(sr0+st))/(E*1e6)
 # keep 9kg joining and penetrator allowance, even for Ti.
 return dict(material=mat,E_MPa=E,sy_MPa=sy,rho_kg_m3=dens,nu=nu,ro=ro,t=t,th=th,L=L,b=b,h=h,nr=nr,volume=Vo,mass=(Vo-Vi)*dens+9,continuous_mass=(Vo-Vi)*dens,shrink=shc+shh,cyl=sc,head=sh,ring_stress=float(sr[i]),global_screen=float(pg[i]),local_screen=float(pl[i]),head_screen=ph,pe=float(pei[i]),n=int(n[0,np.argmin(pe[i])]),margin=float(margin[i]))

def selected_shell(mat,ro,t,front_th,th,L,join):
 a=shell(mat,ro,t,th,L)
 if a is None: return None
 a=dict(a)
 z=np.linspace(-ro,L+ro,3001)
 pr=np.array([r.prof(v,ro,t,th,L,a['b'],a['h'],a['nr'],front_th=front_th) for v in z])
 V=np.pi*pr[:,1]**2; W=np.pi*(pr[:,1]**2-pr[:,0]**2)
 vo=np.trapezoid(V,z)*1e-9; ms=np.trapezoid(W,z)*1e-9*a['rho_kg_m3']; mass=ms+join
 a.update(front_th=front_th,volume=vo,mass=mass,continuous_mass=ms,join_budget=join,closure='integral front, one rear closure',s_mass_m=(np.trapezoid(W*z,z)*1e-9*a['rho_kg_m3']+join*L)/(mass*1000),s_volume_m=np.trapezoid(V*z,z)*1e-9/(vo*1000))
 # Keep the original conservative two-thin-head contraction for baseline trim; audit calculates actual asymmetry correction separately.
 return a
