import json,math,csv, numpy as np
from pathlib import Path
from scipy.spatial.distance import pdist
from scipy.optimize import linprog
from scipy.integrate import quad
import recalculate as r
from solve_design import solve
P=Path(__file__).parent; O=P
d=solve(); (P/'275_design_selected.json').write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n');a=d['pressure'];r.Sdrive=d['drive_S'];m=d['mass'];L=d['L'];cp=d['cp'];pp=d['pp'];bg=d['bg'];pc=d['control_W'];ca=d['ca'];ce=d['ce'];be=d['be'];wet=d['wet']
def write(n,rows):
 with open(O/n,'w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def profile(x):
 return r.prof(x,a['ro'],a['t'],a['th'],a['L'],a['b'],a['h'],a['nr'],front_th=a['front_th'])
def body(s):
 return np.where(s<d['Ln'],.25*np.sqrt(np.clip(1-(1-s/d['Ln'])**2,0,1)),np.where(s<be,.25,r.tail(np.clip(L-s,0,d['Lt']))))
# independent moments; y offset of thermal bridges is an assumed manual trim placement, not an automatic measured property.
ymap={'LV converter/BMS':-.065,'HV converter/BMS':.065,'thermal bridges':-.065}
mass=[dict(name=q['name'],mass_kg=q['mass'],s_m=q['s'],X_m=-q['s'],Y_m=ymap.get(q['name'],0),Z_m=q['z'],mX=-q['mass']*q['s'],mY=q['mass']*ymap.get(q['name'],0),mZ=q['mass']*q['z']) for q in d['rows']]
bn=['nose','parallel','tail','four fins','external prop','VBS neutral volume','transducers and fairings','front flood','rear flood','tail flood','annular flood','foam contraction','shell contraction']
bu=[dict(name=n,volume_L=v*1000,s_m=s,X_m=-s,Z_m=z,VX=-v*s,VZ=v*z) for n,(v,s,z) in zip(bn,d['buoy'])]
write('275_mass_moments.csv',mass);write('275_buoyancy_moments.csv',bu)
D=[];cells=[]
for i,g in enumerate(d['groups']):
 pts=np.array(g['points']);s=g['srel']*1000;rad=min(profile(v)[0] for v in np.linspace(s-32.6,s+32.6,501));radcell=np.linalg.norm(pts,axis=1).max()+9.15;con=min(np.hypot(np.maximum(abs(pts[:,0]-y)-12.5,0),np.maximum(abs(pts[:,1])-15,0)).min()-9.15 for y in [-90,90]);sep=min(pdist(pts))-18.3
 D.append(dict(disk=i+1,kind=g['kind'],count=g['n'],module=(f"8S{g['n']//8}P" if g['kind']=='control' else f"{g['n']//pp}S{pp}P"),s_mm=1000*ca+s,cell_OD_mm=2*radcell,min_bore_mm=2*rad,radial_gap_mm=rad-radcell,cell_gap_mm=sep,channel_distance_mm=con,channel_inside_bore=math.hypot(102.5,15)<rad,axial_gap_mm=(d['groups'][i+1]['srel']-g['srel'])*1000-65.2 if i<7 else None))
 for j,(y,z) in enumerate(pts):cells.append(dict(disk=i+1,cell=j+1,s_mm=1000*ca+s,X_mm=-1000*ca-s,Y_mm=y,Z_mm=z))
write('275_battery_disks.csv',D);write('275_cell_coordinates.csv',cells)
# true front head different nominal thickness: independent contraction via thick spherical shells
def headsh(th):
 ro=a['ro']/1000;ri=ro-th/1000;A=-r.pw*ro**3/(ro**3-ri**3);B=-r.pw*ro**3*ri**3/(ro**3-ri**3);sr=A-B/ro**3;st=A+B/(2*ro**3)
 return -(2/3)*math.pi*ro**3*3*(st-a["nu"]*(sr+st))/(a["E_MPa"]*1e6)
corr=headsh(a['th'])-headsh(a['front_th']);actual_shrink=a['shrink']-corr
# original conservative shrink preserved in mass and buoyancy baseline; report delta explicitly.
depth=[]
for h in np.arange(0,int(r.H)+1,50):
 p=-r.K*math.log(1-r.rho0*r.G*h/r.K);rho=r.rho0*math.exp(p/r.K);vol=d['volume']+(1-p/r.pw)*(r.eps*d['vf']+a['shrink']);net=rho*vol-m
 depth.append(dict(depth_m=int(h),pressure_MPa=p/1e6,rho_kg_m3=rho,volume_L=vol*1000,net_kg=net,VBS_change_L=-net/rho*1000))
write('275_depth_curve.csv',depth)
def fmt(q):return {k:float(v) for k,v in q.items()}
def perf(k,**kw):return r.perf(k,L,bg,m,cp,pp,pc=kw.pop('pc',pc),**kw)
def best(**kw):return r.best(L,bg,m,cp,pp,pc=kw.pop('pc',pc),**kw)
b=best();speeds=[fmt(perf(k)) for k in np.arange(1,4.301,.025)];write('275_resistance_power_range.csv',speeds)
sens=[]
for name,kw in [('nominal',{}),('drag+5%',{'drag':1.05}),('drag+10%',{'drag':1.1}),('control+5%',{'pc':161.7}),('energy-5%',{'ef':r.BAT["efficiency"]*.95}),('current0.1kn',{'headcurrent':.1}),('drag+5% control+5%',{'drag':1.05,'pc':161.7}),('actuator continuous',{'pc':294.92})]:
 q=best(**kw);fixed=fmt(perf(b['kn'],**kw));sens.append(dict(condition=name,**q,fixed_speed_range_km=fixed['range_km']))
write('275_range_sensitivity.csv',sens)
# 4kn catalogue red curve digitization from attachment3 p9: x 1200–1500=0–2400W; 10kg x~1264 ->512W, 15kg x~1298->784W. Conservative 4kn read with allowance.
p4=fmt(perf(4));p43=fmt(perf(4.3));p4plus=fmt(perf(4,drag=1.05))
# gross geometric flooded-volume fit using 5mm voxels, exact hull profile and simple envelopes.
# solve nonnegative occupancy at given volume, longitudinal & vertical moment with y symmetry. No claim detailed CAD.
def wetfit(zone,V,s0,z0,step=.005):
 lo,hi=zone;s=np.arange(lo+step/2,hi,step);yz=np.arange(-.25+step/2,.25,step);Y,Z=np.meshgrid(yz,yz,indexing='ij');pr=[]
 for S in s:
  rad=float(body(np.array([S]))[0]);ok=Y*Y+Z*Z<=rad*rad
  if ca-a['ro']/1000<=S<=ce+a['ro']/1000:
   R=profile((S-ca)*1000)[1]/1000;ok &= Y*Y+Z*Z>=R*R
  # stern motor shaft at center
  if S>=L-.1714:ok &= Y*Y+Z*Z>=.047**2
  if abs(S-wet)<.056:ok &= ~((abs(Y)<=np.sqrt(max(0,.056**2-(S-wet)**2)))&(Z>=.045)&(Z<=.215))
  if abs(S-wet)<.067:ok &= Y*Y+(Z+.145)**2>=.055**2
  if abs(S-wet)<.07545:
   for y,z in [(-.13,0),(.13,0),(0,-.03)]:ok &= (Y-y)**2+(Z-z)**2>=.035**2
  if abs(S-wet)<.06:
   for y in [-.125,.125]:ok &= ~((abs(Y-y)<.037)&(abs(Z-.115)<.030))
  # trim and internal support clearance blocks (approximate)
  if abs(S-(be-.025))<.024:ok &= ~((abs(Y)<.035)&(abs(Z-.15)<.02))
  # aggregate y symmetry, voxel availability per s,z
  counts=ok.sum(axis=0)
  for Z0,n in zip(yz,counts):
   if n:pr.append((S,Z0,int(n)*step**3))
 q=np.array(pr)
 # scale fractions by capacity in liters; equalities robust
 A=np.vstack([np.ones(len(q)),q[:,0]-s0,q[:,1]-z0]);result=linprog(np.zeros(len(q)),A_eq=A,b_eq=[V*1000,0,0],bounds=list(zip(np.zeros(len(q)),q[:,2]*1000)),method='highs')
 return dict(free_L=float(q[:,2].sum()*1000),target_L=V*1000,target_s=s0,target_z=z0,feasible=bool(result.success),message=result.message)
fits={}
for name,zone,V,s0 in [('rear',(ce+a['ro']/1000,be),d['rear_flood_m3'],wet),('tail',(be,L),d['tail_flood_m3'],L-r.tailX),('annular',(d['Ln'],ce),.002,(ca+ce)/2)]:
 fits[name]=wetfit(zone,V,s0,d['wet_z'])
# required motor/body fits and minimum clearances
s=np.linspace(ca-a['ro']/1000,ce+a['ro']/1000,3201);outer=np.array([profile((v-ca)*1000)[1]/1000 for v in s]);shellclear=(body(s)-outer).min()*1000
Q=dict(mass_sum=sum(q['mass_kg'] for q in mass),volume_L=sum(q['volume_L'] for q in bu),XG=sum(q['mX'] for q in mass)/m,YG=sum(q['mY'] for q in mass)/m,ZG=sum(q['mZ'] for q in mass)/m,XB=sum(q['VX'] for q in bu)/d['volume'],ZB=sum(q['VZ'] for q in bu)/d['volume'],net_kg=r.rho*d['volume']-m,baseline_surface_net=depth[0]['net_kg'],water_density=r.rho,pressure_MPa=r.pw/1e6,asym_shell_shrink_L=actual_shrink*1000,baseline_shell_shrink_L=a['shrink']*1000,shrink_correction_L=corr*1000,radial_min_mm=min(v['radial_gap_mm'] for v in D),axial_min_mm=min(v['axial_gap_mm'] for v in D[:-1]),cell_gap_mm=min(v['cell_gap_mm'] for v in D),shell_to_body_min_mm=shellclear,rear_bay_mm=(be-ce-a['ro']/1000)*1000,wet_volume_fit=fits,friction_area=r.Sends+math.pi*.5*d['Lm'],mother_area=r.Sm,fin_area=r.Af,fin_arm=r.rf,fin_AR=r.AR,fin_lift=r.lift,roll_stiffness=m*9.81*bg,nominal= b,drag5=best(drag=1.05),speed4=p4,speed4plus=p4plus,speed43=p43,energy_controller_Wh=r.BAT["control_series"]*cp*r.BAT["cell_energy_Wh"],energy_drive_Wh=r.Sdrive*pp*r.BAT["cell_energy_Wh"],peak_pack_A=d['cap_W']/(.9*3*r.Sdrive),control_power_limit_nom=r.BAT["control_series"]*cp*r.BAT["cell_energy_Wh"]*.81/(200/b['kn']/1.852),surface_VBS_L=depth[0]['VBS_change_L'],trim_range_kgm=d['trim_range_kgm'],fem=json.load(open(P.parent/'04_有限元模型与数据'/'fem_summary.json')))
(O/'275_audit_summary.json').write_text(json.dumps(Q,indent=2,ensure_ascii=False))
print(json.dumps(Q,indent=2,ensure_ascii=False))
