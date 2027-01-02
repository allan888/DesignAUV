"""Reproduce selected candidate from design_inputs.json; no stored result is read."""
import math,json
from pathlib import Path
import numpy as np
import recalculate as r
from packing import capacity,points
from phasepack import sideopts
from materials import selected_shell
P=Path(__file__).resolve().parent
def reallocate(pk,pp,mode):
 C,Q,F,A,lv,main,hv,L,rs=pk
 if mode=='orig':return pk
 def group(ns,caps,step,prefer):
  n=sum(ns)//step;cap=[c//step for c in caps];q=[1]*len(ns)
  if mode=='even':
   for _ in range(n-len(ns)):
    choices=[i for i in range(len(q)) if q[i]<cap[i]]
    if not choices:return ns
    i=min(choices,key=lambda j:(q[j]/cap[j],prefer*j));q[i]+=1
  else:
   for i in (range(len(q)) if prefer==1 else reversed(range(len(q)))):
    k=min(n-sum(q),cap[i]-1);q[i]+=k
  return [i*step for i in q] if sum(q)==n else ns
 c=group(C,[capacity(x,r.BAT["control_series"]) for x in rs[:len(C)] ],r.BAT["control_series"],1 if mode!='aft' else -1)
 q=group(Q,[capacity(x,pp) for x in rs[len(C):]],pp,1 if mode!='aft' else -1)
 return c,q,F,A,lv,main,hv,L,rs

def solve():
 b=r.BAT; s=r.SHELL; lay=r.LAYOUT
 ro,t,ft,th=[s[x] for x in ('outer_radius_mm','cylinder_thickness_mm','front_head_thickness_mm','rear_head_thickness_mm')]
 cp,pp,st=b['control_parallel'],b['drive_parallel'],b['drive_series']
 r.disk_points=points
 # head packing phase & independent modules
 cf,C,F,RF=sideopts(ro,t,ft,b['control_series']*cp,b['control_series'])
 cr,Q,A,RQ=sideopts(ro,t,th,st*pp,pp)
 main=(cf+16,cf+416); lv=(main[0]+180,main[0]+380); hv=lv
 L=float(math.ceil(cf+cr+432))
 A=[L-v for v in A[::-1]]; Q=Q[::-1]; RQ=RQ[::-1]
 pk=reallocate((C,Q,F,A,lv,main,hv,L,RF+RQ),pp,lay['packing_mode'])
 a=selected_shell(r.CFG['material']['grade'],ro,t,ft,th,L,s['join_budget_kg'])
 if a is None: raise ValueError('Shell not feasible')
 r.STACKZ=min(.087,(math.sqrt((ro-t-5)**2-100**2)-100)/1000)
 g=r.geometry(a,pk,cp,pp,lay['keel_kg'],extra=lay['extra_length_m'],full=True)
 if g is None: raise ValueError('No feasible layout/trim for selected inputs')
 pc=lay['control_power_W']; cap=min(1700,math.floor(.9*3*st*10/50)*50)
 g.update(best=r.best(g['L'],g['bg'],g['mass'],cp,pp,pc=pc),best5=r.best(g['L'],g['bg'],g['mass'],cp,pp,drag=1.05,pc=pc),extra=lay['extra_length_m'],drive_S=st,drive_voltage_grade=lay['drive_voltage_grade'],cap_W=cap,drag_factor=1,tail_fraction=lay['tail_flood_fraction'],stack_z_offset_mm=(r.STACKZ-.075)*1000,packing_mode=lay['packing_mode'],flange_rack='through rear flange, integral front',control_W=pc,actuator_model=lay['actuator_model'])
 return g
if __name__=='__main__':
 g=solve(); (P/'275_design_selected.json').write_text(json.dumps(g,indent=2,ensure_ascii=False)+'\n')
 print('mass',g['mass'],'L',g['L'],'range',g['best']['range_km'])
