"""Rebuild all FEM meshes directly from the input-only design solver."""
from pathlib import Path
import sys,json
P=Path(__file__).resolve().parent
D=P.parent/'02_独立计算数据与程序'
sys.path.insert(0,str(D))
import recalculate as r
from solve_design import solve as design
from axisym_fem import solve
if __name__=='__main__':
 a=design()['pressure']
 out=[]
 for dx,nr in r.CFG['mesh']['levels']:
  q=solve(a,r.p,float(dx),int(nr),r.prof,P,deduction=r.SHELL['deduction_mm'],transition=r.SHELL['transition_mm'])
  out.append(q);print(q,flush=True)
 (P/'fem_summary.json').write_text(json.dumps(out,indent=2)+'\n')
