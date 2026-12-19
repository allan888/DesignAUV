"""cadquery-ocp. 融合版 TC4 接缝概念几何，s = -X，mm。紧固件为等体积近似。"""
from tc4 import *
from math import sin,cos,atan2,hypot
import os,json
from OCP.gp import gp_Pnt,gp_Dir,gp_Ax1,gp_Ax2,gp_Trsf
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge as Edge,BRepBuilderAPI_MakeWire as Wire,BRepBuilderAPI_MakeFace as Face,BRepBuilderAPI_Transform
from OCP.GC import GC_MakeArcOfCircle
from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol,BRepPrimAPI_MakeCylinder as Cyl
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.STEPControl import STEPControl_Writer,STEPControl_Reader,STEPControl_AsIs
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
os.chdir(base)
axis=gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0))
def point(s,r):return gp_Pnt(-s,r,0)
def revol(path):
 w=Wire();v=path[0]
 for dest in path[1:]+[path[0]]:
  if len(dest)==4:
   s,r,a,b=dest
   m=atan2(v[1]-b,v[0]-a);n=atan2(r-b,s-a)
   t=m+((n-m+pi)%(2*pi)-pi)/2
   d=hypot(v[0]-a,v[1]-b)
   assert abs(hypot(s-a,r-b)-d)<1e-6
   edge=Edge(GC_MakeArcOfCircle(point(*v),point(a+d*cos(t),b+d*sin(t)),point(s,r)).Value())
   v=(s,r)
  else:
   edge=Edge(point(*v),point(*dest));v=dest
  w.Add(edge.Edge())
 sh=BRepPrimAPI_MakeRevol(Face(w.Wire()).Face(),axis).Shape()
 assert BRepCheck_Analyzer(sh).IsValid()
 return sh
def props(s):
 a=GProp_GProps();BRepGProp.VolumeProperties_s(s,a,1e-9)
 return a.Mass(),-a.CentreOfMass().X()
def bore(s,y,z,r,l):return Cyl(gp_Ax2(gp_Pnt(-s,y,z),gp_Dir(-1,0,0)),r,l).Shape()
def copy(a,y,z):
 t=gp_Trsf();t.SetTranslation(gp_Pnt(0,0,0),gp_Pnt(0,y,z))
 return BRepBuilderAPI_Transform(a,t,True).Shape()
front=revol([(550,0),(800,250,800,0),(800,242.5),(792,sqrt(243.75**2-8**2)),(556.25,0,800,0)])
shell=revol([(800,250),(1680,250),(1680,218),(1662,218),(1662,231),(1659,234,1659,231),(1653.5,234),(1650.5,231,1653.5,231),(1650.5,215),(1639.5,215),(1639.5,224.5),(1621.5,242.5,1621.5,224.5),(800,242.5)])
ro=sqrt(235**2-9);ri=sqrt(222.75**2-9)
outer=[(1680,249),(1698,249),(1698,ro),(1698+3*232/235,ro*232/235,1701,ro),(1930,0,1698,0)]
inner=[(1923.75,0),(1698+3*225.75/222.75,ri*225.75/222.75,1698,0),(1698,ri,1701,ri),(1698,218),(1680,218)]
for r in [221.5,229.5]:inner.extend([(1680,r),(1681.97,r),(1681.97,r+5.35),(1680,r+5.35)])
lid=revol(outer+inner)
ext=revol(outer+[(1680,0)])
vext,sext=props(ext)
parts=[('前半球含过渡',front)]
for i,s in enumerate(stations(result())[:-1]):
 x=s+800
 parts.append(('内环肋'+str(i+1),revol([(x-5.5,242.5),(x+5.5,242.5),(x+5.5,215),(x-5.5,215)])))
for i,r in enumerate([221.5,229.5]):
 parts.append(('PTFE挡圈'+str(i+1),revol([(1680,r),(1681.92,r),(1681.92,r+1.5),(1680,r+1.5)])))
 # FKM示意矩形截面等体积，质量按自由状态，不代表压缩后真实截面
 area=pi*1.31**2*(438+16*i+2.62)/(2*(r+3.425));w=area/1.97
 a=r+3.425-w/2
 parts.append(('FKM等体积'+str(i+1),revol([(1680,a),(1681.97,a),(1681.97,a+w),(1680,a+w)])))
washer=revol([(1698,3.2),(1699.6,3.2),(1699.6,6),(1698,6)])
# 内六角按等面积圆孔，啮合区用等效芯径，母体相同界面扣除
rh=sqrt(sqrt(3)*25/2/pi)
bolt=revol([(1669.6,0),(1669.6,2.5),(1680,2.5),(1680,3),(1699.6,3),(1699.6,5),(1705.6,5),(1705.6,rh),(1702.6,rh),(1702.6,0)])
start=props(shell)[0],props(lid)[0]
for j in range(36):
 y,z=242*cos(j*pi/18),242*sin(j*pi/18)
 shell=BRepAlgoAPI_Cut(shell,bore(1666,y,z,2.5,15)).Shape()
 lid=BRepAlgoAPI_Cut(lid,bore(1679,y,z,3.3,20)).Shape()
 parts.extend([('垫圈'+str(j+1),copy(washer,y,z)),('螺钉'+str(j+1),copy(bolt,y,z))])
assert abs(start[0]-props(shell)[0]-36*pi*2.5**2*14)<.01
assert abs(start[1]-props(lid)[0]-36*pi*3.3**2*18)<.01
parts.extend([('筒含第七肋及法兰',shell),('后封头含盖法兰',lid)])
rows=[];w=STEPControl_Writer()
for name,part in parts:
 assert BRepCheck_Analyzer(part).IsValid()
 assert w.Transfer(part,STEPControl_AsIs)==IFSelect_RetDone
 den=2.2 if name.startswith('PTFE') else 1.85 if name.startswith('FKM') else 4.43
 vol,s=props(part)
 rows.append(dict(部件=name,体积_L=vol/1e6,密度_kg_L=den,质量_kg=vol*den/1e6,s_mm=s))
file='T250_TC4_connection.step'
assert w.Write(file)==IFSelect_RetDone
reader=STEPControl_Reader()
assert reader.ReadFile(file)==IFSelect_RetDone and reader.TransferRoots()>0
it=TopExp_Explorer(reader.OneShape(),TopAbs_SOLID);read=[]
while it.More():
 sh=it.Current();assert BRepCheck_Analyzer(sh).IsValid()
 read.append(props(sh));it.Next()
assert len(read)==len(parts)==85
assert max(abs(x-y) for x,y in zip(sorted(v for v,s in read),sorted(r['体积_L']*1e6 for r in rows)))<1
table('连接件实体.csv',rows)
W=sum(i['质量_kg'] for i in rows)
sc=sum(i['质量_kg']*i['s_mm'] for i in rows)/W
# 后盖扫掠的外包络，含肩部倒圆与露出的垫圈、螺钉头。忽略螺孔间隙和密封面微腔。
vols=[(vext,sext),(36*pi*6**2*1.6,1698.8),(36*pi*5**2*6,1702.6)]
v=sum(x for x,y in vols)
res=dict(mass=W,s=sc,parts=len(read),Vrear=v/1e6,Srear=sum(x*y for x,y in vols)/v)
print(res,flush=True)
(base/'外包络与重量.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
