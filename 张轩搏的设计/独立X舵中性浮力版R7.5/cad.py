"""ASCII DXF R12 概念总图。模型空间 1 个单位为 1 mm。"""
from model import *
buf=[]
def tags(*pairs):
 for k,w in zip(pairs[::2],pairs[1::2]):
  buf.extend((str(k),str(round(w,6) if isinstance(w,float) else w)))
def line(layer,p1,p2):
 if layer=='SHELL':assert abs(p1[1]-p2[1])<100,(p1,p2)
 tags(0,'LINE',8,layer,10,p1[0],20,p1[1],30,0,11,p2[0],21,p2[1],31,0)
def poly(layer,pt):
 for A,B in zip(pt,pt[1:]):line(layer,A,B)
def rect(layer,x,y,w,t):
 poly(layer,[(x,y),(x+w,y),(x+w,y+t),(x,y+t),(x,y)])
def text(x,y,t,size=22):
 tags(0,'TEXT',8,'NOTE',10,x,20,y,30,0,40,size,1,t)
def circle(layer,x,y,rad):
 tags(0,'CIRCLE',8,layer,10,x,20,y,30,0,40,rad)
tags(0,'SECTION',2,'HEADER',9,'$ACADVER',1,'AC1009',9,'$DWGCODEPAGE',3,'ANSI_936',9,'$EXTMIN',10,-100,20,-1300,30,0,9,'$EXTMAX',10,3450,20,1526,30,0,0,'ENDSEC',0,'SECTION',2,'TABLES')
layers=['0','NOTE','HULL','SHELL','RING','POWER','CONTROL','MOTOR','FIN','SENSOR','DUCT','AXIS','TRIM']
tags(0,'TABLE',2,'LTYPE',70,1,0,'LTYPE',2,'CONTINUOUS',70,0,3,'Solid',72,65,73,0,40,0,0,'ENDTAB',0,'TABLE',2,'LAYER',70,len(layers))
for ly,colour in zip(layers,[7,7,7,4,5,3,6,2,3,4,1,8,2]):tags(0,'LAYER',2,ly,70,0,62,colour,6,'CONTINUOUS')
tags(0,'ENDTAB',0,'ENDSEC',0,'SECTION',2,'ENTITIES')
text(0,430,'R7.5   X-FIN AUV   |   S=-X   mm   |   LOA 1828.9   OD 500   |   CONCEPT',32)
for o in (0,1000):
 line('AXIS',(-50,o),(1900,o))
 for sign in [-1,1]:
  poly('HULL',[(i,o+sign*1000*Rbody(i/1000))for i in range(1434)])
  for radius in (250,241):
   pts=[(520-radius*cos(i*pi/180),sign*radius*sin(i*pi/180))for i in range(91)]
   poly('SHELL',[(x,o+y)for x,y in pts]);poly('SHELL',[(1483-x,o+y)for x,y in pts])
  rect('SHELL',520,o+sign*231.6,443,sign*18.4)
  for x in [520,943]:rect('RING',x,o+sign*222,20,sign*9.6)
  rect('FIN',1267.5,o+sign*185/sqrt(2),150,sign*150/sqrt(2))
  if o:
   rect('SENSOR',478,o+sign*225,500,sign*32)
   rect('MOTOR',783,o+sign*112.5,140,sign*55)
   rect('SENSOR',165,o+sign*75,70,sign*70)
   for off in (0,12):poly('DUCT',[(x,o+sign*(1000*Rbody(x/1000)+off)) for x in range(373,1134)])
 for j in range(5):
  rect('POWER' if j>=3 else 'CONTROL',350+j*70,o-racks[j],70,2*racks[j])
  text(372+j*70,o-12,['C','C','C','P','P'][j])
 rect('TRIM',48,o-9 if o else -185,40,18 if o else 20)
 rect('TRIM',1193,o-57 if o else -160,70,114 if o else 30)
 rect('TRIM',704,o-220,4,440)
 rect('SENSOR',712,o-100 if o else -152,400,200)
 rect('SENSOR',718,o-72.5 if o else 58,150,147 if not o else 145)
 rect('SENSOR',144,o-56 if o else -242,112,112 if o else 170)
 rect('SENSOR',145,o-55 if o else 38,110,110 if o else 134)
 rect('MOTOR',1433,o-117.5,395.9,235)
 text(1526,o-10,'TZ1060')
text(0,1350,'PLAN    |    S270 - S1213 PRESSURE HULL    |    S1305 PIVOT')
for j in range(5):
 x=270+620*j
 for rad in (250,racks[j]):circle('RING',x,-770,rad)
 for ty,y,z in cells(j):circle('POWER' if ty=='动力' else 'CONTROL',x+y,-770-z,9.15)
 text(x-210,-1100,'S%d   '%round(center(j)*1000)+['248C','372C','372C','420P','420P'][j])
text(0,-370,'P = PROPULSION   C = CONTROL   |   70S12P / 8S124P')
tags(0,'ENDSEC',0,'EOF')
Path('AUV-X75.dxf').write_text('\n'.join(buf)+'\n','ascii')


