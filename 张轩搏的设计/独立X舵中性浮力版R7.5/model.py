"""AUV 课程设计复算。Python 3.9+，无第三方依赖，直接运行输出 CSV。长度 m，质量 kg，功率 W。"""
from math import *
from pathlib import Path
import csv
k=500/260
import os
def value(key,default):return globals().get("params",{}).get(key,default)
a=value("NOSE",.130)
tail=value("TAIL",.450)
c=tail*846.153846153846/701.153846153846
cut=c-tail
np=int(value("P",12));nc=int(value("C",124))
speed=value("KN",2.64)
add0=None

r=[i*k/1000 for i in [130,126.96261682242991,122.22429906542057,115.78504672897196,107.1588785046729,96.58878504672897,84.19626168224299,70.10280373831776,52.242990654205606,31.953271028037385,10.570093457943925]]
rho=1025
g=9.80665
b=value("B",.853)
l=b-.410
f=a+.390
h=f+l
mid=(f+h)/2
L=a+b+tail
pivot=L-value("ARM",.128)
front=a-.062;rear=a+b+.245
bat=a+.220
cpu=bat+.350+.012
duct_start,duct_end=373,1133
duct=(duct_start+duct_end)/2000
duct_scale=(duct_end-duct_start)/770

def interp(x,X,Y):
 for i in range(1,len(X)):
  if x<=X[i]:return Y[i-1]+(x-X[i-1])*(Y[i]-Y[i-1])/(X[i]-X[i-1])
 return Y[-1]
def geometry(B,cut):
 points=[(a*(1-cos(i*pi/4000)),.25*sin(i*pi/4000)) for i in range(2001)]
 grid=[i*c/10 for i in range(11)]
 points+=[(a+B+t,u) for t,u in zip(grid,r) if t<c-cut]+[(a+B+c-cut,interp(c-cut,grid,r))]
 out=[]
 for j,q in enumerate([points[:2001],points[2000:2002],points[2001:]]):
  V=M=S=0
  for (x,y),(X,Y) in zip(q,q[1:]):
   d=X-x
   v=pi*d*(y*y+y*Y+Y*Y)/3
   V+=v;M+=v*x+pi*d*d*(y*y+2*y*Y+3*Y*Y)/12
   S+=pi*(y+Y)*hypot(d,Y-y)
  out.append((V,M/V,S))
 return out
geo=geometry(b,cut)
def mother():
 global a,c
 old=a,c
 a,c=.21*k,.44*k
 area=sum(t[2] for t in geometry(1.690*k,0))/k**2
 a,c=old
 return area
sm=mother()
S=sum(t[2] for t in geo)
nm=[1+i*.5 for i in range(9)]
rm=[3.72,8.13,14.2,21.89,31.21,42.12,54.64,68.74,84.42]
def v(n):return n*1.852/3.6
def cf(L,n):return .075/(log10(v(n)*L/1.307e-6)-2)**2
def q(n):return rho*v(n)**2/2
cr=[w/q(n)/sm-cf(2.34,n) for n,w in zip(nm,rm)]
def appendages(n,cd=1.05,seat_width=.022):
 # 课件 3.2.7.3，按艇速计算舵面 Re 与动压，座轴保留局部伴流。
 Q=q(n);local=Q*.85**2
 re=v(n)*.15/1.307e-6
 cf1=.08/(log10(re)-2)**2
 ct=(2+8*.12+120*.12**4.5)*cf1
 fin=4*Q*.0225*ct
 sonar=2*Q*.046*.032*cd
 slot=2*Q*.044*.012*.5
 seat=4*local*seat_width*(.181-interp(pivot-a-b,[i*c/10 for i in range(11)],r))
 shaft=4*local*.014*.004*1.2
 return [re,cf1,ct,fin,sonar,slot,seat,shaft,fin+sonar+slot+seat+shaft]
def drag(n,B=b):
 length=L+B-b
 ref=n*sqrt(2.34/length)
 area=S+pi*.5*(B-b)
 fr=cf(length,n)
 rem=interp(min(5,ref),nm,cr)
 bare=q(n)*area*(fr+rem)
 total=bare+appendages(n)[-1]
 return [n,ref,fr,rem,bare,total,total*v(n)]
# 附件3 印刷页67 正向推力 kgf。按图估读，低功率段取整。
kw=[50,100,150,200,250,300,400,500,600,800,1000,1200,1400]
t2=[2.8,4.1,5.4,6.6,7.8,9,11.2,13.4,15.4,19.2,22.7,25.8,28.5]
t3=[2.4,3.5,4.6,5.6,6.6,7.5,9.4,11.2,12.9,16,18.9,21.4,23.7]
t4=[2,2.9,3.8,4.6,5.4,6.2,7.7,9.1,10.5,13,15.4,17.4,19.2]
def thrust(n,p):
 if not 2<=n<=4 or not 50<=p<=1400:raise ValueError('超出查图范围')
 return interp(n,[2,3,4],[interp(p,kw,t) for t in (t2,t3,t4)])
def motor(n,T,loss=0,err=0):
 target=T/g/(1-loss)+err
 if target>thrust(n,1400):raise ValueError('超出查图范围')
 return max(100,interp(target,[thrust(n,p) for p in kw],kw))
def power(n,B=b):return motor(n,drag(n,B)[5],.05)
def root(fun,lo,hi):
 for i in range(60):
  m=(lo+hi)/2
  if fun(m)>0:hi=m
  else:lo=m
 return (lo+hi)/2
ep=70*np*8.14;ec=8*nc*8.14
def perf(n,B=b):
 p=power(n,B)
 if drag(n,B)[5]>limit*g+1e-7:return [n,None,None,ec*.81/155,None]
 tp=ep*.81/p
 tc=ec*.81/155
 return [n,p,tp,tc,min(tp,tc)*1.852*n]
limit=19.2
def vol(R):return 4*pi*R**3/3
def cy(R,l):return pi*R**2*l
wall=value("WALL",18.4)
ri0=.25-wall*.001
shell=2810*(cy(.25,l)-cy(ri0,l))
rcap=.25-.001*value("CAP",9)
cap=2810*(vol(.25)-vol(rcap))
ring=2*2810*(cy(ri0,.02)-cy(.222,.02))
# 取消中环，端部封头向内加厚至筒厚，保守按常截面计增重
rib=0
lip=2*2810*(cy(rcap,.02)-cy(ri0,.02)-pi*.02**3/3)
hull=cy(.25,l)+vol(.25)
dvl=cy(.056,.17)
ss=cy(.055,.134)
puck=.5*.046*.032
z1=.266*sin(radians(25))
V=sum(i[0] for i in geo)
Q=sum(i[0]*i[1] for i in geo)
# 舵翼合计净排水估算 1.2 L；电机按空气/水中质量差估计
floatrows=[(na,u,y,0) for na,(u,y,_) in zip(['艏','中','艉'],geo)]+[('换能器对',2*puck,a+.598,z1),('主推',2.4/rho,L+.19795,0),('舵翼',.0012,pivot+.025,0),('四支座',.000176,pivot,0),('双索槽',.00040*duct_scale,duct,0)]
disp=sum(u*rho for _,u,_,_ in floatrows)
B=sum(u*rho*y for _,u,y,_ in floatrows)/disp
Z=sum(u*rho*z for _,u,_,z in floatrows)/disp
vf=V-hull-dvl-ss
xf=(Q-hull*mid-(dvl+ss)*(a+.07))/vf
zf=-(dvl*.157-ss*.105)/vf
# 五个整盘，按相对艏端的实际站位逐芯计算
def sites(count):
 lattice=sorted((i*i+i*j+j*j,i,j) for i in range(-15,16) for j in range(16) if j or i>0)
 pitch=18.9
 return [(sign*pitch*(i+j/2),sign*pitch*j*sqrt(3)/2) for _,i,j in lattice[:count//2] for sign in (-1,1)]
types=['控制']*3+['动力']*2
disks=[248,372,372,420,420]
racks=[167,215,219,219,219]
dz=[0,11,14,5,5]
def cells(j):
 for i,(y,z) in enumerate(sites(disks[j])):yield types[j],y,z+dz[j]
def center(j):return bat+.035+.070*j
def weighted(vs,t=None):
 ids=range(5);counts=[sum(1 for ty,y,z in cells(j) if not t or ty==t) for j in ids]
 return sum(counts[j]*vs[j] for j in ids)/sum(counts[j] for j in ids)
ax=[center(j) for j in range(5)]
surplus=0.0
up=surplus*g
M=disp-surplus
frame=10
ps=a+.723

rows=[('圆筒',shell,mid,0),('两封头',cap,mid,0),('端环及止口',ring+rib+lip,mid,0),('密封与接头',4,mid,0),('动力芯',70*np*.0455,weighted(ax,'动力'),weighted(dz,'动力')*.001),('控制芯',8*nc*.0455,weighted(ax,'控制'),weighted(dz,'控制')*.001),('电芯支架与汇流',frame,weighted(ax),weighted(dz)*.001),('主控',15,cpu+.200,.052),('惯导',5,cpu+.081,-.1315),('DVL',2.6,a+.07,.157),('声呐电子舱',2.6,a+.07,-.105),('换能器对',2.8,a+.598,z1),('主推',7.5,L+.19795,0),('舵翼与轴系净增',4.2,pivot+.025,0),('舵座及骨架净增',1,pivot,0),('索路与导槽净增',2*duct_scale,((a+.07+pivot)/2+(duct_scale-1)*duct)/duct_scale,0),('舵机及支架净增',6.2,a+.07,.03),('电源与保护',6,ps,.095),('布线与安装净增',5,mid,.08),('隔板及封边',.42,cpu-.006,0),('LD1000基体',vf*390,xf,zf)]
# 艉段玻璃钢径向厚2 mm，替代同体积泡沫
skin=[]
for i in range(500):
 ds=(L-h-.070)/500
 xx=h+.070+(i+.5)*ds
 rr=interp(xx-a-b,[j*c/10 for j in range(11)],r)
 skin.append((xx,rr,pi*(rr**2-(rr-.002)**2)*ds*(1800-390)))
skinM=sum(w for x,y,w in skin)
skinX=sum(x*w for x,y,w in skin)/skinM
rows.append(('艉蒙皮净增',skinM,skinX,0))
extra=M-sum(t[1] for t in rows)
loc=(M*B-sum(m*s for _,m,s,z in rows))/(extra or 1e-8)
aft=extra*(loc-front)/(rear-front)
rows.extend([('艏铅净增',extra-aft,front,.175),('艉铅净增',aft,rear,.145)])
G=sum(m*s for _,m,s,z in rows)/M
ZG=sum(m*z for _,m,s,z in rows)/M

def buck(t,length):
 return 2.42*71000*(t/.5)**2.5/((1-.33**2)**.75*(length/.5-.45*sqrt(t/.5)))

def Rbody(x):
 if x<a:return .25*sqrt(max(0,1-(1-x/a)**2))
 return .25 if x<a+b else interp(x-a-b,[i*c/10 for i in range(11)],r)
def calcI():
 # 质量表先作平行轴平移，再按体素或包络估算自身惯量
 data=[]
 for name,m,x,z in rows:
  jx=jy=0
  if name=='圆筒':
   jx=(.25**2+ri0**2)/2;jy=jx/2+l*l/12
  elif name=='两封头':
   t=(.25**5-rcap**5)/(.25**3-rcap**3)
   jx=.4*t;jy=jx+l*l/4+l*.375*(.25**4-rcap**4)/(.25**3-rcap**3)
  elif name=='艉蒙皮净增':
   jx=sum(w*(rr-.001)**2 for xx,rr,w in skin)/m;jy=jx/2+sum(w*(xx-x)**2 for xx,rr,w in skin)/m
  elif name=='LD1000基体':
   v0=0
   for i in range(4000):
    u=L*(i+.5)/4000
    ro=Rbody(u)**2;ri=max(0,.25**2-max(f-u,0,u-h)**2)
    da=pi*(ro-ri)*L/4000;v0+=da
    jx+=da*((ro+ri)/2+z*z);jy+=da*((ro+ri)/4+(x-u)**2+z*z)
   for volume,cz,rad,len0 in [(dvl,.157,.056,.17),(ss,-.105,.055,.134)]:
    jx-=volume*(rad**2/4+len0**2/12+(cz-z)**2)
    jy-=volume*(rad**2/4+len0**2/12+(cz-z)**2+(a+.07-x)**2)
   jx/=vf;jy/=vf
  elif name in ('动力芯','控制芯','电芯支架与汇流'):
   pts=[(center(j),y/1000,zz/1000) for j in range(5) for typ,y,zz in cells(j) if name.startswith(typ) or name.startswith('电芯')]
   jx=sum(y*y+(zz-z)**2 for u,y,zz in pts)/len(pts)+.00915**2/2
   jy=sum((u-x)**2+(zz-z)**2 for u,y,zz in pts)/len(pts)+.0652**2/12+.00915**2/4
  elif name in ('主控','惯导'):
   A,W,H={'主控':(.4,.2,.2),'惯导':(.15,.145,.147),'电源与保护':(.06,.17,.14)}[name]
   jx=(W*W+H*H)/12;jy=(A*A+H*H)/12
  elif name=='电源与保护':
   jx=.14**2+(.055**2+.095**2)/12;jy=(.14**2+.095**2)/12
  elif name=='隔板及封边':
   jx=.220**2/2;jy=.220**2/4+.004**2/12
  else:
   jx,jy={'端环及止口':(.053,.128),'密封与接头':(.05,.147),'舵翼与轴系净增':(.26**2,.035),'舵机及支架净增':(.11**2+.09**2+.155**2/12,.011),'换能器对':(.241**2,.5**2/12),'主推':(.005,.013),'索路与导槽净增':(.05,.22),'舵座及骨架净增':(.025,.013),'布线与安装净增':(.012,.18)}.get(name,(.002,.002))
  data.append([name,m*(jx+(z-ZG)**2),m*(jy+(x-G)**2+(z-ZG)**2)])
 return data
inertia=calcI()
Ix=1.08*sum(i[1] for i in inertia);Iy=1.5*sum(i[2] for i in inertia)
def emit(name,head,data):
 with Path(__file__).with_name(name+'.csv').open('w',encoding='utf-8-sig',newline='') as fl:
  wr=csv.writer(fl);wr.writerow(head.split());wr.writerows(data)
pd=15.082875
def check(t):
 y=350*(1-(1-t/250)**2)/sqrt(3);p=buck(t/1000,l+1/6)
 return [t+1,t,pd*350/y,y,p,1/(1/p+1/y),.6*p,2810*pi*l*(.231**2-(.249-t*.001)**2)]
def hold(n,delta_m=None):
 if up == 0: return 0.,0.,0.,0.
 # 纵向线性模型：定深时 w=-U tan(theta)，F 为舵上举力
 U=v(n); H0=q(n)*.5*L; K0=q(n)*.85**2*.045*pi/2
 arm=pivot-G; rest=disp*g*(ZG-Z)
 dm0=.5*M if delta_m is None else delta_m
 th=root(lambda t:arm*(H0*tan(t)-up*cos(t))+dm0*U**2*tan(t)-rest*t,-.2,.2)
 F=H0*tan(th)-up*cos(th)
 delta=F/K0+tan(th)
 loss=H0*tan(th)**2+F**2/(2*q(n)*.85**2*.0225*pi*.75)
 return th,delta,F,loss
def scenario(n=speed,add=add0,roll=2,scale=1,ctrl=155,usable=1,current=0,loss=.05,err=0):
 extraR=4*(roll/(4*.26))**2/(q(n)*.85**2*.0225*pi*.75)
 if add is None:add=appendages(n)[-1]/drag(n)[4]
 T=drag(n)[4]*(1+add)+extraR+hold(n)[3]
 P=motor(n,T,loss,err)*scale
 return [n,add,roll,scale,ctrl,usable,current,T,P,1.852*(n-current)*usable*min(ep*.81/P,ec*.81/ctrl) if T<=limit*g and P<=1400 else None]
# EXPORT













