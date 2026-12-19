"""运行 python compact.py。仅依赖随附的原模型和标准库。质量kg，体积L，内部坐标s=-X，长度mm。"""
import sys, json
from math import *
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'sources'))
import ccs,model,balance
from balance import total,row,adjust,K
from compare import sub,records
F=800; A=1700; D=18.3;H=65.2;ri=240;tc=10;th=7;bw=16;hh=22;N=4;dz=14
# 保留D的单盘几何。控制组两盘构成5S128P，动力每盘20S16P。
LAYERS=[('CP'[i//4]+str(i%4+1),F+1+78*i,320,198) for i in range(8)]
BOXES=[('MAIN','主控',1602,0,35,400,200,200),('INS','惯导',670,0,10,150,145,147),
 ('DRV','驱动',692,0,-120,90,90,70),('DC1','稳压1',1577,-130,35,360,50,130),
 ('DC2','稳压2',1577,130,35,360,50,130),('BMSC','管理1',1482,0,165,170,140,46),
 ('BMSP','管理2',1672,0,165,170,140,46),('WIRE','线槽',1580,0,-155,370,60,20)]
SONAR=(475,0,-10)
ccs.dims['K']=(240,900)
r=ccs.test('K',10,7,16,22,4)
# 原模块m2和外排水按外环肋，以下直接对内肋按几何重算
stations=[1250+(i-1.5)*r['l'] for i in range(4)]
rings=pi*(240**2-218**2)*16*4*7.85e-6
steel=r['m1']+r['m3']+rings
vc=(pi*250**2*900+4*pi/3*247**3)/1e6
sec=radians(20); tilt=radians(23)
def sector(i):
 lo,hi=(218,246) if i==0 else (218,237)
 rc=2/3*(hi**3-lo**3)/(hi**2-lo**2)*sin(sec)/sec
 return lo,hi,sec*(hi**2-lo**2),rc*sin(tilt),rc*cos(tilt)
def solve(L=2650,F=800,budget=30,prop=8,buoy=1.6,foam=.425,packs=2560):
 off=F-800
 mid=L-1250
 h=balance.hull()
 h[1]=row('平行段',pi*250**2*mid/1e6,210*K+mid/2)
 for x in h[2:]:x[2]+=L-3100
 H=total(h);c=F+450
 son=row('声呐体积',pi*55**2*134/1e6,*SONAR)
 dvl=row('DVL体积',pi*56**2*170/1e6,475,0,155)
 side=row('换能器',1.472,c,0,266*sin(radians(25)))
 motor=row('推进器',buoy/1.025,L+178)
 V=total([H,motor,side])
 W=total([H,row('扣耐压舱',-vc,c),adjust(son,-1),adjust(dvl,-1)])
 dry=[row('钢舱',steel,c),row('控制电芯',.0455*packs/2,F+118,0,dz),
 row('动力电芯',.0455*packs/2,F+430,0,dz),row('主控',15,F+802,0,35),
 row('惯导',5,F-130,0,10),row('声呐电子舱',2.6,*son[2:]),row('DVL',2.6,*dvl[2:]),
 row('左右换能器',2.8,*side[2:]),row('推进器',prop,L+178)]
 items=[row('盘架母排',10,F+274,0,dz),row('连接附件',10,c),row('稳压',4,F+777,0,35),
        row('电池管理',2,F+777,0,165),row('驱动',1,F-108,0,-120),row('线缆附件',3,c)]
 dry+=[adjust(x,budget/30) for x in items]
 g=total(dry+[adjust(W,foam)])
 target=1.025*V[1];net=target-g[1]
 a=dict(L=L,F=F,budget=budget,H=H,V=V,W=W,net=net,target=target,g=g,ok=False)
 if net<=0:return a
 sx=(target*V[2]-g[1]*g[2])/net
 sy=-g[3]*g[1]/net
 a.update(sx=sx,sy=sy)
 # 环形铅块站位距相应切线190 mm，左右以同一比例分配各站的横向净质量矩
 positions=[F-190,F+1090]
 p=(positions[1]-sx)/1280
 blocks=[];length=[]
 for i,k in enumerate([p,1-p]):
  lo,hi,area,y,z=sector(i)
  for j in [-1,1]:
   v=net*k*(1+j*sy/y)/2/(11.34-foam)
   blocks.append(row('前后'[i]+'左右'[(j+1)//2]+'铅',v,positions[i],j*y,z))
   length.append(v*1e6/area)
 a.update(blocks=blocks,length=length)
 if min(length)<=0:return a
 vf=total([W]+[adjust(x,-1) for x in blocks],'LD2000')
 loads=dry+[adjust(vf,foam)]+[adjust(x,11.34) for x in blocks]
 G=total(loads)
 assert abs(G[1]-target)<1e-8 and abs(G[2]-V[2])<1e-8 and abs(G[3]-V[3])<1e-8
 # 铅块内侧、外侧、电子舱和前后切线边界
 margin=[F-247-542,L-440*K-(F+900),F-210*K]
 for i,x in enumerate(length):
  lo,hi,*_=sector(i//2)
  margin.append(hypot(190-x/2,lo)-247)
  if i<2: margin.append(F-190-x/2-542)
  else: margin.append(radius(L,F+1090+x/2)-hi)
 a.update(G=G,loads=loads,vf=vf,lead=net*11.34/(11.34-foam),bg=G[4]-V[4],margin=min(margin),
          ok=min(margin)>0 and G[4]>V[4])
 return a
def radius(L,s):
 j=(L-s)/(44*K)
 if j>=10:return 250
 i=int(j);return K*(balance.RAD[i]+(j-i)*(balance.RAD[i+1]-balance.RAD[i]))
def perf(L,u=2.1,count=2560,dragfactor=1.):
 l=L/1000
 def op(v):
  a=model.drag(v,l)
  return a,model.match('TZ1050S',v,1.15*dragfactor*a['r'])
 t,m=op(3);d,q=op(4)
 power=m['p']*model.drag(u,l)['pe']/t['pe']
 def dist(loss,derate=1):
  return 1.852*u*count/2*8.14*.76*derate*min(1/135,(1-loss*(3-u))/power)
 return dict(R=d['r']*dragfactor,T=d['r']*dragfactor*1.15,P=q['p'],rpm=q['n'],P2=power,
    km=dist(0),low=dist(.2),combined=dist(.2,.9))

def audit():
 from itertools import combinations
 for i,(_,s,num,rad) in enumerate(LAYERS):
  pts=sub(num)
  assert len(pts)==320 and rad+dz+5<=218
  assert min(hypot(y,z)-D/2 for _,y,z in pts)>=16
  assert max(hypot(y,z)+D/2 for _,y,z in pts)<=rad-3
  assert min(hypot(y-a,z-b) for (_,y,z),(_,a,b) in combinations(pts,2))>=19.5-1e-7
  assert hypot(rad+dz,max(0,F-s+38,s+38-A))<ri-5
  if i:assert s-LAYERS[i-1][1]>=78
 for _,k,s,y,z,l,w,h in BOXES:
  rr=hypot(abs(y)+w/2,abs(z)+h/2)
  assert hypot(max(0,F-s+l/2,s+l/2-A),rr)<235
  assert all(abs(s-u)>=l/2+38+5 for _,u,_,_ in LAYERS)
  assert all(abs(s-u)>l/2+8 or rr<213 for u in stations)
 for a,b in combinations(BOXES,2):
  assert any(abs(a[i]-b[i])>=(a[i+3]+b[i+3])/2+5 for i in range(2,5))
 assert 3<r['u']<3.5 and 5<r['beta']<7
 assert r['cg']>=1.2*ccs.PJ and r['cl']>=ccs.PJ and ccs.headcheck()[0]>=ccs.PJ
 assert all(r['stress']*a<690*b for a,b in [(1.1,.85),(1.25,1.15),(.65,.6)])
 assert r['headstress']<.85*690
 for L,f in [(2600,790),(2625,790),(2650,800),(2675,810),(2700,820)]:
  a=solve(L,f)
  assert abs(a['H'][1]-model.hull(L/1000)[1]*1000)<1e-6
  assert f+900<=L-440*K
  assert min(radius(L,f+900+x/10)-sqrt(247**2-(x/10)**2) for x in range(2471))>=2.99
  assert f-247>542 and hypot(240,56)<250 and SONAR[2]+55<70
  print(L,'mm',round(a['target'],3),'kg','可配平',a['ok'],'净余浮 kg',round(a['net'],3))
 assert solve()['ok'] and solve(budget=35)['ok'] and not solve(budget=40)['ok']
 assert solve(2700,820,40)['ok'] and not solve(2600,790)['ok']
 assert perf(2650)['combined']>=200 and perf(2650,dragfactor=1.10)['combined']<200
if __name__=='__main__':
 audit()
 # 筛查最短可行长度，3 mm 为本轮筛选假设，适用于配铅与轴向余量
 scan={}
 for b in (30,35,37,40):
  good=[]
  for l in range(2600,2701,5):
   for f in range(795,861,5):
    a=solve(l,f,b)
    if a['ok'] and a['margin']>=3:good.append((l,f))
  scan[b]=good
  print('预算',b,'第一组可行 L,F',good[:1])
 result=dict(scan=scan,cabin=dict(steel=steel,volume=vc,rings=rings,stations=stations,
        checks={k:r[k] for k in ('u','beta','I','cl','cg','stress','headstress','rh')}),
        selected=solve(),alternate=solve(2700,820),
        lengths=[solve(l,f,b) for l,f in [(2600,790),(2625,790),(2650,800),(2675,810),(2700,820)] for b in (30,35,40)],
        propulsion=[dict(length=l,dragfactor=f,u=u,**perf(l,u,dragfactor=f)) for l in (2650,2700,3100) for f in (1,1.10) for u in (2,2.05,2.1,2.2,2.3)])
 (BASE/'核算结果.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')

