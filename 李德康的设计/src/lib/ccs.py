"""CCS 课程初算，mm、MPa、kg。python ccs.py 生成复算表。仅适用下列两组候选及指定稳定性对照。
依据 CCS《无人潜水器检验指南》2025 §5.3 及《潜水系统和潜水器入级规范》2018 第4章。
读图采用人为保守包络，改尺寸、材料或载荷需重新读图和判断适用性。参阅随附计算书。"""
from pathlib import Path
import csv
BASE=Path(__file__).resolve().parent
design={'B':(8,5.5,14,21,7),'D':(9,6,14,21,6)} # 筒/头成品厚，肋宽/高，肋数
from math import pi,sqrt,hypot
FY=690.;E=206000.;RHO=7850;P=1025*9.81*1050/1e6;PJ=1.5*P
dims={'B':(185,1340),'D':(205,1184)}
def lerp(x,table):
 for (a,b),(c,d) in zip(table,table[1:]):
  if a<=x<=c:return b+(d-b)*(x-a)/(c-a)
 raise ValueError(x)
# 图4.3.4.1 手读节点向低估取，并额外减0.01，不外推
def cs(x):
 return lerp(x,[(.75,.97),(1,.90),(1.25,.80),(1.50,.68),(1.75,.57),(2,.48),(2.25,.42),(2.50,.37),(2.75,.34),(3,.32)])-.01
def sphere(c):
 # §4.6.3 仅对应两组 t/R≈0.024，图(1)用0.85作下界
 pe=.84*E*c*c
 x=pe/(2*c*FY)
 return pe,x,cs(x),.85*pe*cs(x)

def test(k,tc,th,b,h,N,allow=1):
 ri,L=dims[k];t=tc-allow;ts=th-allow;R=ri+t/2;Rh=ri+ts/2
 Le=L+.8*(ri+th);l=Le/(N+1);F=(b-2*allow)*(h-allow)
 # §4.3.3.1 分子按肋距小写 l，§4.3.4.1 的 μ 按 u，详见计算书
 u=.643*l/sqrt(R*t);beta=l*t/F;z=h-allow
 # 组合截面平行轴定理。带板宽 l，净肋与净板贴合
 I=l*t**3/12+(b-2*allow)*z**3/12+(l*t*F)/(l*t+F)*((t+z)/2)**2
 # §4.3.4.1、.2 无强肋骨
 pl=E*(t/R)**2*.6/(u-.37);xl=pl*R/t/FY
 a=pi*R/Le
 def mode(n):
  return E/(n*n-1+.5*a*a)*(t/R*a**4/(a*a+n*n)**2+I*(n*n-1)**2/(R**3*l))
 pg,n=min((mode(n),n) for n in range(2,31))
 # 单调递增的肋项单独已超过枚举最小值，排除 n>=31
 assert E*I/(R**3*l)*960**2/(960+.5*a*a)>pg
 xg=pg*R/(t+F/l)/FY
 m1=pi*((ri+tc)**2-ri**2)*L*RHO/1e9
 m2=pi*((ri+tc+h)**2-(ri+tc)**2)*b*N*RHO/1e9
 m3=4*pi/3*((ri+th)**3-ri**3)*RHO/1e9
 V=pi*ri**2*L+4*pi/3*ri**3+(m1+m2+m3)/RHO*1e9
 room=516.43-(116.48+28+8+m1+m2+m3+425*(516.43/1025-V/1e9))
 return dict(R=R,t=t,ts=ts,Rh=Rh,F=F,Le=Le,headstress=PJ*Rh/(2*ts),V_litre=V/1e6,room=room,
             length=L+2*(ri+th),end=l-.4*(ri+th),a=a,l=l,u=u,beta=beta,I=I,pl=pl,xl=xl,cl=.75*cs(xl)*pl if .75<=xl<=3 else None,pg=pg,n=n,xg=xg,cg=.83*cs(xg)*pg if .75<=xg<=3 else None,m1=m1,m2=m2,m3=m3,mt=m1+m2+m3,stress=PJ*R/t,rh=ts/Rh,clear=250-ri-tc-h)
def stations(k):
 N=design[k][-1]
 return [1500+(i-(N+1)/2)*results[k]['l'] for i in range(1,N+1)]

results={k:test(k,*design[k]) for k in design}
def headcheck():
 # 图4.6.3.1(2) 针对现有t/R区间，围绕约0.017作区间扫描
 return min((sphere(i/1e6)[-1],i/1e6) for i in range(15000,19001))

def cases(k):
 t,s,b,h,n=design[k]
 for label,dt,dh,dn in [('推荐初选',0,0,0),('筒减1',1,0,0),('筒减2',2,0,0),('肋高减1',0,1,0),('肋高减2',0,2,0),('少一道肋',0,0,1)]:
  v=test(k,t-dt,s,b,h-dh,n-dn)
  yield [k,label,t-dt,h-dh,n-dn,v['mt'],v['cl'],v['cg'],v['cl']/PJ,v['cg']/(1.2*PJ)]

def table(name,header,seq):
 with (BASE/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(header.split())
  for row in seq:w.writerow([round(x,7) if isinstance(x,float) else x for x in row])

def tailcheck(k,forward=0):
 # 附件2由艉向前最后两段母型半径，放大后按分段直线
 ratio=500/260
 start=3100-440*ratio
 tangent=1500+dims[k][1]/2-forward
 radius=dims[k][0]+design[k][1]
 apex=tangent+radius
 assert tangent<start<apex<start+88*ratio
 assert 1500-results[k]['length']/2-forward>531
 def gap(s):
  body=lerp(s,[(start+i*44*ratio,r*ratio) for i,r in enumerate((130,126.962617,122.224299))])
  return body-sqrt(max(0,radius**2-(s-tangent)**2))
 return min(gap(start+(apex-start)*i/10000) for i in range(10001))

if __name__=='__main__':
 print('去流段径向间隙 B, D, B前移60:',tailcheck('B'),tailcheck('D'),tailcheck('B',60))
 checks=[]
 hp,c=headcheck()
 for k,r in results.items():
  print(k,r,'stations',stations(k))
  assert 3<=r['u']<=3.5 and 5<=r['beta']<=7 and .024<=r['rh']<=.0242
  assert r['clear']>0 and r['end']>7 and r['n']==2
  for name,x,limit in [('跨中周向_MPa',r['stress']*1.10,.85*FY),('肋处轴向_MPa',r['stress']*1.25,1.15*FY),('普通环肋_MPa',r['stress']*.65,.60*FY),('封头膜应力_MPa',r['headstress'],.85*FY)]:
   assert x<=limit
   checks.append([k,name,x,'≤',limit,limit/x])
  for name,x,limit in [('肋间屈曲_MPa',r['cl'],PJ),('整体屈曲_MPa',r['cg'],1.2*PJ),('封头屈曲_MPa',hp,PJ)]:
   assert x>=limit
   checks.append([k,name,x,'≥',limit,x/limit])
  print(*cases(k),sep='\n')
  assert list(cases(k))[1][-1]<1
 table('01_强度稳定性','方案 项目 计算值 要求 限值 储备比',checks)
 table('02_环肋定位','方案 编号 s中心_mm X中心_mm s前缘_mm s后缘_mm 内径_mm 外径_mm 单重kg',
       ([k,i,x,-x,x-design[k][2]/2,x+design[k][2]/2,2*(dims[k][0]+design[k][0]),500-2*r['clear'],r['m2']/len(stations(k))] for k,r in results.items() for i,x in enumerate(stations(k),1)))
 table('03_尺寸敏感性','方案 变动 筒厚mm 肋高mm 道数 净结构质量kg 肋间屈曲MPa 整体屈曲MPa 肋间储备比 整体储备比',(row for k in results for row in cases(k)))
 table('04_计算中间量','方案 筒厚mm 头厚mm 肋宽mm 肋高mm 道数 '+' '.join(next(iter(results.values())).keys())+' Cs局部 Cs整体',([k,*design[k],*r.values(),cs(r['xl']),cs(r['xg'])] for k,r in results.items()))
 table('05_封头读图敏感性','C Pe_MPa 应力比 Cs 保守屈曲压力MPa',([i/1e6,*sphere(i/1e6)] for i in range(15000,19001,10)))
 print('head minimum',hp,c,'pj',PJ,'test',P*1.25)

