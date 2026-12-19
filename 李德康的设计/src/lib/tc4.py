"""Φ500 TC4 课程初设。运行 python -B tc4.py，标准库。单位 mm、MPa、kg。
仅适用于本组尺寸和查图范围。表中取值含读图余量，不代替 CCS 审核、极限承载力分析或试压。"""
from math import pi,sqrt
from pathlib import Path
from functools import lru_cache
import csv
base=Path(__file__).resolve().parent
P=1025*9.80665*1050/1e6
pj=1.5*P
limit=1.2*pj
fy=825.
rho=4430e-9
def lerp(x,p):
 for (s,u),(t,v) in zip(p,p[1:]):
  if s<=x<=t:return u+(v-u)*(x-s)/(t-s)
 raise ValueError(x)
# 图4.3.4.1 PDF矢量曲线控制点，x对应应力比，y对应Cs。仅在标定范围内使用。
CUBES=[[(235.552,87.655),(235.552,87.655),(272.735,121.466),(302.811,208.042)],
[(302.811,208.042),(302.811,208.042),(351.840,338.676),(374.381,360.704)],
[(374.381,360.704),(374.381,360.704),(399.590,408.537),(460.754,431.239)]]
@lru_cache(None)
def cs(r):
 x=173.279+(460.754-173.279)*r/3
 if not .651<=r<=3:raise ValueError(r)
 a=next(b for b in CUBES if x<=b[-1][0])
 def bez(t,j):
  return sum(k*(1-t)**(3-i)*t**i*a[i][j] for i,k in enumerate([1,3,3,1]))
 l,h=0.,1.
 for _ in range(36):
  u=(l+h)/2
  if bez(u,0)<x:l=u
  else:h=u
 return (598.142-bez(u,1))/(598.142-84.594)
# 图4.6.3.1(2) 保留本题附近标注网格，使用相邻网格线性插值近似
def headC(r):
 x=lerp(r,[(.02,325.96),(.03,357.31),(.04,380.81)])
 y=409.434-(x-183.374)*(409.434-87.769)/(450.819-183.374)
 return lerp(y,[(182.45,.03),(213.70,.02),(266.24,.01)])
# 图4.6.3.1(1) 的低侧包络。0.90~1.60 段采用0.77，低于曲线
def cz(q):
 if .90<=q<=1.6:return .77
 if .70<=q<.90:return .74
 raise ValueError(q)
def membrane(t,head=False):
 ri=250-t;rm=250-t/2
 if head:return P*250**3*(2+(ri/rm)**3)/(2*(250**3-ri**3))
 return P*250**2*(1+(ri/rm)**2)/(250**2-ri**2)
@lru_cache(None)
def endcap(S,d,E,pen):
 s=S-d;r=250-s/2
 c=headC(s/r)
 low=1e6
 for j in range(-40,41):
  cc=c*(1+.05*j/40)
  pe=.84*E*cc**2
  x=pe/(2*cc*fy)
  pressure=pe*(cs(x)-pen)*cz(x)
  if pressure<low:low=pressure;info=(cc,x,pe,cs(x)-pen,cz(x))
 return dict(s=s,Rs=r,C=c,CminP=info[0],xs=info[1],Pes=info[2],Css=info[3],Cz=info[4],Phead=low,Mhead=membrane(s,True),Sh=pj*r/(2*s))
def check(T,S,H,B,N,d=.3,E=110000.,pen=.01,layout='equal'):
 # d是每处单侧净扣量。肋宽扣两面。统一取名义外径250半径求净厚中面，保守近似。
 t=T-d;R=250-t/2
 b=B-2*d;h=H-d;F=b*h
 L=880+2*.4*250
 l=L/(N+1) if layout=='equal' else 880/(N+1)
 first=(880-(N-1)*l)/2
 assert first>B/2
 # 等距原案的端跨按相同等效边界检查，另列相邻环肋间的正常跨
 span=max(l,first+100)
 u=.643*span/sqrt(R*t);beta=span*t/F
 Pe1=E*(t/R)**2*.6/(u-.37)
 x1=Pe1*R/t/fy;Cs1=cs(x1)-pen
 I=l*t**3/12+b*h**3/12+l*t*F/(l*t+F)*((t+h)/2)**2
 a=pi*R/L
 def mode(n):
  k=n*n-1
  return E/(k+.5*a*a)*(t/R*a**4/(a*a+n*n)**2+I*k*k/(R**3*l))
 Pe2,n=min((mode(n),n) for n in range(2,51))
 assert E*I/(R**3*l)*(51**2-1)**2/(51**2-1+.5*a*a)>Pe2
 x2=Pe2*R/(t+F/l)/fy;Cs2=cs(x2)-pen
 Wc=pi*(250**2-(250-T)**2)*880*rho
 Wf=N*pi*((250-T)**2-(250-T-H)**2)*B*rho
 Ws=4*pi/3*(250**3-(250-S)**3)*rho
 bare=Wc+Wf+Ws
 end=endcap(S,d,E,pen)
 Z=pj*R/t
 return dict(T=T,S=S,H=H,B=B,N=N,d=d,E=E,pen=pen,layout=layout,clear=500-2*(T+H),L=L,l=l,first=first,span=span,
   t=t,h=h,b=b,F=F,I=I,R=R,u=u,beta=beta,Mwall=membrane(t),Z=Z,
   Pe1=Pe1,x1=x1,Cs1=Cs1,Pu=.85*Cs1*Pe1,Pbay=.75*Cs1*Pe1,Pe2=Pe2,n=n,x2=x2,Cs2=Cs2,Pglobal=.83*Cs2*Pe2,
   **end,Wc=Wc,Wf=Wf,Ws=Ws,bare=bare,total=bare*1.08,allow=86.83-bare)

options={'原布置':(8,7.5,27,8,5),'五肋重排':(8,7.5,27,8,5),'六肋':(7.5,6.5,27.5,12,6),'目标方案':(7.5,6.25,27.5,11,7),'加强方案':(7.5,6.5,27.5,12,7)}
def result(name='目标方案',d=.3,E=110000.,pen=.01):
 return check(*options[name],d,E,pen,'old' if name=='原布置' else 'equal')
def margins(q):
 return min(q['Pbay']/pj,q['Pglobal']/limit,q['Phead']/pj,q['Pu']/pj)
def row(q):
 # 仅对目标和加强两方案相关 u、β 范围给出应力上包络
 z=q['Z']
 assert 1.98<=q['u']<=2.12 and 3<=q['beta']<=3.6
 return [('圆筒平均膜应力',q['Mwall'],fy*2/3),('封头平均膜应力',q['Mhead'],fy*2/3),('跨中环向',1.10*z,.85*fy),('肋处轴向',1.50*z,1.15*fy),('环肋周向',.75*z,.60*fy),('封头膜应力',q['Sh'],.85*fy)]
def table(file,rows):
 with (base/file).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]))
  w.writeheader();w.writerows(rows)
def stations(q):
 return [q['first']+i*q['l'] for i in range(q['N'])]
def stressrows(q):
 return [dict(项目=n,计算值_MPa=x,限值_MPa=y,储备比=y/x) for n,x,y in row(q)]+[dict(项目=n,计算值_MPa=q[k],限值_MPa=y,储备比=q[k]/y) for n,k,y in [('筒体初设','Pu',pj),('肋间','Pbay',pj),('整体','Pglobal',limit),('半球封头','Phead',pj)]]
def main():
 a=result();rows=[]
 for name in options:
  q=result(name);print(name,round(q['total'],4),round(margins(q),5))
  for d in [0,.3,.5]:
   for e in [110000.,105000.]:
    p=result(name,d,e)
    rows.append(dict(方案=name,最小压力比=margins(p),**p))
 table('01_方案及敏感性.csv',rows)
 table('02_目标方案应力与压力.csv',stressrows(a))
 table('03_内肋站位.csv',[dict(编号=i+1,距前切线=x,艇艏起算=x+210*500/260,前缘=x-5.5,后缘=x+5.5,内径=430,外径=485,单重=a['Wf']/7) for i,x in enumerate(stations(a))])
 assert abs(result('原布置')['total']-86.82525734)<1e-6
 assert all(t['储备比']>=1 for t in stressrows(a))
 assert a['total']<=86.83 and a['clear']>=430
 assert abs(sum(stations(a))/a['N']-440)<1e-7
 table('04_重量敏感性.csv',[dict(方案=name,附件比例=k,筒壳=q['Wc'],全部肋=q['Wf'],两封头=q['Ws'],附件=q['bare']*k,总质量=q['bare']*(1+k),余量=86.83-q['bare']*(1+k)) for name in options for q in [result(name)] for k in [.06,.08,.09,.10,.12]])
 cases=[]
 for N in (5,6,7):
  for T in (7.5,8.,8.5):
   for B in (8,9,10,11,12):
    for S in (6.,6.25,6.5,7.,7.5):
     z=check(T,S,35-T,B,N)
     cases.append(dict(最小压力比=margins(z),达到四项压力及重量目标=margins(z)>=1 and z['total']<=86.83,**z))
 table('05_尺寸扫描仅比较压力和质量.csv',cases)
 print(len(cases),sum(c['达到四项压力及重量目标'] for c in cases))
 for c in sorted([c for c in cases if c['达到四项压力及重量目标']],key=lambda c:-c['最小压力比'])[:5]: print([round(c[k],3) for k in ['T','S','B','N','total','最小压力比']])
def tests():
 q=result()
 out=[]
 for name,r,t in [('筒体',242.5,7.5),('半球',243.75,6.25)]:
  l=4*sqrt(r*t) if name=='半球' else min(1.15*sqrt(135*sqrt(r*t)),.5*pi*r)
  out.append(dict(部件=name,样板弧长_mm=l,局部圆度容差_mm=.01*l/(1+l/r),整体圆度内半径口径_mm=.005*r))
 table('08_几何公差对照.csv',out)
 out=[]
 for diff in [0,.05,.1]:
  for k in [.08,.09,.10]:
   T=7.5+diff;S=6.25+diff
   a=check(T,S,27.5,11,7)
   out.append(dict(筒头均增厚_mm=diff,几何通径_mm=a['clear'],附件率=k,质量=a['bare']*(1+k),重量余量_kg=86.83-a['bare']*(1+k)))
 table('09_正厚差及附件率.csv',out)
if __name__=='__main__':main();tests()

