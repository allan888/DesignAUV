"""2650 mm基准艇的艉段、十字舵、配平与性能复算。python stern.py，仅需标准库。"""
from compact import *
from functools import lru_cache
# s=-X，长度 mm，质量 kg，体积 L。直筒前切线为F。
L=2650
S0=2400
CUT=2570
pivot=2350
chord=105
rootR=165
span=80
# 对称厚度分布，12%厚，后缘闭合。弦向点均为轮廓折线端点。
def contour():
 pts=[]
 for i in range(61):
  x=(1-cos(pi*i/60))/2
  w=.6*chord*(.2969*sqrt(x)-.126*x-.3516*x*x+.2843*x**3-.1036*x**4)
  pts.append((chord*x-30,max(0,w)))
 return pts+[(x,-w) for x,w in pts[-2:0:-1]]
profile=contour()
def fin():
 v=m=0
 for (x,y),(X,Y) in zip(profile,profile[1:]+profile[:1]):
  q=x*Y-y*X;v+=q/2;m+=q*(x+X)/6
 return row('四舵外排水',4*abs(v)*span/1e6,pivot+m/v)
def cap(x):return radius(2650,x)
def segment(r0,r1,s,e):
 q=r0*r0+r0*r1+r1*r1
 return row('截去圆台',pi*(e-s)*q/3e6,s+(e-s)*(r0*r0+2*r0*r1+3*r1*r1)/(4*q))
@lru_cache(None)
def voids(start,cut):
 # 全透水同轴孔，电机排水以画册另加。上方窗口按轴向50、横向44切至轴心。
 nodes=sorted({cut,2650,*[2650-44*K*i for i in range(1,11) if 2650-44*K*i>cut]})
 if cut!=2650:end=total([segment(cap(s),cap(e),s,e) for s,e in zip(nodes,nodes[1:])],'切除尾尖')
 if cut==2650:
  original=segment(cap(2570),cap(2650),2570,2650)
  end=total([original,adjust(segment(cap(2570),56,2570,2650),-1)],'尾端改型体积差')
 bore=row('湿孔',pi*52**2*(cut-start+5)/1e6,(cut+start-5)/2)
 w=22
 def area(r):return w*sqrt(r*r-w*w)+r*r*asin(w/r)
 v=mx=mz=0
 for i in range(1000):
  x=start+85+.05*(i+.5);R=cap(x) if cut!=2650 or x<=2570 else cap(2570)+(56-cap(2570))*(x-2570)/80
  da=area(R)-area(52)
  v+=da;mx+=x*da;mz-=w*(R*R-52**2)
 slot=row('上侧管线槽',v*.05/1e6,mx/v,0,mz/v)
 return end,bore,slot
def solve_tail(start=S0,cut=CUT,f=795,act=1.2,extra=1.2,fins=.48,prop=8,pbuoy=1.6,ps=178,bs=178,budget=30):
 # extra 是艉部框架/传动替代原填充物后的净增质量。忽略小外露舵轴浮力。
 a=solve(F=f,budget=30)
 old=a['loads'][:15]
 for i in range(9,15):old[i]=adjust(old[i],budget/30)
 old[8]=row('推进器',prop,start+ps)
 dry=old+[row('双舵机',act,1650,0,-120),row('安装传动净增加',extra,2350),row('四舵',fins,fin()[2])]
 minus=[adjust(x,-1) for x in voids(start,cut)]
 W=total([a['W']]+minus)
 V=total([a['V'],row('扣原推进器',-1.6/1.025,2650+178),row('推进器',pbuoy/1.025,start+bs),fin()]+minus)
 G0=total(dry+[adjust(W,.425)])
 M=V[1]*1.025;net=M-G0[1]
 ret=dict(start=start,cut=cut,f=f,length=start+355.9,save=2650-start,gap=start+231.4-cut,
   M=M,V=V,W=W,net=net,G0=G0,ok=False,removed=voids(start,cut))
 if net<=0:return ret
 sx=(M*V[2]-G0[1]*G0[2])/net
 ret['sx']=sx
 frac=(f+1090-sx)/1280
 if not 0<frac<1:return ret
 blocks=[];length=[]
 for i,k in enumerate([frac,1-frac]):
  lo,hi,area,y,z=sector(i)
  for j in [-1,1]:
   v=net*k/2/(11.34-.425)
   blocks.append(row('前后'[i]+'左右'[(j+1)//2]+'铅',v,f-190+i*1280,j*y,z))
   length.append(v*1e6/area)
 vf=total([W]+[adjust(x,-1) for x in blocks],'LD2000')
 loads=dry+[adjust(vf,.425)]+[adjust(x,11.34) for x in blocks]
 G=total(loads)
 assert abs(G[1]-M)<1e-6 and abs(G[2]-V[2])<1e-6 and abs(G[3]-V[3])<1e-7
 ret.update(ok=(G[4]>V[4] and f-247>542 and min(hypot(190-x/2,218)-247 for x in length)>0 and f-190-length[0]/2>542 and cap(f+1090+length[2]/2)>237),G=G,bg=G[4]-V[4],vf=vf,loads=loads,blocks=blocks,lengths=length,lead=net*11.34/10.915)
 return ret

def rudder(u=2.1,delta=10,eta=.85,k=1.):
 # Prestero 2001 §4.5，有限展弦比升力斜率，无艇体端板取 k=1，端板上估 k=2。
 ar=k*span/chord
 slope=1/(1/(1.8*pi)+1/(pi*ar))
 area=2*span*chord/1e6
 force=.5*1025*(u*.5144*eta)**2*area*slope*radians(delta)
 arm=(pivot-solve_tail()['G'][2])/1000
 return dict(u=u,delta=delta,eta=eta,k=k,slope=slope,force=force,yaw=force*arm,hinge=force*.2*chord/1000)
def mission(drag=1.05,servo=5,u=2.1,loss=0,derate=1.0):
 p=perf(2650,u,dragfactor=drag)
 t=1280*8.14*.76*derate
 hours=min(t/(135+servo),t*(1-loss*(3-u))/p['P2'])
 return dict(drag=drag,servo=servo,u=u,loss=loss,derate=derate,range_km=1.852*u*hours,watts4=p['P'],rpm4=p['rpm'],propW=p['P2'])
def sweep():
 # 以0.1°步长检查整条折线。对称四片同构。相邻舵切向半宽始终小于根半径。
 far=0;gap=999;last=0
 for i in range(-250,251):
  s=sin(radians(i/10));c=cos(radians(i/10))
  for x,y in profile:
   station=pivot+x*c-y*s
   tangent=x*s+y*c
   far=max(far,hypot(rootR+span,tangent))
   gap=min(gap,rootR-cap(station))
   last=max(last,station)
 assert far<250 and gap>5 and last<S0+85
 return dict(radial=far,hull_gap=gap,last=last,duct_gap=S0+231.4-last)
def test():
 from itertools import combinations
 boxes=[(x-5,y,z,l,w,h) for _,_,x,y,z,l,w,h in BOXES]+[(1650,j*95,-120,100,48,48) for j in [-1,1]]
 for first,second in combinations(boxes,2):
  assert any(abs(first[i]-second[i])>=(first[i+3]+second[i+3])/2+4 for i in range(3))
 assert hypot(119,144,5)<218
 assert min(cap(CUT)-52,795-247-542)>5
 assert abs(231.4+99.9+24.6-355.9)<1e-7
 assert solve_tail()['ok'] and not solve_tail(f=800)['ok']
 assert not solve_tail(2294.1,2460)['ok']
 assert not solve_tail(extra=2)['ok']
 assert solve_tail()['length']==2755.9
 return sweep()
if __name__=='__main__':
 data=dict(selected=solve_tail(),sweep=test(),choices=[solve_tail(s,e) for s,e in [(2480,2650),(2418.6,2570),(2400,2570),(2390,2560),(2360,2530),(2294.1,2460)]],
     fins=[rudder(u,d,v,k) for u in (0,1,2.1,4) for d in (5,10,15) for v in (.7,.85,1.) for k in (1,2)],
     mission=[mission(d,w,2.1,l,r) for d in (1,1.05,1.10) for w in (0,5,10,20) for l,r in [(0,1),(.2,1),(.2,.9)]],
     mass=[dict(extra=m,solution=solve_tail(extra=m)) for m in (1,1.2,1.5,1.6,1.7,2)])
 (BASE/'艉段复算.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf8')
 for a in data['choices']:print(a['start'],a['cut'],a['length'],a['save'],a['M'],a['sx'],a['ok'])
 print(data['sweep'])

