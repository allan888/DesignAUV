"""方案B静水配平。python balance.py，仅依赖标准库。
输入位置均以 mm 计。内部 s 自艏向艉，输出 X=-s，Y 向右，Z 向下。
矩采用 kg mm 或 L mm，压力与温度影响未计；详见配套计算书。
"""
from math import pi, sqrt, sin, cos, radians, degrees, atan2, hypot
from pathlib import Path
import json
BASE=Path(__file__).resolve().parent
# 附件2 Sheet1 F10:G20，每44mm从艉端起
RAD=[10.570093457943925,31.953271028037385,52.242990654205606,70.10280373831776,
     84.19626168224299,96.58878504672897,107.1588785046729,115.78504672897196,
     122.22429906542057,126.96261682242991,130]
K=500/260
def row(name,m,s,y=0,z=0):
    return [name,m,s,y,z]
def total(rows,name='合计'):
    m=sum(x[1] for x in rows)
    return row(name,m,*(sum(x[1]*x[i] for x in rows)/m for i in (2,3,4)))
def adjust(x,f):
    return row(x[0],f*x[1],*x[2:])
def hull():
    a=210*K;w=44*K
    out=[row('艏半椭球',2*pi*250**2*a/3e6,5*a/8),
         row('平行中体',pi*250**2*1850/1e6,a+925)]
    for i in range(10):
        r,R=RAD[i]*K,RAD[i+1]*K
        d=r*r+r*R+R*R
        v=pi*w*d/3e6
        s=3100-w*i-w*(r*r+2*r*R+3*R*R)/(4*d)
        out.append(row('艉段'+str(i+1),v,s))
    return out
def cabin(c):
    # B结构按净几何重算。封头钢件形心由实心半球体积矩相减。
    r=185;R=190.5
    h=3/8*(R**4-r**4)/(R**3-r**3)
    m=2*pi*(R**3-r**3)*7.85/3e6
    out=[row('钢筒',pi*(193**2-r*r)*1340*7.85/1e6,c),
         row('艏半球',m,c-670-h),row('艉半球',m,c+670+h)]
    for i in range(7):
        out.append(row('环肋'+str(i+1),pi*(214**2-193**2)*14*7.85/1e6,c+(i-3)*186.55))
    v=pi*r*r*1340/1e6+4*pi*r**3/3e6+total(out)[1]/7.85
    return out,v
# 四块铅沿半径216~246的环形扇区铺设，半角、方位角均相对正下方
ri,ro=216,246
ang=radians(21);phi=radians(24)
area=ang*(ro**2-ri**2)
rc=(2/3)*(ro**3-ri**3)/(ro**2-ri**2)*sin(ang)/ang
yc,zc=rc*sin(phi),rc*cos(phi)
F,A=840,1980
def solve(c=1500,reserve=30,prop=8,disp=1.6,foam=.425,water=1.025,lead=11.34,
          ps=3278,pb=3278,ext=False,sonar=1850):
    # water、lead、foam 以 kg/L 计。disp为推进器折算排水质量 kg（1025时）。
    hulls=hull(); H=total(hulls)
    steel,vc=cabin(c);delta=c-1500
    bat=[row(('控制' if i<5 else '动力')+str(i%5+1),256*.0455,
             x+delta) for i,x in enumerate([909,987,1065,1143,1221,1789,1867,1945,2023,2101])]
    rad=266 if ext else 231
    y,z=rad*cos(radians(25)),rad*sin(radians(25))
    devices=[row('主控',15,c),row('惯导',5,765+delta),row('声呐电子舱',2.6,2237+delta,46),
             row('DVL',2.6,475,0,155),row('左换能器',1.4,sonar,-y,z),row('右换能器',1.4,sonar,y,z)]
    motor=row('推进器',prop,ps)
    budget=[row('控制盘架及母排',5,c-435),row('动力盘架及母排',5,c+445),
            row('两端连接合计',10,c),row('双路变换器',4,c),
            row('两组BMS',2,c,0,130),row('驱动器',1,c+725,-66),row('线束及附件',3,c+5,0,-155)]
    budget=[adjust(x,reserve/30) for x in budget]
    dry=steel+bat+devices+[motor]+budget
    dvl=row('DVL体积',pi*56**2*170/1e6,475,0,155)
    side=[row(t[0]+'体积',500*46*32/1e6,*t[2:]) for t in devices[-2:]]
    motorV=row('推进器排水',disp/1.025,pb)
    volume=[H,motorV]+(side if ext else [])
    B=total(volume,'总排水体积')
    fill=[H, row('扣耐压舱',-vc,c),adjust(dvl,-1)]+([] if ext else [adjust(x,-1) for x in side])
    V=total(fill,'填充区')
    init=dry+[adjust(V,foam)]
    G0=total(init)
    target=B[1]*water
    net=target-G0[1]
    if net<=0 or lead<=foam:raise ValueError('填满浮材后已超重，或材料密度无效')
    need=[(B[i]*target-G0[i]*G0[1])/net for i in (2,3)]
    vpb=net/(lead-foam)
    front=(A-need[0])/(A-F);right=(1+need[1]/yc)/2
    blocks=[];lengths=[]
    for site,s,frac in [('前',F,front),('后',A,1-front)]:
        for pos,yy,k in [('左',-yc,1-right),('右',yc,right)]:
            v=vpb*frac*k
            blocks.append(row(site+pos+'铅',v,s,yy,zc));lengths.append(v*1e6/area)
    vf=total(fill+[adjust(x,-1) for x in blocks],'浮力材料')
    loads=dry+[adjust(vf,foam)]+[adjust(x,lead) for x in blocks]
    G=total(loads,'整艇')
    def check(g):
        ds,dy,bg=[g[i]-B[i] for i in (2,3,4)]
        return dict(lift=target-g[1],moment=g[1]*9.81*ds/1000,rollmoment=g[1]*9.81*dy/1000,
                    bg=bg,pitch=degrees(atan2(ds,bg)),roll=degrees(atan2(dy,bg)),
                    stiffness=g[1]*9.81*bg/1000)
    final=check(G)
    # 保守地限定前块在DVL之后，后块不越出平行段
    fits=min(lengths)>0 and max(lengths[:2])<2*(F-531) and max(lengths[2:])<2*(3100-440*K-A)
    assert abs(G[1]-target)<1e-7 and abs(G[2]-B[2])<1e-7 and abs(G[3]-B[3])<1e-7
    return dict(H=H,hulls=hulls,B=B,volume=volume,fill=fill,V=V,G0=G0,G=G,loads=loads,need=need,net=net,
                init={k:v for k,v in check(G0).items() if k not in ('pitch','roll')},final=final,blocks=blocks,lengths=lengths,vf=vf,vpb=vpb,fits=fits,
                target=target,steel=total(steel),bat=total(bat),budget=total(budget) if reserve else None,
                devices=total(devices),motor=motor,dry=total(dry),vc=vc)

def fixed(a): # 以每块铅质量舍入到10g，计入被替代的浮材，验证残差
    net=[adjust(x,(round(x[1]*11.34,2)-x[1]*11.34)*(1-.425/11.34)/x[1]) for x in a['blocks']]
    g=total([a['G']]+net)
    m,s,y,z=g[1:];b=a['B']
    return [a['target']-m,(s-b[2])*m*9.81/1000,degrees(atan2(s-b[2],z-b[4])),degrees(atan2(y-b[3],z-b[4]))]
def test():
    # 每1/50 mm中点积分独立复算外形和一阶矩
    ss=[]
    for i in range(155000):
        s=(i+.5)/50
        if s<210*K: rr=250**2*(1-(1-s/(210*K))**2)
        elif s<3100-440*K: rr=250**2
        else:
            j=(3100-s)/(44*K);n=int(j)
            rr=(K*(RAD[n]+(j-n)*(RAD[n+1]-RAD[n])))**2
        ss.append(pi*rr/50e6)
    V=sum(ss);x=sum(v*(i+.5)/50 for i,v in enumerate(ss))/V
    h=total(hull())
    assert abs(h[1]-V)<1e-5 and abs(h[2]-x)<1e-5
    assert hypot(247,23)<250 and 231-16>214 and hypot(240,56)<250
    for c in [1440,1500]:
        a=solve(c=c)
        assert abs(a['steel'][1]-139.71537226)<1e-6 and a['fits'] and a['final']['bg']>0
        assert abs(a['vpb']+a['vf'][1]-a['V'][1])<1e-6
        assert c-860.5>531 and c+670<3100-440*K
        assert abs(a['H'][1]-a['vf'][1]-a['vpb']-a['vc']-1.472-pi*56**2*170/1e6)<1e-6
    assert solve(c=1440,reserve=45)['fits'] and not solve(c=1500,reserve=45)['fits']
    print('积分复核通过',V,x)
if __name__=='__main__':
    test()
    for c in [1500,1440]:
        a=solve(c=c)
        print('舱中心',c,'质量kg',a['target'],'G、B按s=-X输出',a['G'],a['B'])
        print('浮材 L',a['vf'][1],'铅 kg',a['vpb']*11.34,'铅块长度 mm',a['lengths'])
        print('静水校核',a['final'],'每块取到10g的余浮kg、力矩Nm、纵横倾deg',fixed(a))

