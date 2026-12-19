"""AUV 主艇体阻力及推进器匹配。仅需 Python 3.9+ 标准库。
python model.py --length 3.1 --margin 15
长度 m，航速 kn，推力 N，功率 W，转速 r/min。
"""
import argparse
import csv
import json
from math import asin, hypot, log10, pi, sqrt
from pathlib import Path

BASE = Path(__file__).resolve().parent
RHO, NU, MS, G = 1025, 1.307e-6, 0.5144, 9.80665
LM, DM, D = 2.34, .26, .50
# 任务书表 1，附件 2 的 F10:G20，x 间隔 44 mm。
TRIAL = [3.72, 8.13, 14.20, 21.89, 31.21, 42.12, 54.64, 68.74, 84.42]
RADII = [10.57009346,31.95327103,52.24299065,70.10280374,84.19626168,
         96.58878505,107.15887850,115.78504673,122.22429907,126.96261682,130]
SPEEDS = [1 + i/2 for i in range(len(TRIAL))]


def hull(length, diameter=D):
    k = diameter/DM
    mid = length - .65*k
    if not mid >= 0 or not diameter > 0:
        raise ValueError("艇体尺寸无效")
    e = sqrt(1 - (.13/.21)**2)
    nose = pi*.13**2 * (1 + .21/.13*asin(e)/e)
    tail = 0
    volume = 2*pi*.13**2*.21/3
    for a,b in zip(RADII,RADII[1:]):
        a,b = a/1000,b/1000
        tail += pi*(a+b)*hypot(.044,b-a)
        volume += pi*.044*(a*a + a*b + b*b)/3
    parts = (nose*k**2, pi*diameter*mid, tail*k**2)
    return sum(parts), volume*k**3 + pi*diameter**2/4*mid, parts


def interp(xs, ys, x):
    """线性插值，禁止在数据域外延拓。"""
    if not xs[0]-1e-9 <= x <= xs[-1]+1e-9:
        raise ValueError(f"{x} 超出 [{xs[0]}, {xs[-1]}]")
    for i in range(1,len(xs)):
        if x <= xs[i]+1e-9:
            return ys[i-1]+(ys[i]-ys[i-1])*(x-xs[i-1])/(xs[i]-xs[i-1])


def cf(re):
    return .075/(log10(re)-2)**2


SM = hull(LM,DM)[0]
# 全部系数按 1025 kg/m³ 定义。与样表 H 列的 1000 基准可等价互换。
CR = [r/(.5*RHO*(u*MS)**2*SM)-cf(u*MS*LM/NU) for u,r in zip(SPEEDS, TRIAL)]
# 过原点拟合剩余阻力对动压乘湿面积，按力的平方误差最小确定常系数。
CR_FIT = sum(c*u**4 for u,c in zip(SPEEDS,CR))/sum(u**4 for u in SPEEDS)


def drag(speed, length, diameter=D, fixed=False):
    area = hull(length,diameter)[0]
    vm = speed*sqrt(LM/length)
    cr = interp(SPEEDS,CR,vm)
    if fixed:
        cr = CR_FIT
    v = speed*MS
    re = v*length/NU
    f = cf(re)
    qs = .5*RHO*v*v*area
    rf, rr = qs*f, qs*cr
    r = rf+rr
    # 示例表 25~28 行的效率仅作对照。4~4.5 kn 间线性过渡。
    eta = .75 * (.60 - .05*min(1,max(0,(speed-4)/.5)))
    return dict(u=speed, v=v, vm=vm, re=re, cf=f, cr=cr, rf=rf, rr=rr,
                r=r, pe=r*v, ref=r*v/eta)


# 附件3原图 2480×1683；相对裁框左上角 (1480,440) 的像素横坐标。
# 依次为 3 kn 转速、5 kn 转速、3 kn 功率、5 kn 功率。纵坐标为 kgf。
# 取 4 kgf 起的可读区间。没有录入标为“4节反向推力”的曲线。
RAW = {
    "TZ1050": dict(page=44, rpm=1400, watts=1500,
        n3=[386,406,421.5,437,451,463,473.5,484.5,495,505],
        n5=[407,427,443,456,468,480.5,492,503,513],
        p3=[225,246,270,295.5,321.5,352.5,385,422,466,522],
        p5=[236,258,286,316,351,390,434,485,520], # 最后一点为 19 kgf
    ),
    "TZ1050S": dict(page=45, rpm=1750, watts=1800,
        n3=[332.5,353,370,385,399,412,424,436,446,456,466.5,475,483.5,491],
        n5=[383,401,414,428,442,453,465,476,487,496,505],
        p3=[215,229,243,261,277,296,316,334,356,378,402,425,448.5,473],
        p5=[237,255,276.5,298.5,322.5,348,373,398,423,449,462], # 末点23 kgf
    )
}


def digitized(name, key):
    """按图上横轴首末标注校准，功率和转速有不同的刻度。"""
    p = RAW[name]
    is_s = name.endswith("S")
    if key[0] == 'n':
        factor = 2500/416.7 if is_s else 2100/375
    else:
        factor = (2400 if is_s else 2100)/395
    px = p[key]
    kg = list(range(4,4+2*len(px),2))
    if key == 'p5':
        kg[-1] -= 1
    return kg, [(x-187.5)*factor for x in px]


def curve(name, kind, speed):
    """先按相同推力插值得到所需输入功率或转速，再反解可用推力。"""
    if not 3 <= speed <= 5:
        raise ValueError("画册正向插值限 3~5 kn")
    a,b = digitized(name,kind+'3'),digitized(name,kind+'5')
    if speed==3:
        return a
    if speed==5:
        return b
    h=(speed-3)/2
    t=[x for x in sorted(set(a[0]+b[0])) if x<=min(a[0][-1],b[0][-1])]
    return t, [(1-h)*interp(*a,x)+h*interp(*b,x) for x in t]


def match(name, speed, target):
    if not 3<=speed<=5:
        return None
    out={}
    for kind, limit in [('n','rpm'),('p','watts')]:
        thrust, axis = curve(name,kind,speed)
        rated = RAW[name][limit]
        out[kind] = interp(thrust,axis,target/G) if thrust[0]<=target/G<=thrust[-1] else None
        out['cap'+kind] = G*interp(axis,thrust,min(rated,axis[-1]))
    out['cap'] = min(out['capn'],out['capp'])
    out['gap'] = out['cap']-target
    out['ok'] = out['gap']>=0 and out['n'] is not None and out['p'] is not None
    return out


def crossing(name,length,margin):
    """只报告 3~5 kn 域内的交点，遇到数据边界不延拓。"""
    def delta(u):
        return match(name,u,drag(u,length)['r']*(1+margin/100))['gap']
    lo,hi=3.,5.
    if delta(lo)<0 or delta(hi)>0:
        return None
    for _ in range(40):
        mid=(lo+hi)/2
        if delta(mid)>0:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2 if abs(delta(lo))<1e-4 else None


def sample_xls(u):
    # 示例 C2=2000 mm，G2=210 mm，F2 和 C18 直接按示例，D12 黏度单独复现。
    mid = 2000-210-367*260/214
    area=.7555*(260/214)**2+3.14159*.26*(mid-925*260/214)/1000
    v=u*.5144
    re=v*2/(1.3071e-6 if u==4 else 1.307e-6)
    return .5*v*v*area*(1025*cf(re)+1000*.0126378287)


def table(path,header,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        for row in rows:
            w.writerow([round(v,10) if isinstance(v,float) else v for v in row])


def run(length, margin):
    if not 2.5<=length<=3.5 or not 0<=margin<=40:
        raise ValueError('本轮设计范围为艇长 2.50~3.50 m、余量 0~40%')
    output=BASE/f"计算结果_{length:g}m_{margin:g}pct"
    output.mkdir(exist_ok=True)
    area,volume,parts=hull(length)
    table(output/'01_母型标定.csv','航速_kn 试验_N Re Cf 剩余系数_1025基准 剩余系数_1000基准 摩擦_N 剩余_N 回代_N 常系数拟合_N',
          ((u,r,b['re'],b['cf'],b['cr'],b['cr']*1.025,b['rf'],b['rr'],b['r'],drag(u,LM,DM,True)['r'])
           for u,r in zip(SPEEDS,TRIAL) for b in [drag(u,LM,DM)]))
    table(output/'02_画册曲线读数.csv','PDF页 型号 航速_kn 曲线 横坐标像素_相对裁框 推力_kgf 推力_N 横轴值_依曲线单位',
          ((p['page'],name,key[1],'转速_rpm' if key[0]=='n' else '输入功率_W',px,t,t*G,x)
           for name,p in RAW.items() for key in ('n3','n5','p3','p5')
           for px,t,x in zip(p[key],*digitized(name,key))))
    rows=[]
    checks=[]
    for i in range(25,111):
        u=i/20
        if not 1<=u*sqrt(LM/length)<=5:
            continue
        b=drag(u,length)
        b['fixed']=drag(u,length,fixed=True)['r']
        b['target']=b['r']*(1+margin/100)
        rows.append(b)
        for name in RAW:
            for m in sorted({0,margin}):
                t=b['r']*(1+m/100)
                q=match(name,u,t)
                note='无正向数据' if q is None else ('3或5节读图' if u in (3,5) else '3至5节插值')
                state='无数据' if not q else ('初筛通过' if q['ok'] else '超限或超出读图区间')
                q=q or {}
                checks.append([u,name,m,t,t/G,q.get('p'),q.get('n'),q.get('capp'),
                               q.get('capn'),q.get('cap'),q.get('gap'),note,state])
    table(output/'03_阻力分解.csv','航速_kn 流速_m每秒 母型对应航速_kn Re Cf Cr 摩擦_N 剩余_N 总阻力_N 有效功率_W 示例效率法_W 常系数对照_N 含余量推力_N',
          [b.values() for b in rows])
    table(output/'04_推进匹配.csv','航速_kn 型号 余量_pct 要求_N 要求_kgf 所需输入_W 所需转速_rpm 功率约束或图界_N 转速约束或图界_N 共同可用_N 差额_N 数据来源 判别',checks)
    table(output/'05_艇长敏感性.csv','艇长_m 几何排水_kg 湿面积_m2 3kn阻力_N 4kn阻力_N 4kn含余量_N TZ1050余量_N TZ1050S余量_N',
          ([l,hull(l)[1]*RHO,hull(l)[0],drag(3,l)['r'],drag(4,l)['r'],t,
             *[match(n,4,t)['gap'] for n in RAW]] for l in [i/20 for i in range(50,71)]
           for t in [drag(4,l)['r']*(1+margin/100)]))
    summary=dict(length=length,margin=margin,area=area,mass=volume*RHO,parts=parts,
                 cr=CR_FIT,sm=SM,results={n:[crossing(n,length,m) for m in [0,margin]] for n in RAW})
    print(json.dumps(summary,ensure_ascii=False,indent=2))
    for b in rows:
        if b['u'] in (2,2.5,3,4):
            print(b)
            for name in RAW:
                if b['u']>=3:
                    print(name,match(name,b['u'],b['r']),match(name,b['u'],b['target']))
    return output,summary,rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--length',type=float,default=3.10)
    parser.add_argument('--margin',type=float,default=15)
    args=parser.parse_args()
    run(args.length,args.margin)
