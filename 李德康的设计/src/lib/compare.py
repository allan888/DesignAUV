"""以基线 3100 mm 艇体作几何比选。python compare.py"""
import sys, csv
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import pi, sqrt, hypot, floor, ceil
import layout as old
from layout import CELLS,H,D,table
ROOT=Path(__file__).resolve().parent
old.ROOT=ROOT

def upper(p=19.5,r=175-18.3/2):
    # 任意错排平移均可对称归入 [0,h/2]。分段取各行最宽弦的和作保守上界。
    h=p*sqrt(3)/2
    def f(i):
        s=0
        for j in range(-12,13):
            z=min(abs(j*h+i/1000),abs(j*h+(i+1)/1000))
            if z<=r:s+=1+floor(2*sqrt(r*r-z*z)/p+1e-10)
        return s
    return max(f(i) for i in range(ceil(500*h)))

def sub(n):
    # 同半径处成对剔除，使任意盘的重心都在轴线上。
    base=CELLS
    if n==320:
        base=[]
        for j in range(-13,14):
            row=[]
            for i in range(-15,16):
                y=(i+0.5*(j%2==0))*19.5;z=j*19.5*sqrt(3)/2
                if hypot(y,z)>25:row.append((j,y,z))
            base.extend(row[::(-1 if j%2 else 1)])
    pairs=sorted([(y*y+z*z,j,y,z) for j,y,z in base if z>0 or (z==0 and y>0)])
    keep=set()
    for _,j,y,z in pairs[:n//2]:
        keep.update([(j,y,z),(-j,-y,-z)])
    return [c for c in base if c in keep]

def geometry(key):
    if key=='A':
        F,A=800,2200
        layers=[('C1',725,128,133),('C2',803,128,133)]+[
            ('C'+str(i+3),911+78*i,256,178) for i in range(4)]+[
            ('P'+str(i+1),1883+78*i,256,178) for i in range(4)]+[
            ('P5',2225,192,158),('P6',2303,64,99)]
        boxes=[(n,k,x+14,y,z,l,w,h) for n,k,x,y,z,l,w,h in old.BOXES]
        sonar=(1309,78,0)
    elif key=='B':
        F,A=830,2170
        layers=[(g+str(i+1),s+39+78*i,256,178) for g,s in [('C',870),('P',1750)] for i in range(5)]
        boxes=[(n,k,x-100,y,z,l,w,h) for n,k,x,y,z,l,w,h in old.BOXES if n not in ('INS','DRV','WIRE')]
        boxes += [('INS','惯导',765,0,0,150,145,147),('DRV','驱动预留',2225,-66,0,90,90,70),
                  ('WIRE','线槽',1505,0,-155,490,60,20)]
        sonar=(2237,46,0)
    elif key in ('C','D'):
        if key=='C':
            F,A=828,2172
            start,end=858,1830
            boxes=old.BOXES
            sonar=(1295,78,0)
        else:
            F,A=908,2092
            start,end=948,1750
            _,_,_,boxes,sonar=geometry('B')
            boxes=[(n,k,x+(78 if n=='INS' else -78 if n=='DRV' else 0),y,z,l,w,h)
                   for n,k,x,y,z,l,w,h in boxes]
            sonar=(2159,46,0)
        layers=[(g+str(i+1),s+39+78*i,320,198) for g,s in [('C',start),('P',end)] for i in range(4)]
    else:raise ValueError(key)
    return F,A,layers,boxes,sonar

def records(layers):
    first={'C':1,'P':1}
    for name,s,n,r in layers:
        g=name[0];k=128 if g=='C' else 16
        if n==320 and g=='C':
            # 相邻两盘组成 5S128P，每盘提供每个串位中的 64 个并联编号。
            a=int(name[1])-1
            for i,(_,y,z) in enumerate(sub(n)):
                yield (f'{name}-{i+1:03d}',name,s,-s,y,z,5*(a//2)+i//64+1,64*(a%2)+i%64+1)
            continue
        assert n%k==0
        for i,(_,y,z) in enumerate(sub(n)):
            yield (f'{name}-{i+1:03d}',name,s,-s,y,z,first[g]+i//k,i%k+1)
        first[g]+=n//k

def validate(key):
    F,A,ls,bs,so=geometry(key)
    ri=205 if key in 'CD' else 185
    result=[]
    def envelope(code,x1,x2,r):
        d=max(F-x1,x2-A,0)
        gap=ri-hypot(d,r)
        assert gap>=5,(code,gap)
        if x2>=F and x1<=A:assert r<=ri-7
        result.append((code,x1,x2,r,d,gap))
    assert 550<=F-ri-15 and A+ri+15<=2450
    for name,s,n,r in ls:
        pts=sub(n)
        assert len(pts)==n and all((-j,-y,-z) in pts for j,y,z in pts)
        assert min(hypot(y,z)-D/2 for _,y,z in pts)>=16
        assert max(hypot(y,z)+D/2 for _,y,z in pts)<=r-3
        assert min(hypot(y-a,z-b) for (_,y,z),(_,a,b) in combinations(pts,2))>=19.5-1e-8
        envelope(name,s-38,s+38,r)
    for left,right in zip(ls,ls[1:]):assert right[1]-left[1]>=78
    for n,_,s,y,z,l,w,h in bs:
        envelope(n,s-l/2,s+l/2,hypot(abs(y)+w/2,abs(z)+h/2))
        for _,c,_,_ in ls:assert abs(s-c)>=l/2+38
    for a,b in combinations(bs,2):
        assert any(abs(a[i]-b[i])>=(a[i+3]+b[i+3])/2 for i in range(2,5))
    s,y,z=so
    envelope('SONAR',s-67,s+67,hypot(y,z)+55)
    for _,c,_,_ in ls: assert abs(s-c)>=67+38
    for _,_,x,Y,Z,l,w,h in bs:
        if abs(s-x)<67+l/2:assert hypot(max(0,abs(y-Y)-w/2),max(0,abs(z-Z)-h/2))>=55
    pts=list(records(ls))
    for g,k in [('C',128),('P',16)]:
        a=[row for row in pts if row[1][0]==g]
        assert len(a)==1280 and len(set(t[-2:] for t in a))==1280 and set(Counter(t[-2] for t in a).values())=={k}
        print(key,g,'center s',sum(t[2] for t in a)/1280)
    print(key,'head clearances',[(x[0],round(x[-1],3)) for x in result if x[4]>0])
    table(key+'_电芯坐标.csv','ID 盘号 s_mm X_mm Y_mm Z_mm 串号建议 并号建议',pts)
    table(key+'_包络校核.csv','代号 起点s_mm 终点s_mm 最大半径mm 进入封头深度mm 至假设内壁最小距离mm',result)
    table(key+'_分盘.csv','盘号 s中心mm 前界mm 后界mm 外径mm 电芯数 串数 并数 裸电芯质量kg',
          [(code,x,x-38,x+38,r*2,n,n//k,k,round(.0455*n,4)) for code,x,n,r in ls for k in [(64 if n==320 else 128) if code[0]=='C' else 16]])
    table(key+'_设备.csv','部件 名称 s中心mm Y_mm Z_mm 长mm 宽mm 高mm',bs+[('SONAR','声呐轴向圆柱',*so,134,110,110)])
if __name__=='__main__':
    print('每盘上界',upper(), '九盘上界',9*upper())
    for k in 'ABCD':validate(k)
