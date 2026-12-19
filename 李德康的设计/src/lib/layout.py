"""3100 mm AUV 纵向电芯排布。无第三方依赖。单位 mm，舱段自艏向艉 s=-X。"""
from math import sqrt,hypot,pi
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv
ROOT=Path(__file__).parent.resolve()
PITCH=19.5
D,H=18.3,65.2
ID,BORE,OD=370,366,400
TRAY=356
STEP=78
F,A=750,2250
# 2 mm 盘间间隙由相邻两端各 1 mm 组成。盘体长度 76。
LAYERS=[(g+str(j+1),s+(j+.5)*STEP) for g,s in [('C',780),('P',1830)] for j in range(5)]
# 名称、中文名、距艏尖 s 的中心坐标、Y、Z、长、宽、高，括号内均为预留包络。
BOXES=[
 ('MAIN','主控',1600,0,0,400,200,200),
 ('INS','惯导',1295,-67,0,150,145,147),
 ('DCDC-H','动力稳压器预留',1600,130,0,360,50,130),
 ('DCDC-L','控制稳压器预留',1600,-130,0,360,50,130),
 ('BMS-C','控制组管理预留',1505,0,130,170,140,46),
 ('BMS-P','动力组管理预留',1695,0,130,170,140,46),
 ('DRV','推进驱动器预留',1295,-40,118,90,90,70),
 ('WIRE','上部线槽预留',1500,0,-155,660,60,20)]
SONAR=('SONAR','侧扫电子舱',1295,78,0,134,110)
DVL=(475,0,155,112,170)
# 扫描六角点阵，以左右对称为准，奇数行含 Y=0，偶数行跨越中心线。
def points(p=PITCH):
    allpts=[]
    for j in range(-12,13):
        row=[]
        for i in range(-12,13):
            y=(i+.5*(j%2==0))*p
            z=j*p*sqrt(3)/2
            if hypot(y,z)+D/2<=174:
                row.append((j,y,z))
        allpts.extend(row[::(-1 if j%2 else 1)])
    return allpts,[(j,y,z) for j,y,z in allpts if not ((j==0 and abs(y)<2*p) or (abs(j)==1 and y==0))]
RAW,CELLS=points()
RAD=max(hypot(y,z) for _,y,z in CELLS)+D/2
INNER=min(hypot(y,z) for _,y,z in CELLS)-D/2
def table(name,head,rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp);w.writerow(head.split())
        for row in rows:w.writerow([round(v,6) if isinstance(v,float) else v for v in row])

def records():
    for name,s in LAYERS:
        k=128 if name[0]=='C' else 16
        for i,(j,y,z) in enumerate(CELLS):
            yield (f'{name}-{i+1:03d}',name,j,s,-s,y,z,D,H,45.5,
                   (int(name[1])-1)*(256//k)+i//k+1,i%k+1)

def verify():
    assert len(RAW)==262 and len(CELLS)==256
    assert len({(y,z) for j,y,z in CELLS})==256
    assert all((-j,-y,-z) in CELLS for j,y,z in CELLS)
    gap=min(hypot(y-Y,z-Z) for (_,y,z),(_,Y,Z) in combinations(CELLS,2))-D
    assert gap>1.19 and RAD<=174 and INNER>=16
    assert BORE>=TRAY+10 and ID>=BORE+4
    assert min(s for _,s in LAYERS)-38>=F+30
    assert max(s for _,s in LAYERS)+38<=A-30
    for (_,a),(_,b) in combinations(LAYERS,2):
        assert abs(a-b)>=78
    assert H+2*5.4<=76.00001
    for group,k in [('C',128),('P',16)]:
        series=Counter(r[-2] for r in records() if r[1][0]==group)
        assert len(series)==1280//k and set(series.values())=={k}
        assert len({r[-2:] for r in records() if r[1][0]==group})==1280
    for name,_,s,y,z,l,w,h in BOXES:
        assert hypot(abs(y)+w/2,abs(z)+h/2)<=BORE/2-5
        assert s-l/2>=1170 and s+l/2<=1830
        for _,c in LAYERS:
            assert abs(s-c)>=l/2+38
    for a,b in combinations(BOXES,2):
        assert any(abs(a[i]-b[i])>=(a[i+3]+b[i+3])/2 for i in range(2,5))
    _,_,s,y,z,l,d=SONAR
    assert hypot(y,z)+d/2<=BORE/2-5 and s-l/2>=1170 and s+l/2<=1830
    for name,_,x,Y,Z,L,W,B in BOXES:
        if abs(s-x)<(l+L)/2:
            assert hypot(max(0,abs(y-Y)-W/2),max(0,abs(z-Z)-B/2))>=d/2
    bow=210*500/260;tail=3100-440*500/260
    assert bow<=DVL[0]-56 and DVL[0]+56<F-OD/2 and hypot(56,240)<250
    assert bow<F<A<=tail and A+OD/2<3100
    # 后封头只进入去流段前 196.2 mm，型值表半径随 s 递减，取末站前一个更小的母型半径作保守下限。
    assert A+OD/2<3100-308*500/260 and 115.785*500/260>OD/2
    print('通过。单盘行数',sorted(Counter(j for j,y,z in CELLS).items()))
    print('外包半径',RAD,'中心空孔半径',INNER,'节间最小净隙',gap)
    print('最大设备包络半径',max(hypot(abs(y)+w/2,abs(z)+h/2) for _,_,s,y,z,l,w,h in BOXES))
    print('电池盘体总体积 L',10*pi*(TRAY/2)**2*76/1e6,'分配段 L',pi*(TRAY/2)**2*780/1e6)
    print('两组电芯重心 s',sum(s for _,s in LAYERS)/10)

def main():
    verify()
    table('电芯坐标_2560节.csv','电芯ID 盘号 行号 距艏s_mm X_mm Y_mm Z_mm 直径mm 长度mm 质量g 组内串号建议 并联序号建议',records())
    table('分盘尺寸与重心.csv','盘号 前界s_mm 盘中心s_mm 后界s_mm 重心X_mm 重心Y_mm 重心Z_mm 芯数 电气分组 裸芯kg',
          ((n,c-38,c,c+38,-c,0,0,256,'2S128P' if n[0]=='C' else '16S16P',256*.0455) for n,c in LAYERS))
    table('设备包络.csv','代号 名称 前界s_mm 后界s_mm X_mm Y_mm Z_mm 长mm 宽mm 高mm 包络径向上限mm',
          [(n,k,s-l/2,s+l/2,-s,y,z,l,w,h,hypot(abs(y)+w/2,abs(z)+h/2)) for n,k,s,y,z,l,w,h in BOXES]+
          [['SONAR','声呐电子舱_轴向圆柱',1228,1362,-1295,78,0,134,110,110,133],
           ['DVL','舱外_竖向圆柱',419,531,-475,0,155,112,112,170,hypot(56,240)]])
if __name__=='__main__':main()
