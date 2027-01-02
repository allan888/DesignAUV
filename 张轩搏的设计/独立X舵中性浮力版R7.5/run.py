from model import *
import cad
coords=[[j+1,i+1,ty,-1000*center(j),y,z,hypot(y,z)+9.15] for j in range(5) for i,(ty,y,z) in enumerate(cells(j))]
emit('电芯坐标','盘 序号 组 Xmm Ymm Zmm 外缘mm',coords)
emit('质量矩','项目 kg Xmm Zmm mX mZ',[[t,m,-x*1000,z*1000,-m*x*1000,m*z*1000] for t,m,x,z in rows])
emit('排水','部位 L Xmm Zmm kg',[[t,1000*u,-x*1000,z*1000,rho*u] for t,u,x,z in floatrows])
emit('母型','kn N Cf Cr',[[n,w,cf(2.34,n),rc]for n,w,rc in zip(nm,rm,cr)])
emit('性能','kn 母型kn Cf Cr 裸艇N 直航N 有效W 含抗滚N 推进W 航程km 原30mm舵座km',[drag(i/100)+scenario(i/100)[7:]+[scenario(i/100,add=appendages(i/100,seat_width=.030)[-1]/drag(i/100)[4])[-1]] for i in range(200,401)])
emit('型线','站位mm 半径mm',[[i,1000*Rbody(i/1000)]for i in range(1434)])
emit('敏感性','kn 附体比 扰矩Nm 功率倍率 控制W 能量倍率 逆流kn 推力N 推进W 航程km',[scenario(**x) for x in [{},dict(add=appendages(speed,seat_width=.030)[-1]/drag(speed)[4]),dict(ctrl=160),dict(scale=1.05),dict(current=.1),dict(roll=4)]])
emit('筒壁厚度','名义mm 有效mm 应力MPa 屈服MPa 理想MPa 交互MPa 六成折减MPa 比19mm增重kg',[check(t)for t in [17,17.4,18,18.2]])
for j in range(5):
 assert max(row[-1]for row in coords if row[0]==j+1)<racks[j]<min(222,sqrt(241**2-max(0,170-70*j)**2))
assert sum(row[2]=='动力'for row in coords)==840 and len(coords)==1832
assert min(rows[-1][1],rows[-2][1])>0 and abs(G-B)<1e-8 and ZG>Z and abs(sum(i[1]for i in rows)-disp)<1e-7
assert scenario(err=.38,ctrl=158)[-1]>200 and scenario(4)[8]<1500 and check(17.4)[5]>pd
print(M,rows[-2:],G,ZG,Z,scenario(),scenario(add=appendages(speed,seat_width=.030)[-1]/drag(speed)[4]),scenario(4),scenario(err=.38,ctrl=158))

emit('推进器曲线','输入W 2kn_kgf 3kn_kgf 4kn_kgf',zip(kw,t2,t3,t4))
emit('安装与航程','kn 需推N 无损W 安装损失5%W 再加0.38kgf_W 控制155W航程km 联合不利158W航程km',[[n,scenario(n)[7],scenario(n,loss=0)[8],scenario(n)[8],scenario(n,err=.38)[8],scenario(n)[9],scenario(n,err=.38,ctrl=158)[9]]for n in [i/100 for i in range(200,401)]])
emit('抗滚','持续扰矩Nm 被动平衡角deg 估算舵角deg 推进W 航程km',[[t,degrees(asin(t/(M*g*(ZG-Z)))),degrees(t/(4*.26*q(speed)*.85**2*.0225*pi/2)),*scenario(roll=t)[8:]]for t in [0,1,2,3,4]])
# 与前版区分换机、缩艏和安装损失对功率的影响
oldT=38.11407722451679
emit('同工况对比','艇体 主推 kn 含抗滚阻力N 无损输入W 计5%损失输入W',[[hullname,name,speed,t,fun(t),fun(t/.95)] for hullname,t in [('R7.4',oldT),('R7.5',scenario()[7])] for name,fun in [('TZ1050S',lambda z:z/g*40),('TZ1060',lambda z:motor(speed,z))]])
