from model import *
from PIL import Image,ImageDraw,ImageFont
N='#10334b';T='#007e82';O='#bd581c';G='#536e83';gray='#d9e5ec';bl='#bee2fa';te='#abe1d7';gold='#ffda93'
def start(w,h):
 global im,d
 im=Image.new('RGB',(w,h),'white');d=ImageDraw.Draw(im)
def tx(x,y,s,n=32,col=N,an='mm',bold=False):
 d.text((x,y),str(s),font=ImageFont.truetype('C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc',n),fill=col,anchor=an)
def line(p,col=N,w=3):d.line(p,fill=col,width=w)
def rect(p,fill,ol=N,w=3):d.rectangle(p,fill,ol,w)
def save(s,w=920):
 im.save(s+'.png');im.resize((w,round(im.height*w/im.width))).save(s+'s.png')
ver='R7.5'

start(2400,1140)
tx(95,68,ver+'    纵剖与电池布置',44,N,'lm',True)
tx(2290,68,'站位 s 自艏向后  /  mm',32,G,'rm')
X=190;Y=506
def box(s,z,w,h0,col,lab=''):
 rect((X+s,Y+z,X+s+w,Y+z+h0),col)
 if lab:tx(X+s+w/2,Y+z+h0/2,lab,29,N,'mm',True)
for s1,s2,lab in [(0,a,'艏'),(a,a+b,'中体'),(a+b,L,'艉'),(L,L+.3959,'主推')]:
 x1=X+s1*1000;x2=X+s2*1000
 line([(x1,187),(x2,187)],G)
 for r0 in (x1,x2):line([(r0,175),(r0,201)],G)
 tx((x1+x2)/2,146,lab+f' {(s2-s1)*1000:.0f}',30)
pts=[(X+i,Y-1000*Rbody(i/1000)) for i in range(round(L*1000)+1)]
d.polygon(pts+[(i,2*Y-j) for i,j in pts[::-1]],'#edf3f4',N,4)
d.rounded_rectangle((X+1000*f-250,Y-250,X+1000*h+250,Y+250),250,'#cedee7',N,4)
d.rounded_rectangle((X+1000*f-241,Y-231,X+1000*h+241,Y+231),231,'white',N,2)
for j in range(5):box(center(j)*1000-35,-racks[j],70,2*racks[j],te if j>=3 else bl,str(j+1))
box(1000*cpu-8,-220,4,440,O)
box(cpu*1000,-48,400,200,bl,'主控')
box(cpu*1000+6,-205,150,147,te,'INS')
box(a*1000+14,72,112,170,gold,'DVL')
box(a*1000+15,-172,110,134,gold,'声呐')
box(front*1000-20,165,40,20,O);box(rear*1000-35,130,70,30,O)
for z in (-237,131):box(pivot*1000-37.5,z,150,106,te,'X 舵')
box(L*1000,-117.5,395.9,235,bl,'TZ1060')
for j in range(5):
 u=260+j*380
 rect((u,868,u+343,1018),te if j>=3 else bl)
 tx(u+170,912,f'{j+1}   {types[j]}   {disks[j]} 芯',32,N,'mm',True)
 tx(u+170,974,f's = {center(j)*1000:.0f}   /   R{racks[j]}',29)
tx(120,1080,'橙色标出艏艉配重与隔板。舵翼为投影，设备按包络示意。',29,G,'lm')
line([(X+373,Y-22),(X+1133,Y-22),(X+1133,Y+22),(X+373,Y+22),(X+373,Y-22)],O,3)
tx(1100,819,'舷侧索槽投影  373～1133     /     艉蒙皮起点  1033',30,G)
save('总布置')
start(2000,780)
tx(100,52,'含安装损失的航程  /  km',37,N,'lm',True)
for j,(s0,co) in enumerate([('动力限制',T),('控制限制','#4073b1'),('模型航程',N)]):
 x=1050+300*j;line([(x,55),(x+65,55)],co,8);tx(x+85,55,s0,30,N,'lm')
xx=lambda n:155+1700*(n-2)
yy=lambda val:655-4*(val-150)
for val in range(150,276,25):
 line([(155,yy(val)),(1855,yy(val))],O if val==200 else gray,3);tx(135,yy(val),val,30,G,'rm')
for j in range(11):tx(xx(2+j/10),706,f'{2+j/10:.1f}',30,G)
for j,co in enumerate((T,'#4073b1',N)):
 p=[]
 for i in range(1001):
  n=2+i/1000;sc=scenario(n);v0=[1.852*n*ep*.81/sc[8],1.852*n*ec*.81/155,sc[-1]][j]
  if 150<=v0<=275:p.append((xx(n),yy(v0)))
 line(p,co,5 if j>=3 else 10)
x=xx(speed);y=yy(scenario()[-1]);d.ellipse((x-13,y-13,x+13,y+13),O)
tx(x+95,y+125,f'{speed} kn  /  {scenario()[-1]:.2f} km',34,O,'mm',True)
tx(1940,706,'kn',30,G)
save('航程')

start(2000,880)
tx(94,60,'阻力与航速  /  N',40,N,'lm',True)
xx=lambda n:146+(n-1)*438
yy=lambda value:753-value*3.8
for i in range(0,161,20):
 line([(146,yy(i)),(1898,yy(i))],gray,3);tx(120,yy(i),i,31,G,'rm')
for i in range(9):
 n=1+i/2;tx(xx(n),805,n,31,G)
for i,(label,col,idx) in enumerate([('裸艇',G,4),('含附体直航',T,5)]):
 x=1000+396*i;line([(x,61),(x+76,61)],col,9);tx(x+94,61,label,34,col,'lm')
 line([(xx(j/100),yy(drag(j/100)[idx])) for j in range(100,501)],col,9)
for n in [speed,4]:
 x=xx(n);r0=drag(n)[5];y=yy(r0);d.ellipse((x-12,y-12,x+12,y+12),O)
 tx(x-14,y-50,f'{n} kn   {r0:.2f} N',33,O,'rm',True)
tx(1955,805,'kn',29,G)
save('阻力')

