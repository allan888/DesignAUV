from pathlib import Path
from csv import reader
from collections import Counter
from math import dist
def data(file):
 with open(file+'.csv',encoding='utf-8-sig') as f:return list(reader(f))[1:]
cells=data('电芯坐标')
count=Counter(r[2] for r in cells)
assert count=={'动力':840,'控制':992}
for i,rad in enumerate([167,215,219,219,219],1):
 disk=[tuple(map(float,r[4:6]))for r in cells if int(r[0])==i]
 assert min(dist(p,w) for k,p in enumerate(disk) for w in disk[:k])>18.8999
 assert max(dist(p,(0,0))+9.15 for p in disk)<rad
weights=data('质量矩')
displaced=data('排水')
assert abs(sum(float(r[1])for r in weights)-sum(float(r[4])for r in displaced))<1e-6
assert abs(sum(float(r[4])for r in weights)-sum(float(r[2])*float(r[4])for r in displaced))<1e-5
valid=[]
for r in data('性能'):
 n=float(r[0])
 if n>3:break
 hours=min(840*3.7*2.2*.81/float(r[8]),992*3.7*2.2*.81/155)
 assert abs(hours*n*1.852-float(r[9]))<1e-6
 if hours*n*1.852>=200:valid.append(n)
print(count,valid)
assert 2.64 in valid and 2.66 in valid
assert Path('AUV-X75.dxf').read_text().count('CIRCLE')==1842
from math import isclose
for n,F,raw,P,Perr,D,Derr in (list(map(float,row)) for row in data('安装与航程')):
 if n==2.64:
  for error,w in [(0,P),(.38,Perr)]:
   assert isclose(100+50*(F/9.80665/.95+error-3.716)/1.172,w)
  assert min(D,Derr)>200
 if n==4:assert F/9.80665/.95<10.5 and P<600
assert 2.64 in valid

