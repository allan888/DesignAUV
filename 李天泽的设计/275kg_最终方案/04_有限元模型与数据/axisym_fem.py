"""Axisymmetric linear elastic exterior-pressure FEM (mm, N, MPa).
Geometry, material, pressure and mesh passed by caller; no absolute paths or source rewriting.
Not a contact or non-axisymmetric buckling simulation.
"""
from pathlib import Path
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
def solve(section,pressure_MPa,dx,nr,profile,output_dir,*,deduction,transition):
 kind="hull"
 ro0=section['ro']; Lc=section['L']; TC=section['t']-deduction; TH=section['th']-deduction; TF=section['front_th']-deduction
 TRANS=transition; RO=ro0; BW=section['b']; RH=section['h']-deduction; NR=section['nr']
 start,end=-RO,Lc+RO;mid=Lc/2
 ss=np.arange(start,end,dx).tolist()+[start,end,mid]
 ss += [-(RO-TF),-12-TRANS,-30,-22,-12,0,22,30,Lc-30,Lc-22,Lc,Lc+12,Lc+12+TRANS,Lc+RO-TH]
 for c in np.arange(1,NR+1)*Lc/(NR+1):ss += [c-BW/2,c-BW/2+4,c,c+BW/2-4,c+BW/2]
 def profiles(s,kind):
  return profile(s,RO,TC,TH,Lc,BW,RH,NR,front_th=TF)
 E=section['E_MPa'];nu=section['nu'];p=pressure_MPa
 lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));D=np.full((4,4),lam);D[3,:]=0;D[:,3]=0
 for i in range(3):D[i,i]+=2*mu
 D[3,3]=mu
 G=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
 ss=np.unique(np.round(ss,8));ss.sort()
 pts=[];rows=[]
 for s in ss:
  ri,ro=profiles(float(s),kind)
  ids=[]
  if ro-ri<1e-8:
   ids=[len(pts)]*(nr+1);pts.append((ro,float(s)))
  else:
   for f in np.linspace(0,1,nr+1):ids.append(len(pts));pts.append((ri+f*(ro-ri),float(s)))
  rows.append(ids)
 pts=np.array(pts);elems=[]
 for a,b in zip(rows[:-1],rows[1:]):
  for j in range(nr):
   for ids in [[a[j],b[j],b[j+1]],[a[j],b[j+1],a[j+1]]]:
    if len(set(ids))<3:continue
    v=pts[ids];J=np.linalg.det(np.array([[v[1,0]-v[0,0],v[1,1]-v[0,1]],[v[2,0]-v[0,0],v[2,1]-v[0,1]]]))
    if abs(J)<1e-9:continue
    if J<0:ids=[ids[0],ids[2],ids[1]]
    elems.append(ids)
 ii=[];jj=[];vals=[];F=np.zeros(2*len(pts));info=[]
 for ids in elems:
  x=pts[ids];det=np.linalg.det(np.c_[np.ones(3),x]);A=det/2
  dr=np.array([x[1,1]-x[2,1],x[2,1]-x[0,1],x[0,1]-x[1,1]])/det
  dz=np.array([x[2,0]-x[1,0],x[0,0]-x[2,0],x[1,0]-x[0,0]])/det
  def BB(N):
   r=N@x[:,0];B=np.zeros((4,6));B[0,0::2]=dr;B[1,1::2]=dz;B[2,0::2]=N/r;B[3,0::2]=dz;B[3,1::2]=dr;return B,r
  K=np.zeros((6,6))
  for N in G:
   B,r=BB(N);K+=B.T@D@B*(2*math.pi*r*A/3)
  B,r=BB(np.array([1/3]*3));dofs=np.array([[2*i,2*i+1] for i in ids]).ravel()
  ii.extend(np.repeat(dofs,6));jj.extend(np.tile(dofs,6));vals.extend(K.ravel());info.append((ids,dofs,B,x.mean(axis=0),A))
 def edge(i,j,traction):
  a,b=pts[i],pts[j];L=np.linalg.norm(b-a)
  for idx,W in [(i,(2*a[0]+b[0])/6),(j,(a[0]+2*b[0])/6)]:F[2*idx:2*idx+2]+=2*math.pi*L*W*np.array(traction)
 for a,b in zip(rows[:-1],rows[1:]):
  i,j=a[-1],b[-1];v=pts[j]-pts[i];ell=np.linalg.norm(v)
  if ell>0:edge(i,j,-p*np.array([v[1],-v[0]])/ell)
 fix=set(2*i for i,(r,s) in enumerate(pts) if r<1e-8)
 fix.add(2*int(np.argmin(abs(pts[:,1]-mid)))+1)
 nd=2*len(pts);K=coo_matrix((vals,(ii,jj)),shape=(nd,nd)).tocsr();free=np.setdiff1d(np.arange(nd),list(fix));u=np.zeros(nd);u[free]=spsolve(K[free][:,free],F[free])
 stress=[];cent=[]
 for ids,dofs,B,c,A in info:
  st=D@B@u[dofs];vm=math.sqrt(.5*((st[0]-st[1])**2+(st[1]-st[2])**2+(st[2]-st[0])**2)+3*st[3]**2);stress.append(vm);cent.append(c)
 stress=np.array(stress);cent=np.array(cent);imax=stress.argmax();out=dict(kind=kind,transition=TRANS,t=TC,th=TH,dx=dx,nr=nr,nodes=len(pts),elements=len(elems),peak_vm=float(stress[imax]),peak_r=float(cent[imax,0]),peak_s=float(cent[imax,1]),max_disp=float(np.max(np.linalg.norm(u.reshape(-1,2),axis=1))),net_axial_load=float(F[1::2].sum()))
 if kind=='hull':
  for name,mask in [('cylinder_mid',(cent[:,1]>.1*Lc)&(cent[:,1]<.9*Lc)&(cent[:,0]<RO-TC+3)),('head',(cent[:,1]<-32)|(cent[:,1]>Lc+32)),('joint',((cent[:,1]>=-32)&(cent[:,1]<32))|((cent[:,1]>Lc-32)&(cent[:,1]<=Lc+32)))]:out[name+'_max']=float(stress[mask].max()) if mask.any() else None
  np.savez_compressed(output_dir/f'fem_{dx}_{nr}.npz',points=pts,elements=np.array(elems),displacement=u,stress=stress,centroids=cent)
 return out
