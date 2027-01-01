"""Step 3. 375,780 DE441 new moons. The secular terms are fixed from theory: tides -25.94"/cy^2 and the part driven
by the Earth's changing eccentricity; the rest is fitted, and every fitted drift is damped by exp(-(T/300)^2)
so that it cannot run away outside the fitted years."""
import pickle
import numpy as np
from common import *
d=np.load(BUILD/'truth.npz'); k=d['km'].astype(float); y=d['m']; n=len(k)
S=pickle.load(open(BUILD/'sun.pkl','rb'))
T=(5.09765+29.530588853*k)/36525; g=np.exp(-(T/300)**2); x=T/100; I=integral(T)
sb=np.c_[np.ones(n),T,x**2,I]+0; sb=np.c_[sb,np.stack([g*x**i for i in range(2,8)],1)]; ns=sb.shape[1]
h,kk=hk(T); hb=np.c_[g,g*x,g*x**2,g*x**3]; h=h+hb@S['H']; kk=kk+hb@S['K']; e=np.hypot(h,kk); E=e/np.interp(0,T,e); pi=np.arctan2(h,kk)
TID=25.53e4/86400; am=np.zeros(8); bm=np.zeros(8); gm=np.c_[g,g*x,g*x**2,g*x**3]; tp=np.c_[g*x,g*x**2,g*x**3,g*x**4,g*x**5,g*x**6,E**2-1,E**4-1]
aM=np.zeros(ns);aM[0]=201.5643;aF=np.zeros(ns);aF[0]=160.7108
lM=385.81693528*k; lF=390.67050284*k
base=29.530588853*k+5.09765
P=np.zeros(ns); P[2]=TID; P[3]=18570/86400; aM[2],aM[3]=2.58,-15.0; aF[2],aF[3]=3.06,2.76; fx=[2,3]; sf=np.delete(sb,fx,1); nf=ns-2; up=lambda v,c:np.insert(c,[2,2],0.)+v
combos=[(i,j,l) for i in range(-4,5) for j in range(0,7) for l in range(-3,4) if abs(i)+j+2*abs(l)<=7 and ((j>0) or (j==0 and l>0) or (j==0 and l==0 and i>0))]
init={(1,0,0):.17241,(0,1,0):-.4072,(0,2,0):.01608,(0,0,1):.01039,(-1,1,0):.00739,(1,1,0):-.00514,(2,0,0):.00208}
amp={c:init.get(c,0.) for c in combos}; act=list(init)
per=np.zeros((n,0)); free=[]; cf=np.zeros(0)
def args():
    tt=base+sb@P; M=w(100.466457+35999.3728565*tt/36525)-pi
    return M,w(lM+sb@aM),w(lF+sb@aF)
def cols(M,Mp,F,cs): return np.stack([E**abs(i)*np.sin(i*M+j*Mp+2*l*F) for i,j,l in cs],1)
cset=act; prev=None
for it in range(26):
    M,Mp,F=args(); B=cols(M,Mp,F,cset); a=np.array([amp[c] for c in cset])
    mod=base+sb@P+(tp@am)*np.sin(Mp)+(gm@bm[:4])*np.sin(M)+(gm@bm[4:])*np.cos(M)+B@a+(per@cf if len(cf) else 0); r=y-mod
    dM=sum(amp[c]*c[1]*E**abs(c[0])*np.cos(c[0]*M+c[1]*Mp+2*c[2]*F) for c in init)*np.pi/180
    dF=sum(amp[c]*2*c[2]*E**abs(c[0])*np.cos(c[0]*M+c[1]*Mp+2*c[2]*F) for c in cset if c[2])*np.pi/180
    X=np.concatenate([sf,B,dM[:,None]*sf,dF[:,None]*sf,np.sin(Mp)[:,None]*tp,np.sin(M)[:,None]*gm,np.cos(M)[:,None]*gm,per],1); c=solve(X,r); res=r-X@c
    o=nf; P=up(P,c[:o])
    for z,cc in zip(cset,c[o:o+len(cset)]): amp[z]+=cc
    o+=len(cset); aM=up(aM,c[o:o+nf]); aF=up(aF,c[o+nf:o+2*nf]); am+=c[o+2*nf:o+2*nf+8]; bm+=c[o+2*nf+8:o+2*nf+16]; cf=cf+c[o+2*nf+16:] if len(cf) else cf
    if it%3==0 or it>23: it>24 and print('moon:',len(cset),len(free),'rms %.2fs max %.1fs'%(res.std()*86400,abs(res).max()*86400),flush=True)
    if it==4: cset=combos
    if it==8:
        keep=[z for z in combos if abs(amp[z])*86400>.8]; cset=keep
    if 9<=it<24 and len(free)<70:
        # free lines, carried on j*M' (j=0,1,2)
        best=[]
        for j in(0,1,2):
            ph=np.exp(-1j*j*Mp); N=n; win=np.hanning(N)
            Fq=np.fft.fft(res*ph*win,2*N); A=abs(Fq)/(win.sum()/2); fr=np.fft.fftfreq(2*N)*360
            if j==0: A[fr<0]=0
            for _ in range(5):
                i0=int(np.argmax(A)); y0,y1,y2=A[i0-1],A[i0],A[(i0+1)%len(A)]; dd=.5*(y0-y2)/(y0-2*y1+y2)
                best.append((A[i0],j,fr[i0]+dd*360/(2*N))); A[max(0,i0-6):i0+7]=0
        best.sort(reverse=True); new=[(b[1],b[2]) for b in best[:5]]
        for j,f in new:
            th=j*Mp+w(f*k); per=np.c_[per,np.sin(th),np.cos(th)]; free.append((j,f))
        cf=np.concatenate([cf,np.zeros(2*len(new))])
pickle.dump(dict(P=P,am=am,bm=bm,aM=aM,aF=aF,terms=[(z,amp[z]) for z in cset],free=[(j,f,s,c_) for (j,f),s,c_ in zip(free,cf[::2],cf[1::2])]),open(BUILD/'moon.pkl','wb'))
