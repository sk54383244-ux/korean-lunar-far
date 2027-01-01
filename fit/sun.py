"""Step 2. The Sun: 262,144 DE441 longitudes over years -11150..17150, mean motion + Kepler ellipse with
slowly changing e and perihelion + 60 waves picked from the spectrum of what is left.

    python3 fit/sun.py /path/to/de441.bsp
"""
import pickle
from multiprocessing import Pool
import numpy as np
from common import *
import de441_truth as tr
n=2**18; T=np.linspace(-131.5,151.5,n)
def f(t): return tr.sunlon(t,False)
def peaks(res,dT,num,excl,lo=0):
    """top spectral peaks: list of rates in deg/cy"""
    N=len(res); win=np.hanning(N); F=np.fft.rfft(res*win,4*N); a=abs(F)/(win.sum()/2); fr=np.arange(len(a))*360/(4*N*dT); out=[]
    a[fr<lo]=0
    for _ in range(num):
        i=int(np.argmax(a)); 
        y0,y1,y2=a[i-1:i+2] if 0<i<len(a)-1 else (0,1,0); d=.5*(y0-y2)/(y0-2*y1+y2)
        out.append(((i+d)*360/(4*N*dT),a[i])); a[max(0,i-12):i+13]=0
    return out
if __name__=='__main__':
    with Pool(4,tr.init) as p: lam=np.concatenate(p.map(f,np.array_split(T*36525,64),chunksize=1))
    P=precession(T); I=integral(T); g=np.exp(-(T/300)**2); x=T/100
    Lin=100.466457+180+35999.3728565*T; l=w(Lin)
    tb=np.c_[np.ones(n),T,I,g*x**2,g*x**3,g*x**4,g*x**5]; hb=np.c_[g,g*x,g*x**2,g*x**3]
    A=np.zeros(7);A[2]=25/3600;ti=[0,1,3,4,5,6];H=np.zeros(4);K=np.zeros(4); D=297.850192+445267.111403*T-.0018819*T*T; Mp=134.963396+477198.867505*T+.0087414*T*T
    fix=np.c_[np.sin(w(D)),np.sin(w(D-Lin+180)),np.sin(w(D+Mp)),np.sin(w(D-Mp))]; fr=[]
    h0,k0=hk(T); per=np.zeros((n,0))
    for it in range(14):
        h=h0+hb@H;k=k0+hb@K; dl=tb@A; e=np.hypot(h,k); m=l-np.arctan2(h,k)+np.pi+w(dl)
        L=Lin+P+dl+np.degrees((2*e-e**3/4)*np.sin(m)+1.25*e*e*np.sin(2*m)+13/12*e**3*np.sin(3*m)); r=wrap(lam-L)
        B=np.concatenate([tb[:,ti],2*np.degrees(hb*np.cos(l)[:,None]),-2*np.degrees(hb*np.sin(l)[:,None]),fix,per],1)
        c=solve(B,r); res=r-B@c; A[ti]+=c[:6];H+=c[6:10];K+=c[10:14]
        if it==13: print('sun:',len(fr),'waves,','rms %.3f" largest %.1f"'%(res.std()*3600,abs(res).max()*3600),flush=True)
        if it>=2 and len(fr)<60:
            new=peaks(res,T[1]-T[0],6,fr); fr+=[a for a,_ in new]
            th=w(np.outer(T,[a for a,_ in new])); per=np.c_[per,np.sin(th),np.cos(th)]
    cc=c[14+4:].reshape(-1)
    # columns blocks of 6 sin,6 cos
    terms=[]; q=0
    for b in range(0,len(fr),6):
        for j in range(6): terms.append((fr[b+j],cc[q+j],cc[q+6+j]))
        q+=12
    pickle.dump(dict(A=A,H=H,K=K,fix=c[14:18],terms=terms),open(BUILD/'sun.pkl','wb'))
