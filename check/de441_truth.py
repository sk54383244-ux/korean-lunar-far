"""Times of every new moon and major solar term in NASA JPL DE441 (years -13191 to 17188).

    python3 check/de441_truth.py /path/to/de441.bsp      -> build/truth.npz
DE441 (3.1 GB): https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de441.bsp
Apparent geocentric longitudes: light time, aberration, long-term precession and nutation (ERFA)."""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / 'check')); sys.path.insert(0, str(ROOT / 'fit'))
BUILD = ROOT / 'build'; BUILD.mkdir(exist_ok=True)

import numpy as np, erfa
from jplephem.spk import SPK
from multiprocessing import Pool
C=299792.458*86400; J0=2451545.0
def openk():
    k=SPK.open(sys.argv[1]); segs={}
    for s in k.segments: segs.setdefault((s.center,s.target),[]).append(s)
    return k,segs
K=None
def init():
    global K; K=openk()[1]
def pv(c,t,tdb,vel=False):
    tdb=np.atleast_1d(tdb); P=np.empty((3,tdb.size)); V=np.empty((3,tdb.size)); done=np.zeros(tdb.size,bool)
    for s in K[c,t]:
        m=(tdb>=s.start_jd)&(tdb<=s.end_jd)&~done
        if m.any():
            a,b=s.compute_and_differentiate(np.floor(tdb[m]),tdb[m]-np.floor(tdb[m])); P[:,m]=a;V[:,m]=b; done|=m
    assert done.all(),(tdb.min(),tdb.max())
    return P,V
def lon(p,v,M):
    u=p/np.linalg.norm(p,axis=0)+v/C
    e=np.einsum('nij,jn->ni',M,u); return np.degrees(np.arctan2(e[:,1],e[:,0]))
def both(t):
    """apparent ecliptic longitude of date (no nutation) of moon, sun; t = days from J2000 TDB"""
    jd=t+J0; M=erfa.ltecm(2000+t/365.25)
    eb,ebv=pv(0,3,jd); ee,eev=pv(3,399,jd); E=eb+ee; Ev=ebv+eev
    s=pv(0,10,jd)[0]; tau=np.linalg.norm(s-E,axis=0)/C; s=pv(0,10,jd-tau)[0]
    mm=pv(3,301,jd)[0]; tau=np.linalg.norm(mm-ee,axis=0)/C
    mo=pv(0,3,jd-tau)[0]+pv(3,301,jd-tau)[0]
    return lon(mo-E,Ev,M),lon(s-E,Ev,M)
def sunlon(t,nut=True):
    jd=t+J0; M=erfa.ltecm(2000+t/365.25)
    eb,ebv=pv(0,3,jd); ee,eev=pv(3,399,jd); E=eb+ee
    s=pv(0,10,jd)[0]; tau=np.linalg.norm(s-E,axis=0)/C; s=pv(0,10,jd-tau)[0]
    L=lon(s-E,ebv+eev,M)
    return L+np.degrees(erfa.nut00a(jd,0.)[0]) if nut else L
W=lambda a:(a+180)%360-180
def moons(k):
    k=np.asarray(k,float); u=k/1236.85
    t=5.09765+29.530588853*k+.0001337*u*u-.00000015*u**3
    for i in range(14):
        a,b=both(t); d=W(a-b)/12.19; t=t-d
    assert abs(d).max()<2e-6,abs(d).max(); return t
def terms(j): # j-th multiple of 30 deg; j=0 -> spring equinox 2000
    j=np.asarray(j,float); t=79.3+30.436849*j
    for i in range(14):
        if i in(0,6): nu=np.degrees(erfa.nut00a(t+J0,0.)[0])
        d=W(sunlon(t,False)+nu-30*j)/.98565; t=t-d
    assert abs(d).max()<2e-6,abs(d).max(); return t
def f(a): return (moons if a[0]=='m' else terms)(np.arange(a[1],a[2]))
def run(c,a,b):
    J=[(c,x,min(x+2000,b)) for x in range(a,b,2000)]
    with Pool(4,init) as p: return np.concatenate(p.map(f,J,chunksize=1))
if __name__=='__main__':
    m=run('m',-187900,187880); z=run('z',-182300,182270)
    np.savez(BUILD/'truth.npz',km=np.arange(-187900,187880),m=m,jz=np.arange(-182300,182270),z=z)
    print(m[[0,-1]]/365.25+2000,z[[0,-1]]/365.25+2000)
