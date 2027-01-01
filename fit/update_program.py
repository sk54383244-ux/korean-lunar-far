"""Step 4. Write the fitted numbers into korean_lunar_far.py."""
import pickle
import numpy as np
from common import *
S=pickle.load(open(BUILD/"sun.pkl","rb"));M=pickle.load(open(BUILD/"moon.pkl","rb"));q=np.load(BUILD/"precession.npz")
r=lambda v,n: [float(f'{x:.{n}g}') for x in np.ravel(v)]
def tb(name,rows,per=1):
    o=name+' = (\n'; rows=[repr(tuple(x)) for x in rows]
    for i in range(0,len(rows),per): o+='    '+', '.join(rows[i:i+per])+',\n'
    return o+')\n'
c='# BEGIN COEFFICIENTS (written by fit/update_program.py)\n'
c+='# Eccentricity/perihelion series of Berger (1978): amplitude, rate (deg/century), phase (deg)\n'+tb('BERGER',[(float(a),round(float(b),9),float(p)) for a,b,p in zip(A,R,PH)],2)
co=q['co']; c+='# General precession in longitude, fitted to Vondrak et al. (2011, 2012), degrees\n'
c+='PREC_CONST, PREC_RATE = %r, %r\n'%tuple(r(co[:2],14))+'PREC_TAPER = %r\n'%(tuple(r(co[2:8],10)),)
c+=tb('PREC_WAVES',[(round(float(m),9),)+tuple(r(co[8+2*i:10+2*i],10)) for i,m in enumerate(q['rate'])],2)
c+='# Sun: mean-longitude corrections (deg), then h/k corrections\n'
c+='SUN_A = %r\nSUN_H = %r\nSUN_K = %r\nSUN_MOON = %r\n'%tuple(tuple(r(S[x],12)) for x in('A','H','K','fix'))
t=sorted(S['terms'],key=lambda a:-np.hypot(a[1],a[2])); c+='# rate (deg/century), sin, cos (deg)\n'+tb('SUN_WAVES',[(round(float(a),6),round(float(b),9),round(float(d),9)) for a,b,d in t],2)
c+='# New moon: mean time (days), anomaly (deg), latitude argument (deg)\n'
c+='MOON_P = %r\nMOON_M = %r\nMOON_F = %r\nMOON_AM = %r\nMOON_BM = %r\n'%tuple(tuple(r(M[x],13)) for x in('P','aM','aF','am','bm'))
c+='# (sun anomaly, moon anomaly, 2F multiples), days\n'+tb('MOON_MAIN',[z+(round(float(a),9),) for z,a in sorted(M['terms'],key=lambda a:-abs(a[1]))],3)
f=[x for x in M['free'] if np.hypot(x[2],x[3])*86400>.3]; f.sort(key=lambda x:-np.hypot(x[2],x[3]))
c+='# multiple of moon anomaly, rate (deg/lunation), sin, cos (days)\n'+tb('MOON_WAVES',[(j,round(float(a),8),round(float(b),9),round(float(d),9)) for j,a,b,d in f],2)
c+='# END COEFFICIENTS\n'
p=ROOT/'korean_lunar_far.py'; s=p.read_text(encoding='utf-8'); i,j=s.index('# BEGIN COEFFICIENTS'),s.index('# END COEFFICIENTS\n')+len('# END COEFFICIENTS\n')
p.write_text(s[:i]+c+s[j:],encoding='utf-8'); print('program updated')
