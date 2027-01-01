"""The earlier formula (Meeus-type series), kept for comparison."""
import numpy as np
def S(d): return np.sin(np.radians(d%360))
W=lambda a:(a+180)%360-180
def N(k):
    k=np.asarray(k,float);u=k/1236.85;E=1-.002516*u-.0000074*u*u
    P=5.09765+29.530588853*k+.0001337*u*u-.00000015*u**3+.00000000073*u**4
    m=2.5534+29.1053567*k-.0000014*u*u
    p=201.5643+385.81693528*k+.0107582*u*u+.00001238*u**3-.000000058*u**4
    f=160.7108+390.67050284*k-.0016118*u*u-.00000227*u**3+.000000011*u**4
    return P-.4072*S(p)+.17241*E*S(m)+.01608*S(2*p)+.01039*S(2*f)+.00739*E*S(p-m)-.00514*E*S(p+m)+.00208*E*E*S(2*m)-.00111*S(p-2*f)-.00057*S(p+2*f)+.00056*E*S(2*p+m)-.00042*S(3*p)+.00042*E*S(m+2*f)+.00038*E*S(m-2*f)-.00024*E*S(2*p-m)
def lam(t):
    T=t/36525; M=357.52911+35999.05029*T-.0001537*T*T
    L=280.46646+36000.76983*T+.0003032*T*T
    C=(1.914602-.004817*T-.000014*T*T)*S(M)+(.019993-.000101*T)*S(2*M)+.000289*S(3*M)
    return L+C-.00569-.00478*S(125.04-1934.136*T)
def Z(j,guess):
    t=guess.copy()
    for _ in range(12): t-=W(lam(t)-30*j)/.9856
    return t
def dT(t): return (-20+32*((2000+t/365.2425-1820)/100)**2)/86400
day=lambda t: np.floor(t+.875-dT(t)).astype(int)
