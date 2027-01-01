"""Rebuild the 지피티력 table. The day functions moon(), sun(), day(), N(), B() and the
even joining of the last 400 years are ChatGPT's eternal_lunar.py, unchanged."""
import importlib.util,sys,zlib,base64
from bisect import bisect_right
def table(path):
    sp=importlib.util.spec_from_file_location('el',path); e=importlib.util.module_from_spec(sp)
    src=open(path).read().replace('if sys.argv[1:]!=["--verify"]','if False'); src=src.replace('if __name__=="__main__"','if False')
    exec(compile(src,path,'exec'),e.__dict__)
    days=[e.N(k) for k in range(-1,98946)]; terms=[]
    for y in range(1999,10000):
        for i in range(12 if y<9999 else 1):
            t=e.B(y)+278+i*30.44
            for _ in range(6): t-=((e.sun(t)-240-i*30+180)%360-180)/.9856
            terms.append(e.day(t))
    period=21*146097
    def join(a,n):
        L=period+a[0]-a[-1]; f=a[-1]; a.extend(f+i*L//n for i in range(1,n+1))
    join(days,4948); join(terms,4800)
    z=[bisect_right(days,t)-1 for t in terms]; leap=[0]*(len(days)-1)
    for i in range(8400):
        s=z[12*i:12*i+13]
        if s[-1]-s[0]==13: leap[next(k for k in range(s[0],s[-1]) if k not in s)]=1
    return days,leap,e.PHASES
def encode(days,leap):
    n=len(leap); size=(n+7)//8
    a=int(''.join('1' if y-x==30 else '0' for x,y in zip(days,days[1:])),2).to_bytes(size,'big'); b=int(''.join(map(str,leap)),2).to_bytes(size,'big')
    return base64.b85encode(zlib.compress(a+b,9)).decode()
if __name__=='__main__':
    import pathlib
    R=pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0,str(R)); import korean_lunar_far as K
    d,l,p=table(str(R/'fit'/'eternal_lunar.py')); ok=encode(d,l)==K.CYCLE_BITS and p==K.PHASES and d[0]==K.CYCLE_START
    print(len(l),'months,',sum(l),'leap; same as in korean_lunar_far.py:',ok); sys.exit(not ok)
