import numpy as np, subprocess, sys
sys.path.insert(0,'/home/claude/c11'); sys.path.insert(0,'/home/claude/c11/r')
from pc4 import exact_min
from wcmp2 import shape, heights
shapes=[[0.4258,0.7916,0.3091,0.5425,0.115],[0.42,0.35,0.45,0.5,0.06],[0.2,0.5,0.6,-0.3,0.4],[0.45,0.48,0.44,0.52,0.03]]
src=open('/home/claude/iv/km11.cpp').read()
def build(L,name):
    s=src.replace('static const I S2 = {dn(2*sqrt(2.0)),up(2*sqrt(2.0))};','static const I S2 = {dn(%r),up(%r)};'%(L,L))
    for t in ['if(flat(g))','if(testC(g))','if(testM(g))','if(testS(g))','if(USE_ED2 && testED2(g))','if(testT(g))']: s=s.replace(t,'if(0)')
    s=s.replace('const double L0=2*sqrt(2.0);','const double L0=%r;'%L)
    s=s.replace('m[j]=N-dscale(H,2*sqrt(2.0));','m[j]=N-dscale(H,%r);'%L)
    open('/tmp/%s.cpp'%name,'w').write(s); subprocess.run(['g++','-O2','-ffp-contract=off','-o','/tmp/'+name,'/tmp/%s.cpp'%name],check=True)
for p in shapes:
    V=shape(np.array(p)); H=heights(V); lam,_=exact_min(V,H,lo=2.5,hi=20)
    res=[]
    for L in [lam-0.02, lam+0.02]:
        build(L,'kneg')
        args=[str(v) for q in p for v in (q-1e-4,q+1e-4)]
        out=subprocess.run(['/tmp/kneg',*args,'1e-6','300000'],capture_output=True,text=True).stdout.split('\n')[1]
        res.append((round(L,4),'FAIL 0 ' in out and 'stack 0' in out, out.split('|')[2].strip()))
    print(p,"lambda* %.4f"%lam,res)
