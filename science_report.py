import pathlib,csv,json,collections
import numpy as np
from scipy.interpolate import CubicSpline
e=pathlib.Path("evidence")
spectra={}
for line in (e/"spectra.txt").read_text().splitlines():
    name,n,*v=line.split()
    spectra[name]=np.asarray(v,float)
weights={}
with (e/"weighted.txt").open() as f:
    while (line:=f.readline()):
        name,n=line.split()
        v=np.loadtxt([f.readline() for _ in range(int(n))],ndmin=2,dtype=np.longdouble)
        x,w=v[v[:,2]>0,:2].T
        s=w.sum(); mu=(x*w).sum()/s
        weights[name]=(len(x),s,mu,(w*(x-mu)**2).sum()/(s-1) if s>1 else 0)
def parse(path):
    spline=collections.defaultdict(list); vv=collections.defaultdict(list); nodes=collections.defaultdict(list); stats={}
    for kind,name,*vals in csv.reader(path.open()):
        v=list(map(float,vals))
        if kind=="spline": spline[name].append(v)
        elif kind=="vv": vv[name].append(v)
        elif kind=="vvnode": nodes[name].append(v)
        elif kind=="stats": stats[(name,int(v[0]))]=v[2:]
        else: raise ValueError(kind)
    return spline,vv,nodes,stats
a,b=parse(e/"baseline.csv"),parse(e/"candidate.csv")
assert a[0].keys()==b[0].keys()==spectra.keys() and a[3].keys()==b[3].keys()
for name,y in spectra.items():
    v=np.asarray(a[0][name]); u=np.asarray(b[0][name])
    assert np.array_equal(v[:,0],u[:,0])
    ref=CubicSpline(np.arange(len(y)),y,bc_type="natural")(v[:,0])
    err=np.max(abs(v[:,1:4]-ref[:,None]),axis=1); fixed=np.max(abs(u[:,1:4]-ref[:,None]),axis=1)
    scale=max(np.ptp(y),1e-30)
    print("spectrum",name,"n",len(y),"max_abs_before_after",err.max(),fixed.max(),"max_rel_range_before_after",err.max()/scale,fixed.max()/scale,"changed",np.count_nonzero(err>1e-9*scale),"samples",len(err),"linear_same",np.array_equal(v[:,5],u[:,5]),"mask_same",np.array_equal(v[:,4],u[:,4]))
for name,nodes in a[2].items():
    x,y=np.asarray(nodes).T; v=np.asarray(a[1][name]); u=np.asarray(b[1][name])
    assert np.array_equal(x,np.asarray(b[2][name])[:,0])
    ref=CubicSpline(x,y,bc_type="natural")(v[:,0])
    print("vanvleck",name,"max_abs_before_after",max(abs(v[:,1]-ref)),max(abs(u[:,1]-ref)),"scope","table interpolation only")
for (name,t),v in a[3].items():
    ref=np.array(weights[name],float); v=np.array(v); u=np.array(b[3][(name,t)])
    print("weighted",name,"threads",t,"oracle",ref.tolist(),"baseline",v.tolist(),"candidate",u.tolist(),"abs_error_before",abs(v-ref).tolist(),"abs_error_after",abs(u-ref).tolist())
print("Observation interpolation sensitivity, not a documented science incident. Fixture provenance and real CASA caller/build/chunk reachability separate.")
