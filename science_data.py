import hashlib,json,pathlib,urllib.request
import numpy as np
from astropy.io import fits
from casacore.tables import table
e=pathlib.Path("evidence"); e.mkdir(exist_ok=True)
sha="6f61d1c13a65615fd265078b80a82df02ece832b"
url=f"https://raw.githubusercontent.com/astropy/astropy-data/{sha}/tutorials/FITS-cubes/reduced_TAN_C14.fits"
f=e/"smc.fits"
urllib.request.urlretrieve(url,f)
manifest={"fits_url":url,"sha256":hashlib.sha256(f.read_bytes()).hexdigest(),"ms":[]}
with fits.open(f) as h:
    a=np.squeeze(h[0].data)
    assert a.ndim==3 and ("VELO" in h[0].header.get("CTYPE3","") or "VRAD" in h[0].header.get("CTYPE3","") or "FREQ" in h[0].header.get("CTYPE3","") or "VOPT" in h[0].header.get("CTYPE3","")), dict(h[0].header)
    manifest.update(shape=list(a.shape),ctype3=h[0].header.get("CTYPE3"),bunit=h[0].header.get("BUNIT"))
    with (e/"spectra.txt").open("w") as out:
        for name,v in [("control_linear",np.arange(8.)),("control_four",np.array([0,0,1,0.]))]:
            out.write(f"{name} {len(v)} "+" ".join(map(str,v))+"\n")
        count=0
        segments=[]
        manifest["finite_voxels"]=int(np.isfinite(a).sum())
        for iy in np.linspace(0,a.shape[1]-1,20,dtype=int):
            for ix in np.linspace(0,a.shape[2]-1,20,dtype=int):
                v=a[:,iy,ix].astype(float)
                # Do not fill invalid channels or interpolate across gaps.
                edges=np.flatnonzero(np.diff(np.r_[False,np.isfinite(v),False].astype(np.int8)))
                for start,stop in zip(edges[::2],edges[1::2]):
                    if stop-start<4: continue
                    name=f"smc_{iy}_{ix}_{start}_{stop}"
                    segment=v[start:stop]
                    out.write(f"{name} {len(segment)} "+" ".join(map(str,segment))+"\n")
                    segments.append(dict(name=name,y=int(iy),x=int(ix),channel_start=int(start),channel_stop_exclusive=int(stop)))
                    count+=1
        manifest["spectra"]=count
        manifest["segments"]=segments
        if not count:
            print(json.dumps(manifest,indent=2))
            raise RuntimeError("No contiguous finite spectral segments of at least four channels in fixed spatial sample")
with (e/"weighted.txt").open("w") as out:
    def write(name,x,w,m):
        x,w,m=x.ravel(),w.ravel(),m.ravel()
        m=m & np.isfinite(x) & np.isfinite(w) & (w>0)
        x=np.where(np.isfinite(x),x,0); w=np.where(np.isfinite(w),w,0)
        if not m.any(): return
        out.write(f"{name} {len(x)}\n")
        np.savetxt(out,np.column_stack([x,w,m]),fmt=["%.17g","%.17g","%d"])
    x=np.r_[np.ones(4000),np.full(4000,3.)]
    write("control_variable",x,x,np.ones(x.shape,bool))
    write("control_constant",x,np.ones(x.shape),np.ones(x.shape,bool))
    for ms in sorted(pathlib.Path("fixtures").rglob("*.ms")):
        with table(str(ms),ack=False) as t:
            if "DATA" not in t.colnames(): continue
            dd=t.getcol("DATA_DESC_ID")
            for d in np.unique(dd):
                q=t.query(f"DATA_DESC_ID == {int(d)}")
                try:
                    n=min(q.nrows(),2048)
                    if not n: continue
                    data=q.getcol("DATA",nrow=n)
                    flag=q.getcol("FLAG",nrow=n)
                    w=q.getcol("WEIGHT",nrow=n)
                    w=np.broadcast_to(w[:,None,:],data.shape)
                    valid=(~flag)&(~q.getcol("FLAG_ROW",nrow=n)[:,None,None])
                    name=f"{ms.name}_{int(d)}"
                    write(name,abs(data).astype(float),w.astype(float),valid)
                    manifest["ms"].append(dict(name=name,rows=n,shape=list(data.shape),valid=int(valid.sum()),distinct_weights=int(np.unique(w).size)))
                finally: q.close()
(e/"manifest.json").write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))
