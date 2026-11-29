import hashlib, json, pathlib, urllib.request
import numpy as np
from astropy.io import fits
sha = "6f61d1c13a65615fd265078b80a82df02ece832b"
paths = {
    "horsehead": "tutorials/FITS-images/HorseHead.fits",
    "m13": "tutorials/FITS-images/M13_blue_0001.fits",
    "spitzer": "photometry/spitzer_example_image.fits",
}
out = pathlib.Path("evidence")
out.mkdir(exist_ok=True)
manifest = []
for name, path in paths.items():
    url = f"https://raw.githubusercontent.com/astropy/astropy-data/{sha}/{path}"
    file = out / f"{name}.fits"
    urllib.request.urlretrieve(url, file)
    with fits.open(file, memmap=False) as hdus:
        hdu = next(h for h in hdus if h.data is not None and h.data.ndim >= 2)
        image = np.asarray(hdu.data, dtype=np.float64)
        header = hdu.header
        info = dict(dataset=name, url=url, sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                    shape=list(image.shape), instrument=str(header.get("INSTRUME","")),
                    telescope=str(header.get("TELESCOP","")), object=str(header.get("OBJECT","")),
                    bunit=str(header.get("BUNIT","")), finite=int(np.isfinite(image).sum()),
                    original_dtype=str(hdu.data.dtype))
        manifest.append(info)
        whole = image[np.isfinite(image)]
        whole.astype("<f8").tofile(out/f"{name}_whole.bin")
        # Fixed central region, no value-based selection and no synthetic offset.
        plane = image.reshape((-1, *image.shape[-2:]))[0]
        y,x = (max(0,(n-128)//2) for n in plane.shape)
        tile = plane[y:y+128,x:x+128]
        tile[np.isfinite(tile)].astype("<f8").tofile(out/f"{name}_tile.bin")
(out/"datasets.json").write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))
