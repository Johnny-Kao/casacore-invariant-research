import csv, pathlib, math, collections
base=pathlib.Path("evidence/baseline.csv")
cand=pathlib.Path("evidence/candidate.csv")
if not base.exists() or not cand.exists():
    print("INCOMPLETE: native matrix not executed or incomplete; no numerical conclusion")
    raise SystemExit(1)
def rows(p):
    with p.open() as f:
        return {tuple(r[k] for k in ("dataset","input_bits","accum_bits","weight_mode","threads","chunk")):r for r in csv.DictReader(f)}
a,b=rows(base),rows(cand)
print(f"Native matrix cases: baseline={len(a)}, candidate={len(b)}, shared={len(a.keys() & b.keys())}")
assert a and a.keys()==b.keys()
for real in ("0","1"):
    for accum in ("32","64"):
        keys=[k for k,r in a.items() if r["real"]==real and r["accum_bits"]==accum]
        def errs(d):
            return [float(d[k]["rel_error"]) for k in keys]
        aa,bb=errs(a),errs(b)
        print(f"real={real} accumulator={accum} N={len(keys)} baseline max_rel={max(aa):.8g} candidate max_rel={max(bb):.8g}")
        worst=sorted(keys,key=lambda k:float(a[k]["rel_error"]),reverse=True)[:5]
        for k in worst:
            print(k,"oracle",a[k]["oracle"],"before",a[k]["variance"],"after",b[k]["variance"],"relative",a[k]["rel_error"],b[k]["rel_error"])
print("Diagnostic only; real-data materiality requires domain tolerance and representative CASA call-site validation. Float32 accumulator results do not establish default float-image/double-accumulator impact.")
if pathlib.Path("evidence/resource.txt").exists():
    print(pathlib.Path("evidence/resource.txt").read_text())
else:
    print("G8 NOT EXECUTED")
