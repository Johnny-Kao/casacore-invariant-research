from pathlib import Path
p=Path("upstream/scimath")
for rel,num in [("Functionals/Interpolate1D.tcc",1),("Mathematics/InterpolateArray1D.tcc",2)]:
    f=p/rel
    s=f.read_text()
    old="i > 1; i--)"
    assert s.count(old)==num
    f.write_text(s.replace(old,"i > 0; i--)"))
f=p/"StatsFramework/StatisticsDataset.tcc"
s=f.read_text()
old="      weightsIter[idx8] = *_chunk.weights;"
assert s.count(old)==1
f.write_text(s.replace(old,old+"\n      std::advance(weightsIter[idx8], offset[idx8]);"))
