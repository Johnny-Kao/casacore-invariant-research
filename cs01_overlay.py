from pathlib import Path
root=Path("upstream")
src=root/"scimath/StatsFramework/StatisticsUtilities.tcc"
out=root/"cs01-overlay/casacore/scimath/StatsFramework/StatisticsUtilities.tcc"
out.parent.mkdir(parents=True,exist_ok=True)
s=src.read_text()
old="""      res.masked = s.masked || res.masked;
      res.mean = mean;"""
new="""      // Research-only positive-weight merge alternative, not a submission patch.
      if (res.sumweights == zero && s.sumweights > zero) {
        mean = s.mean;
        nvariance = s.nvariance;
      } else if (res.sumweights > zero && s.sumweights > zero) {
        const auto delta = s.mean - res.mean;
        const auto fraction = s.sumweights / sumweights;
        mean = res.mean + delta * fraction;
        nvariance = s.nvariance + res.nvariance
                    + delta * delta * (res.sumweights * fraction);
      }
      res.masked = s.masked || res.masked;
      res.mean = mean;"""
assert s.count(old)==1
out.write_text(s.replace(old,new))
