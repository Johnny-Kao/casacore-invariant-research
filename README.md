# casacore numerical invariant research

Independent, non-fork research. Baseline: casacore/casacore fb0aeab213af7e00d400b87237be8b9d7095e7b5.

T0 asks whether weighted statistics are invariant to thread partitioning (CASA-06) and whether scalar/array natural cubic splines match an independent analytic solution (CASA-07). These are normal numerical inputs; no real observation impact or verified fix is claimed. Run manually only. One native CMake build, serial and two-thread probes, then existing targeted tests. OpenMP enabled intentionally; upstream Linux Docker CI disables it. No staging or upstream submission.
