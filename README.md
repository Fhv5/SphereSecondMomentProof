# SphereSecondMomentProof

SSMP checks the local minimum candidates for the centroidal second moment of five nonoverlapping unit spheres. Configurations are identified up to spatial isometry and relabelling.

## Inputs

`data/census/5spheres.g6` lists the 20 connected contact graphs. Before search, the leaf proposition excludes ten graphs. Proposition 9.3 excludes the graph of two triangles sharing one vertex by a feasible descent throughout its critical family. The remaining nine graphs enter the search. The planar branch uses outward interval arithmetic and the spatial branch uses exact algebraic numbers.

`data/exact/triangular-bipyramid.json` describes the comparison target by its sphere count, contact graph and expected moment. Graph labels can be permuted. The ten squared distances of each spatial solution are checked during reconstruction. The target is compared after candidate isolation.

## Run

Use Julia 1.12.7 and Windows PowerShell from the repository root.

```powershell
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. scripts/run_analysis.jl --n=5 --mode=both --graphs=all
```

## Results

[Published five-sphere report](output/ssmp-n5-20261202-201309-40850707466100/summary.md) · [Machine-readable results](output/ssmp-n5-20261202-201309-40850707466100/results.json). The run used [source commit `7956a8f`](https://github.com/Fhv5/SphereSecondMomentProof/tree/7956a8f01e0ef290222a584c036eb469d807ea49) and completed all 72 search cases on the nine remaining graphs.

Each run writes to a separate directory under `output/`. The computed results are rendered independently as `results.json` and `summary.md`. The summary reports graph and candidate decisions and any unresolved cases. The JSON also contains coverage, local classification and the equality decision. Rational endpoints use decimal integer strings in `numerator` and `denominator`. Algebraic values are identified by their minimal polynomial and real root index.

`run.json` records settings and input hashes. `plan.json` lists the structural exclusions and the planned search cases. The `cases/` directory contains per-case results and spatial equations. `evidence-manifest.json` records hashes of these outputs. Worker logs and queues are operational records.

Run `test/runtests.jl` for package checks. Running `test/acceptance.jl` performs the complete five-sphere search.
