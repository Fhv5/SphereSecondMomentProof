# SphereSecondMomentProof (SSMP)

SSMP is the Julia verification package for the five-unit-sphere second-moment theorem. Its maintained mathematical input is `data/census/5spheres.g6`. It derives critical configurations from contact constraints and records exact algebraic values or outward interval bounds for its decisions.

## Method

The five-sphere census is partitioned by contact leaves. The leaf criterion excludes local minima for the leaf graphs. For leafless graphs, a planar interval search covers spanning-tree angle boxes. The spatial branch uses distance variables and Gram-rank conditions to avoid an angular search over the full three-dimensional domain. The searches check realizability and nonnegative physical contact multipliers. Isolated roots are then checked for intrinsic second-order exclusion before their second moments are compared with the target value \(14/3\). The positive-dimensional family is treated by the cited analytic proposition. Operational limits and unsupported cases are reported as unresolved.

The code is under `src/`, with separate pinned Julia environments in `env/planar` and `env/spatial`. The analytic family argument is in `proof/five-sphere-results.tex`. Generated records and transcripts are written to the ignored `output/` directory.

## Reproduce

Use Julia 1.12.7 and PowerShell from the repository root:

```powershell
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=env/planar -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=env/spatial -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. test/runtests.jl
julia --startup-file=no --project=. scripts/run_analysis.jl --n=5 --mode=both --graphs=all
```

`output/<run-id>/summary.md` is the readable index. `summary.toml`, `minimum-verdicts.toml`, and the graph, case and candidate TSV files retain the machine-readable decisions. An incomplete run remains explicitly unresolved.

For a full integration check, run `julia --startup-file=no --project=. test/acceptance.jl`. This performs the five-sphere computation and writes a new ignored output directory.
