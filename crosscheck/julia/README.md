# Julia/Arb cross-verification of krecord_kl

Independent certified enclosures (Arb ball arithmetic through Arblib.jl) of the
gamma-scale quantities of `docs/theory.md`, compared with the library's float and mp
backends. The results are in [REPORT.md](REPORT.md), which is generated.

| File | Role |
|---|---|
| `python_values.py` | the point list; evaluates the library (float and mp at 40 digits) and writes `python_values.csv` |
| `src/KrecordArb.jl` | the enclosures: incomplete gamma functions, J_n and L_n by rigorous integration with certified tail bounds, D, D′, bounds, past and k-versus-l measures, H_tot |
| `certify.jl` | encloses every row of `python_values.csv`, compares the library values in ball arithmetic and proves the bound inequalities; writes `out/` |
| `run_remote.sh` | the commands used for the run (instantiate, smoke run, full run) |
| `make_report.py` | writes `REPORT.md` and `fig_radius_error.png` from `out/` and `python_values.csv` |
| `Project.toml`, `Manifest.toml` | the pinned Julia environment (Julia 1.13.4, Arblib 1.8.1) |
| `smoke_values.csv` | a 14-row subset used to fail fast before the full run |

Run, from the repository root unless stated:

```text
PYTHONPATH=src python crosscheck/julia/python_values.py --dps 40
cd crosscheck/julia && julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. certify.jl python_values.csv out          # in crosscheck/julia
PYTHONPATH=src python crosscheck/julia/make_report.py
```

On Windows inside a sandbox that blocks pipe creation, Pkg cannot unpack or precompile
packages; REPORT.md records where the published run was made.
