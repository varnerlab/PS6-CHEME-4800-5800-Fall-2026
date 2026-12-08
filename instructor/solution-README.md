# PS6 reference solution: A gene circuit that remembers a signal

This archive contains the completed reference solution for CHEME 4800/5800,
Fall 2026. The solution is already in [src/](src/), so the checker runs both
parts without moving or editing any files.

Use Julia `1.12.7`. From the folder containing this README, run:

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. check_submission.jl
```

The first command installs the packages and takes several minutes. The checker
should report that all 40 tests pass and that the status is `READY TO PACKAGE`.
It writes the plot and the three tables to `outputs/` and a local `MANIFEST.txt`;
it does not upload anything.

The archive includes:

- [src/Compute.jl](src/Compute.jl): the completed, commented reference code for
  `control`, `balances!`, and `simulate`. The other files in `src/` are the
  supplied code.
- [responses.md](responses.md): model answers to the two written questions.
- [starter/Compute.jl](starter/Compute.jl): the original starter, for comparison.
- [ASSIGNMENT.md](ASSIGNMENT.md): the original problem statement. Its
  directions to complete the code apply to your own submission.
- [data/](data/README.md): the network files for the memory motif and for the
  circuit with the Y–Z loop cut.
- [RUBRIC.md](RUBRIC.md): grading rules and completion requirements.
- [testme_part_1.jl](testme_part_1.jl) and [testme_part_2.jl](testme_part_2.jl):
  the public tests.

To write only the plot and the tables, run
`julia --startup-file=no --project=. runmotif.jl`.

| Result | Value |
|---|---|
| Concentration of protein Y at the low, middle, and high steady states | 11.2, 95.2, and 1900.5 nmol/gDW |
| Concentration of protein Y at 900 min after a 60-min pulse of 5 µM inducer | 1900.5 nmol/gDW in the memory motif; 11.1 nmol/gDW with the Y–Z loop cut |
| Shortest remembered pulse at 2, 5, 10, 20, and 50 µM inducer | 190, 40, 26, 22, and 20 min |

Use this reference to understand mistakes and debug your own work. You may
study it, but you may not copy it. Copying the reference solution results in a
score of `0` for this assignment.
