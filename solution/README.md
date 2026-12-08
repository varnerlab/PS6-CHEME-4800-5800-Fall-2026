# PS6 reference solution

This directory holds the reference solution for PS6: A gene circuit that
remembers a signal.

- [src/Compute.jl](src/Compute.jl) completes the three functions: `control` and
  `balances!` for Part 1, and `simulate` for Part 2.
- [responses.md](responses.md) has model answers to the two written questions.

Use the reference solution to understand mistakes and debug your own work, but
do not copy it. Copying the reference solution results in a score of `0` for
this assignment.

## Running the reference solution

The easiest way is to download `PS6-CHEME-4800-5800-Fall-2026-solution.zip`
from the repository's solution release. That ZIP already has this `Compute.jl`
in `src/` and the model answers in `responses.md`; see its README.

To run it in your own PS6 folder instead, copy this `solution` directory into
that folder, next to `src/`. Then run this command from your PS6 folder:

```bash
julia --startup-file=no --project=. check_submission.jl --solution
```

The `--solution` flag loads `solution/src/Compute.jl` and `solution/responses.md`
in place of your files. All 40 tests should pass, and the status should read
`REFERENCE SOLUTION PASSED`. The plot and the tables go to `solution/outputs/`;
your own code, responses, and outputs are not changed.

The reference solution gives these results:

| Result | Value |
|---|---|
| Concentration of protein Y at the low, middle, and high steady states | 11.2, 95.2, and 1900.5 nmol/gDW |
| Concentration of protein Y at 900 min after a 60-min pulse of 5 µM inducer | 1900.5 nmol/gDW in the memory motif; 11.1 nmol/gDW with the Y–Z loop cut |
| Shortest remembered pulse at 2, 5, 10, 20, and 50 µM inducer | 190, 40, 26, 22, and 20 min |
