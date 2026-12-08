# PS6 instructor notes

The student task is fixed: simulate the regulated feedback (memory) motif of Alon
by solving the full nonlinear mRNA and protein balances with an ODE solver
(`Tsit5`), using the course's gene-network model. The network and its parameters
come from a TOML file in the course format. Parts 1–2 require three functions
(`control`, `balances!`, `simulate`) and two written responses, graded out of four
points using 40 tests. There is no Advanced track. The loader (`load_network`),
`bound_fraction`, `inducer`, and the report code (`src/Reporting.jl`) are
supplied. The design is recorded in
[plans/2026-11-21-ps6-ode-redesign.md](plans/2026-11-21-ps6-ode-redesign.md);
[DESIGN.md](DESIGN.md) is the earlier design, with linear translation and the
bilinear recursion, and is stale. Both are local files, ignored by Git, because
they list the ideas expected in the answers.

## Reviewing the assignment

- Read [the problem statement](../README.md), [rubric](../RUBRIC.md), and
  [questions](../responses.md).
- Inspect the reference reports in [reference/](reference/):
  [memory.png](reference/memory.png) and the CSV tables.
- The [reference solution](../solution/README.md) contains completed code and
  model written responses.
- [The student ZIP](artifacts/PS6-CHEME-4800-5800-Fall-2026-student.zip)
  contains starter code and data, with no instructor files, outputs, or solutions.

Release is Saturday, November 21, 2026. The initial submission deadline is
11:59 PM ET on Saturday, December 5, 2026. No commit, push, tag, GitHub release,
or Canvas upload is performed by these scripts.

Students download the **Source code (zip)** of the tagged GitHub release
`ps6-cheme-4800-5800-2026.1` of `varnerlab/PS6-CHEME-4800-5800-Fall-2026`;
`.gitattributes` keeps instructor material out of that archive. Pushing the tag
runs the [release Action](../.github/workflows/release-ps6.yml), which runs
[validate_release.py](validate_release.py) on the source archive and creates a
**draft** release with the [release notes](release-notes.md). That validator
needs no reference solution; run it locally with
`python3 instructor/validate_release.py` before tagging (it needs a committed
Git tree). Review and publish the draft, then post the
[Canvas description](canvas-assignment-description.html), which links to the
same tag. Later corrections use a new tag.

## Reproducing the checks

To run the reference solution directly from the assignment root:

```bash
julia --startup-file=no --project=. check_submission.jl --solution
```

This runs all 40 tests, checks `solution/responses.md`, and writes the reports to
`solution/outputs/` and a manifest to `solution/MANIFEST.txt`. The student files
and outputs stay unchanged. The same flag works with `testme_part_1.jl`,
`testme_part_2.jl`, and `runmotif.jl`. The default remains the student
implementation; a missing local solution causes an error rather than falling back
to student code.

From the assignment root, install the Julia dependencies and run:

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
python3 instructor/validate.py
python3 instructor/build_student_package.py
```

The validator first runs [check_versions.jl](check_versions.jl), which checks
that every package shared with the course environment has the course version; it
skips if the course repository is not next to this one. It also runs the local,
Git-ignored course cross-check, when it is present. The
validator then runs [test_supplied.jl](test_supplied.jl), separate from student
scores, once without and once with `--solution`. It checks the loader (the fields
of `memory.toml`, the kinetic limits and time constants, the weights from `dG`,
the loss constants, unknown regulators, missing fields, values that must be
positive, the temperature, other inducer names, the `[inputs.I]` table, Windows
line endings, and the no-loop file), the helpers (bound fractions, negative
concentrations, and the inducer pulses), and, with `--solution`, the three steady
states. The validator then copies the student files into temporary directories
and substitutes the reference implementation only in those copies. It checks all
40 tests, the driver, and the
checker's handling of unfinished code, partial work, syntax errors, missing
responses, Windows line endings, runs from another folder, and reporting errors.
Logs are in `instructor/validation-output/`; reference reports are copied to
`instructor/reference/`. Both directories are ignored by Git and excluded from
the student package.

## Reference results

Every correct submission gives these numbers. The model answers are in
[solution/responses.md](../solution/responses.md).

| Result | Value | File |
|---|---|---|
| Protein Y at the low, middle, and high steady states | 11.23, 95.16, and 1900.55 nmol/gDW; largest real parts of the eigenvalues −0.0298, 0.0336, and −0.0310 per min | `steady-states.csv` |
| Protein Y at 120 and 900 min, 60-min pulse of 5 µM | memory motif 141.0 and 1900.5 nmol/gDW; loop cut 94.2 and 11.1 nmol/gDW | `memory.csv` |
| Protein Y at 900 min, 10-min pulse of 5 µM | 11.23 nmol/gDW (forgotten) | `memory.csv` |
| Shortest remembered pulse at 2, 5, 10, 20, and 50 µM | 190, 40, 26, 22, and 20 min | `pulse-threshold.csv` |

For grading question 1: with no inducer, the control variable of gene Y is 0.005
at the low state, 0.12 at the end of the 60-min pulse (protein Z at 141.0
nmol/gDW), and 0.91 at the high state. For grading question 2: each shortest
remembered pulse ends with protein Y below the middle state (74 to 92 nmol/gDW),
and protein Y crosses the middle state 8 to 12 min after the pulse ends. A pulse
one minute shorter never reaches the middle state. The fraction of protein X
bound to the inducer is I/(K_I + I) with `K_I` = 10 µM: 1/6 at 2 µM up to 5/6 at
50 µM.

### Parameter tuning (November 21, 2026)

Fixed: the course cell, RNA polymerase, ribosome, and gene values (one copy per cell, 1000 nt,
330 aa), the mRNA half-life (5 min), the protein half-life (35 min), the doubling time (60 min),
`temperature = 310.15`, gene X with one state (RNA polymerase alone, dG = −5.94 kJ/mol), the leak
(dG = 13.66), the partner state (dG = −5.94, n = 3), and K_I = 10 µM with n_I = 1. The search
(the Git-ignored `instructor/tune_parameters.jl --solution`) varied the X-bound state's dG (3–9
kJ/mol), K(X) (200–1000 nmol/gDW), n(X) (1, 2), and the partner K (300–800 nmol/gDW). Thresholds
are the shortest whole-minute pulse that leaves protein Y above the middle steady state at 900
min; d* is the real-valued threshold, and the margin is its distance from the nearest whole
minute.

| dG(X-bound) | K(X) | n(X) | K(partner) | steady states p_Y | shortest at 2, 5, 10, 20, 50 µM | smallest margin (min) |
|---|---|---|---|---|---|---|
| 4.00 | 800 | 2 | 800 | 11.15, 152.5, 1893 | 188, 40, 26, 22, 20 | 0.175 |
| **5.50** | **800** | **2** | **600** | **11.23, 95.16, 1900.5** | **190, 40, 26, 22, 20** | **0.168** |
| 7.00 | 600 | 2 | 500 | 11.35, 70.19, 1903 | 109, 36, 26, 23, 22 | 0.157 |
| 6.00 | 600 | 2 | 600 | 11.23, 95.16, 1900.5 | 110, 36, 26, 23, 22 | 0.140 |

Chosen (bold): X-bound dG = 5.50 kJ/mol (W ≈ 0.12), K(X) = 800 nmol/gDW, n(X) = 2, partner K =
600 nmol/gDW. The 5 µM threshold (40 min; d* = 39.52) sits between the 10-min pulse (forgotten)
and the 60-min pulse (remembered); the 2 µM threshold (190 min) is almost ten times the 50 µM
threshold (20 min).

## Releasing the reference solution

The reference solution stayed untracked until the initial submission deadline
(December 5, 2026) passed. It is now tracked in `solution/`; `.gitattributes`
still keeps it out of the student source archive. The instructor notes that used
to be in the solution README (the model rebuild and the course cross-check) are
in the Git-ignored `instructor/plans/reference-solution-notes.md`.

The [Solution release Action](../.github/workflows/solution-release.yml) runs
[build_solution_release.py](build_solution_release.py), which builds
`PS6-CHEME-4800-5800-Fall-2026-solution.zip`, extracts it, installs its Julia
environment, and runs both test scripts and the submission checker on its
contents. The ZIP puts the reference `Compute.jl` in `src/`, the model answers in
`responses.md`, and the original starter in `starter/`. Its README comes from
[solution-README.md](solution-README.md). The Action attaches the ZIP and its
SHA-256 checksum to a new **draft** release whose notes come from
[solution-release-notes.md](solution-release-notes.md).

The Action runs when changes to `solution/`, the workflow, the builder, or the
solution release text are pushed to `main`. Its tag is
`ps6-cheme-4800-5800-2026-solutions.N`, where `N` is the workflow run number;
**Actions → Solution release → Run workflow** accepts an explicit new tag. An
existing tag is never overwritten. Review the draft linked in the run summary and
publish it. To build the same ZIP locally, run
`python3 instructor/build_solution_release.py`; the tested ZIP and checksum are
written to the ignored `dist/` directory.

## Modeling choices

- **Units.** Intracellular concentrations, `G`, `K_X`, `K_L`, and `K` are in nmol/gDW;
  `Vmax_X` and `Vmax_L` are in nmol/gDW/min; the inducer and `K_I` are in µM, in
  the medium; `dG` is in kJ/mol; the temperature is in K; time is in minutes.
- **Model (instructor, November 21, 2026).** The course's gene-network balances:
  transcription is `Vmax_X·G/(τ_X·K_X + (1 + τ_X)·G + O_X)` times the control variable,
  translation is `Vmax_L·m/(τ_L·K_L + (1 + τ_L)·m + O_L)`, where `O_X` and `O_L` are the
  competition of the other genes for RNA polymerase and of the other mRNAs for ribosomes,
  and mRNA and protein are lost by degradation and dilution. The loader computes `G`,
  `Vmax`, `τ`, and `K` from the cell, RNA polymerase, and ribosome values in `[parameters]`.
  There is no translational control. The control variable follows the active-state rule:
  the empty promoter has weight 1, and each listed state has weight
  `W = exp(−dG/RT)` times the bound fraction of each regulator bound in it.
- **Values.** The cell, RNA polymerase, ribosome, and gene values, the mRNA half-life,
  the doubling time, the temperature, the leak and activated-state `dG`, and `K_I` are
  the course values. The protein half-life is 35 min, for a growing cell; the course's
  70 h is a cell-free value. The X-bound state's
  `dG`, K(X), n(X), and the partner K were tuned with the Git-ignored
  `instructor/tune_parameters.jl`; the tuning record is in
  [Reference results](#reference-results).
- **Solver.** `simulate` uses `Tsit5` with `reltol = 1e-8`, `abstol = 1e-12`,
  `saveat = 1.0`, and `tstops` at the pulse edges inside the run. The tests compare
  with stored values at `rtol = 1e-6`. Checked by hand: a `simulate` without
  `tstops` fails the half-minute pulse case, default tolerances fail 9 cases, and a
  control variable read only at `x0` fails 3 cases.
- **Remembered.** A pulse is remembered if protein Y is above the middle steady
  state at 900 min. The middle steady state is found on the line `m_Y = m_Z`,
  `p_Y = p_Z` by a scan over `m_Y` and bisection in the supplied code, which gets every
  rate from the student's `balances!`.
- **Exact numbers.** The tests compare with literals stored in `test_support.jl`,
  so no reference code ships. The Git-ignored `instructor/make_stored_values.jl`
  prints those literals from the reference solution.
- **Verified facts.** Alon (2019), *An Introduction to Systems Biology*, 2nd
  edition, chapter 5, checked against the Taylor & Francis listing. Alon (2007),
  *Nature Reviews Genetics* 8(6), 450–461, DOI 10.1038/nrg2102: volume, issue, and
  DOI checked; the motif text was not fetched (the server refused).

## Preparing a release

Review the dates in the main README and the student workload, then run the
validation and build scripts. The builder refuses a release package with dates
still marked to be announced. It uses an explicit allowlist and checks that the
three starter errors remain in `src/Compute.jl`.

The reference code, model answers, and generated reference outputs are kept
outside the student archive.
