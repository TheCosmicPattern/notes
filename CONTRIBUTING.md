# Contributing

From the repository root, run the check that covers your change.

| Change | Command | Required tool |
| --- | --- | --- |
| Python verification example | `make check` | Python 3.9 or later, standard library |
| Rectangular shrinkage function or its numerical examples | `make check-octave` | GNU Octave (`octave-cli`) |
| Typeset letter | `make pdf` | Tectonic |

`make verify` runs all three. The [GitHub workflow](.github/workflows/verify.yml) also compiles the letters twice with pdfLaTeX and checks their references.

For a discrepancy, include the file, input, expected result and what you observed. For a proof, identify the step and the hypothesis or example that changes its conclusion. These details are enough to start a [report](https://github.com/TheCosmicPattern/notes/issues).
