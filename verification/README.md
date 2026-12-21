# How to reproduce the release

Run each command from the root of the source tree. The recorded computations use Python 3.11 with the standard library, in a single process per check. No network services are required.

## Check the source tree

The [SHA-256 manifest](SHA256SUMS) covers every distributed file except itself. Check it before rebuilding the PDF or modifying files.

~~~sh
shasum -a 256 -c verification/SHA256SUMS
~~~

On systems with GNU coreutils, use the equivalent command below.

~~~sh
sha256sum -c verification/SHA256SUMS
~~~

## Reproduce the mathematical checks

~~~sh
python3.11 -B -W error supplement/interior/replay.py --certificates
python3.11 -B -W error supplement/replay.py
python3.11 -B -W error supplement/extremal/replay.py
~~~

| Output | Scope |
| --- | --- |
| [104 comparisons](replay.txt) | Runs each program sequentially and compares standard output with its stored record. Includes [threshold enclosures](../supplement/curvature/independent.txt) and [profiles through 17 bits](../supplement/curvature/transitions.txt). |
| [Lower-bound calculation](lower.txt) | Checks interval arithmetic with 160 and 192 fractional bits. The final line concerns a different check on 65,536 four-bit signs. |
| [Small-cube records](small-cubes.txt) | Reads saved streams, compares counts and recomputes arithmetic. The [coverage note](../supplement/extremal/SEARCH.md) distinguishes direct scans through five bits from exclusion by a proved bound in six bits. |

The 104 comparisons include integer, rational, numerical and quadrature checks. A matching decimal calculation is a reproducibility result. Only the arguments and error enclosures stated in each note justify the corresponding mathematical conclusion. Different numerical libraries may change printed approximations. Ancillary research scripts outside the replay commands can have additional dependencies and are not covered by this run.

The large enumerations are archived. Regenerating them is computationally expensive and is outside the standard checks. This release does not claim formal verification, independent human review, or a solution of the universal problem.

## Build the paper

The [Typst source](../manuscript/article.typ) and [figure program](../manuscript/build.py) use the versions in [requirements.txt](../manuscript/requirements.txt). The build was tested with Python 3.13. In a clean virtual environment, install the dependencies and run the build.

~~~sh
python3 -m pip install -r manuscript/requirements.txt
python3 -B manuscript/build.py
~~~

The program draws the three vector figures in a temporary directory and writes the [paper](../paper/Archuleta-Fourier-Entropy-Influence.pdf). The PNG on the repository front page is a raster preview of Figure 1. The mathematical checks do not depend on any typesetting package.
