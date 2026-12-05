# fastDist 1.1.0

## Test environment

- Debian GNU/Linux 13 (x86-64), R 4.5.3, GCC and GNU Fortran 15.3.0.
- The package was also built and tested with C++14 and OpenMP disabled on
  the same system.

## R CMD check results

`R CMD check --as-cran` reported 0 errors, 0 warnings, and 0 notes.
The check included the examples, the test suite, the vignette rebuild, and
the PDF and HTML manuals. Remote incoming checks and the network clock
check were disabled because the environment cannot reach those services.

## Reviewer notes

- The C++ code uses the R toolchain's OpenMP flags when available. It
  defaults to at most two OpenMP threads.
- The examples, vignette and tests use small inputs. The performance
  benchmarks and their results are available in the GitHub repository.
