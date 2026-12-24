## fbardl 1.2.1

This release corrects one silent fault: with a missing value in the data, type = "fardl" continued without the Fourier terms and reported a decision. It now stops. Results on complete data do not change.

## Test environments

* Linux, R 4.5.3, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 1 note

The note is about the incoming checks, which need Internet access to CRAN; it was not available on the test machine.
