# Contributing to fast-multinomial

Bug reports, questions and pull requests are welcome at
https://github.com/louisabraham/fast-multinomial/issues. For a wrong or slow
result, give the counts, the probabilities, the statistic and the package
(Python or R) with its version.

The method is in `core/fastmultinomial.hpp`. After a change, copy it into
the packages and run both test suites:

```
tools/sync_core.sh
pip install -e "python[test]" && pytest python/tests
R CMD build R/FastMultinomial && R CMD check --as-cran FastMultinomial_*.tar.gz
```

The maintainer answers issues on a best-effort basis.
