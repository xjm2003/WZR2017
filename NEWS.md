# WZR2017 0.1.0

- Initial public release of the independent R implementation.
- Provides `PROP_ER()`, `PROP_SM()`, `PROP_NI()`, `Naive()`, `bootstrap()`, and `makedata()`.
- Corrects the simulated `X1` support in `makedata()` from `{0, 1}` to `{-1, 1}` to match Wang, Zhou and Richardson (2017).
- Documents the remaining discrepancy between the package simulation output and the published simulation tables.
