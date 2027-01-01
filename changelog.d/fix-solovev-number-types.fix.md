- **The Solov'ev equilibria can be built in `Float32` and `BigFloat`.** `SolovevEquilibrium`,
  `SolovevXpointEquilibrium` and `SolovevDoubleXpointEquilibrium` solved for their coefficients in
  `Float64`, so parameters in `Float32` or `BigFloat` gave a `MethodError`. The coefficients now have
  the type of the parameters, and its precision.
- **Two errors in docstrings are corrected.** The formula for `ψ₅` of the Solov'ev equilibria lacked
  a minus sign, and the examples of `plot_equilibrium` and `plot_equilibrium!` called functions that
  do not exist. They use `SolovevEquilibriumITER()` and `SolovevEquilibriumNSTX()`.
