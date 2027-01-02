- **The Solov'ev equilibria with `α ≠ 0` have another toroidal field, which balances their pressure.**
  The covariant toroidal field of `SolovevEquilibrium`, `SolovevXpointEquilibrium` and
  `SolovevDoubleXpointEquilibrium` is `F(ψ) = ±√(B₀² - 2αψ/R₀²)` with the sign of `B₀`. It was the
  constant `B₀`, with which the field is in force balance for `α = 0` only. With `F(ψ)`,
  `(∇ × B) × B = ∇p` holds with the pressure `p = -(1 - α) ψ / R₀⁴` for every `α`, and `B₀` is the
  covariant toroidal field at the plasma boundary.
  - Changed presets: `SolovevEquilibriumITER`, `SolovevEquilibriumNSTX`, `SolovevXpointEquilibriumITER`
    and `SolovevXpointEquilibriumNSTX`. For ITER the toroidal field changes by less than `10⁻⁵` of its
    value in the plasma. For `SolovevEquilibriumNSTX` it rises from 0.3 to 0.825 on the magnetic axis,
    and for `SolovevXpointEquilibriumNSTX` it falls from 0.3 to 0.238.
  - Unchanged: `SolovevEquilibriumFRC` and `SolovevDoubleXpointEquilibriumNSTX`, which have `α = 0`, the
    poloidal field and the flux function of every preset, and `SolovevSymmetricEquilibrium`.
  - The component `A₁` of the vector potential contains an integral over `F`, which a quadrature with 32
    nodes evaluates. For `α ≠ 0`, `A♭` takes about 2 µs instead of 0.02 µs, `DA♭` about 5 µs and `DDA♭`
    about 10 µs. For `α = 0`, `DA♭` takes about 30 ns instead of 20 ns and `DDA♭` about 50 ns instead of
    16 ns. The magnetic field and its derivatives contain no quadrature. For every `α` they take about
    1.5 times as long as with the constant field.
  - A `MappedEquilibrium` that takes its potential from one of these equilibria differentiates the
    quadrature. For `α ≠ 0`, `B♭` takes about 5 µs for a smooth preset and 7 µs for one with an X-point,
    instead of 0.3 µs. `DDb♭` takes about 70 µs instead of 2.4 µs for a smooth preset, and about 120 µs
    instead of 4 µs for one with an X-point. Its compilation takes about 6 s instead of 3 s.
  - The toroidal field is `NaN` where `2αψ > B₀²R₀²`. For the presets this happens outside the plasma
    only.
  - A subtype of `AbstractSolovevEquilibrium` inherits this `A₁`, which reads the fields `α` and `c`. A
    subtype without them, or with another flux function, needs a method of `A₁` of its own.
  - QuadratureRules is a new dependency. Its Polynomials 4 excludes Combinatorics 1.0.0 and 1.0.1, so the
    lower bound of Combinatorics is 1.0.2.
