#
# The toroidal field of the Solov'ev equilibria in (R/R₀,Z/R₀,ϕ) coordinates, and the component A₁ of
# the vector potential that gives it. The page on the Solov'ev equilibria derives the formulas.
#
# The covariant toroidal field is F(ψ) = ±√u with u = B₀² - 2αψ/R₀² and the sign of B₀, and
#
#     A₁ = B₀ R₀ y / (2x) + R₀/x ∫₀ʸ (F(ψ(x, s)) - B₀) ds .
#
# F and the integral stay calls in the generated code, and each has its own rules for the derivatives.
# The derivative of the integral with respect to y is the integrand, so the magnetic field contains no
# quadrature. The generated code serves every α, so α = 0 is a branch of the two functions and not of
# the trace. In the integral the branch only saves the quadrature, whose terms are all zero there.
#

# A call of `f` that the trace does not look into.
function _opaque(f, args...)
    Num(term(f, Symbolics.unwrap.(args)...; type = Real, shape = UnitRange{Int}[]))
end

# The order of a derivative, which is a literal in the arguments of a derivative rule.
_order(n) = Int(Symbolics.value(n))

# The n-th derivative of F with respect to ψ. F is constant for α = 0, and the formula for its
# derivatives is 0/0 there if B₀ = 0 too.
function _toroidal_field(n, ψ, R₀, B₀, α)
    T = promote_type(
        float(typeof(ψ)), float(typeof(R₀)), float(typeof(B₀)), float(typeof(α)))
    iszero(α) && return iszero(n) ? convert(T, B₀) : zero(T)
    a = 2 * α / R₀^2
    u = B₀^2 - a * ψ
    s = copysign(one(u), B₀)
    iszero(n) && return s * NaNMath.sqrt(u)
    F = -a * s / (2 * NaNMath.sqrt(u))
    for k in 1:(n - 1)
        F *= -a * (1 - 2k) / (2 * u)
    end
    F
end

_toroidal_field(n, ψ::Num, args...) = _opaque(_toroidal_field, n, ψ, args...)

Symbolics.@register_derivative _toroidal_field(n, ψ, R₀, B₀, α) 2 begin
    Symbolics.unwrap(_toroidal_field(_order(n) + 1, Num(ψ), R₀, B₀, α))
end

# With 32 nodes the quadrature error is below the round-off of Float64 for every shipped preset. The
# slowest one is NSTX, where 20 nodes leave an error of about 1E-12 on the plasma boundary.
const _TOROIDAL_NODES = SVector{32}(gauss_legendre_nodes(32))
const _TOROIDAL_WEIGHTS = SVector{32}(gauss_legendre_weights(32))

# ∫₀ʸ D(F(ψ(·, s)) - B₀, x) ds, where D(f, x) is the value or a derivative of f at x.
function _toroidal_quadrature(D::DT, x, y, R₀, B₀, α, c) where {DT}
    T = float(promote_type(typeof(x), typeof(y), typeof(α)))
    total = zero(T)
    iszero(α) && return total
    for (node, weight) in zip(_TOROIDAL_NODES, _TOROIDAL_WEIGHTS)
        s = T(node) * y
        f(z) = _toroidal_field(0, _solovev_flux(SVector(z, s), α, c), R₀, B₀, α) - B₀
        total += T(weight) * D(f, x)
    end
    y * total
end

_value(f, x) = f(x)
_second_derivative(f, x) = ForwardDiff.derivative(z -> ForwardDiff.derivative(f, z), x)

# The k-th derivative with respect to x of ∫₀ʸ (F(ψ(x, s)) - B₀) ds, for k ≤ 2. The generated code calls
# this function, and holds each coefficient as an argument of its own.
function _toroidal_integral(k, x, y, R₀, B₀, α, c::Vararg{Any, N}) where {N}
    k == 0 ? _toroidal_quadrature(_value, x, y, R₀, B₀, α, c) :
    k == 1 ? _toroidal_quadrature(ForwardDiff.derivative, x, y, R₀, B₀, α, c) :
    _toroidal_quadrature(_second_derivative, x, y, R₀, B₀, α, c)
end

_toroidal_integral(k, x::Num, args...) = _opaque(_toroidal_integral, k, x, args...)

# The integral in A₁ for the coefficients `c` of an equilibrium. Numbers take the vector as it is: its
# length is not part of its type, so passing its elements as arguments allocates.
_toroidal_potential(x, y, R₀, B₀, α, c) = _toroidal_quadrature(_value, x, y, R₀, B₀, α, c)
_toroidal_potential(x::Num, y, R₀, B₀, α, c) = _toroidal_integral(0, x, y, R₀, B₀, α, c...)

Symbolics.@register_derivative _toroidal_integral(args...) I begin
    k = _order(args[1])
    x, y, R₀, B₀, α, c... = Num.(args[2:end])
    if I == 2
        k < 2 || throw(ArgumentError(
            "the vector potential of a Solov'ev equilibrium has no x-derivative of the order $(k + 1)"))
        Symbolics.unwrap(_toroidal_integral(k + 1, x, y, R₀, B₀, α, c...))
    elseif I == 3
        f = _toroidal_field(0, _solovev_flux([x, y], α, c), R₀, B₀, α) - B₀
        Symbolics.unwrap(_solovev_derivative(f, x, k))
    end
end

# ψ enters through `_solovev_flux`, so a subtype needs the fields α and c, and its A₃ is that function.
function A₁(x::AbstractVector, equ::AbstractSolovevEquilibrium)
    (; R₀, B₀, α, c) = equ
    B₀ * R₀ * x[2] / x[1] / 2 +
    R₀ / x[1] * _toroidal_potential(x[1], x[2], R₀, B₀, α, c)
end
