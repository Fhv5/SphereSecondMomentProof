module IntervalSafety

using ArbNumerics
using LinearAlgebra

export finite_interval, zero_excluded, verified_inverse, interval_record,
       restore_interval, enclosing_rational, enclosing_rational_interval

finite_interval(value::ArbReal) =
    isfinite(value) && isfinite(lowerbound(value)) && isfinite(upperbound(value))

zero_excluded(value::ArbReal) = finite_interval(value) &&
    (upperbound(value) < 0 || lowerbound(value) > 0)

function exact_rational_bound(value::ArbFloat{P}) where {P}
    binary = BigFloat(value; precision=P + 64)
    isfinite(binary) || throw(ArgumentError("nonfinite Arb endpoint"))
    ArbFloat{P}(binary) == value ||
        error("Arb endpoint lost information during binary conversion")
    iszero(binary) && return BigInt(0) // BigInt(1)
    shift = max(0, precision(binary) - exponent(binary) + 2)
    integer = setprecision(BigFloat, precision(binary)) do
        scaled = ldexp(binary, shift)
        isinteger(scaled) || error("Arb endpoint could not be decoded exactly")
        BigInt(scaled)
    end
    return integer // (BigInt(2)^shift)
end

function enclosing_rational(::Type{ArbReal{P}}, value::Rational) where {P}
    exact = Rational{BigInt}(value)
    down, up = if exact < 0
        setprecision(BigFloat, P + 2) do
            magnitude = -exact
            (-BigFloat(magnitude, RoundUp; precision=P + 2),
             -BigFloat(magnitude, RoundDown; precision=P + 2))
        end
    else
        (BigFloat(exact, RoundDown; precision=P + 2),
         BigFloat(exact, RoundUp; precision=P + 2))
    end
    down_ball = ArbReal{P}(down)
    up_ball = ArbReal{P}(up)
    result = setinterval(lowerbound(down_ball, ArbFloat),
                         upperbound(up_ball, ArbFloat))
    finite_interval(result) || throw(ArgumentError("nonfinite rational enclosure"))
    exact_rational_bound(lowerbound(result, ArbFloat)) <= exact <=
        exact_rational_bound(upperbound(result, ArbFloat)) ||
        error("Arb interval does not enclose the input rational")
    return result
end

function enclosing_rational_interval(::Type{T}, lower::Rational,
                                     upper::Rational) where {T<:ArbReal}
    lower <= upper || throw(ArgumentError("reversed rational interval"))
    lower_ball = enclosing_rational(T, lower)
    upper_ball = enclosing_rational(T, upper)
    result = setinterval(lowerbound(lower_ball, ArbFloat),
                         upperbound(upper_ball, ArbFloat))
    finite_interval(result) || throw(ArgumentError("nonfinite rational interval"))
    exact_rational_bound(lowerbound(result, ArbFloat)) <= lower &&
        upper <= exact_rational_bound(upperbound(result, ArbFloat)) ||
        error("Arb interval does not enclose the input rational box")
    return result
end

function verified_inverse(matrix::AbstractMatrix{T}) where {T<:ArbReal}
    n, columns = size(matrix)
    n == columns || return nothing
    all(finite_interval, matrix) || return nothing
    work = Matrix{T}(matrix)
    determinant = det(work)
    zero_excluded(determinant) || return nothing
    inverse = try
        inv(work)
    catch err
        err isa ErrorException || rethrow()
        return nothing
    end
    all(finite_interval, inverse) || return nothing
    return inverse, determinant
end

include("../../shared/rationals.jl")

function interval_record(value::ArbReal)
    finite_interval(value) || throw(ArgumentError("Nonfinite interval"))
    lower = exact_rational_bound(lowerbound(value, ArbFloat))
    upper = exact_rational_bound(upperbound(value, ArbFloat))
    return Dict("lower"=>rational_record(lower), "upper"=>rational_record(upper))
end

function restore_interval(::Type{T}, record) where {T<:ArbReal}
    return enclosing_rational_interval(T, read_rational(record["lower"]), read_rational(record["upper"]))
end

end
