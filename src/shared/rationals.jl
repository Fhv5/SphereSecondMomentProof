# Exact rational values in JSON.
rational_record(x::Rational) = Dict("numerator"=>string(numerator(x)), "denominator"=>string(denominator(x)))

function read_rational(record)
    n = parse(BigInt, record["numerator"])
    d = parse(BigInt, record["denominator"])
    d > 0 || throw(ArgumentError("Expected a positive denominator"))
    return n // d
end
