module FullEquilibrium

using ArbNumerics
using ..IntervalSafety
const IS = IntervalSafety

"""Enclose all multipliers by verified elimination of the full rectangular equilibrium system."""
function enclose_multipliers(::Type{T}, A, objective_gradient) where {T<:ArbReal}
    unknowns, equations = size(A)
    length(objective_gradient) == equations || throw(DimensionMismatch())
    equations >= unknowns || return (:rank, nothing)
    all(IS.finite_interval, A) && all(IS.finite_interval, objective_gradient) ||
        return (:rank, nothing)
    work = Matrix{T}(undef, equations, unknowns + 1)
    for row in 1:equations
        for column in 1:unknowns
            work[row, column] = A[column, row]
        end
        work[row, unknowns + 1] = objective_gradient[row]
    end

    # Preserve native interval objects across elimination and back substitution.
    GC.@preserve work begin
        for column in 1:unknowns
            pivot_row = 0
            best_strength = -Inf
            for row in column:equations
                value = work[row, column]
                IS.zero_excluded(value) || continue
                strength = min(abs(Float64(lowerbound(value))), abs(Float64(upperbound(value))))
                if strength > best_strength
                    pivot_row = row
                    best_strength = strength
                end
            end
            pivot_row == 0 && return (:rank, nothing)
            if pivot_row != column
                for entry in 1:(unknowns + 1)
                    work[column, entry], work[pivot_row, entry] =
                        work[pivot_row, entry], work[column, entry]
                end
            end
            for row in (column + 1):equations
                iszero(work[row, column]) && continue
                factor = work[row, column] / work[column, column]
                IS.finite_interval(factor) || return (:rank, nothing)
                for entry in (column + 1):(unknowns + 1)
                    work[row, entry] -= factor * work[column, entry]
                    IS.finite_interval(work[row, entry]) || return (:rank, nothing)
                end
                # The eliminated coefficient is identically zero in every point system.
                work[row, column] = T(0)
            end
        end

        # A remaining right-hand side excluding zero proves incompatibility.
        for row in (unknowns + 1):equations
            IS.zero_excluded(work[row, unknowns + 1]) &&
                return (:stationarity, nothing)
        end

        multipliers = Vector{T}(undef, unknowns)
        for row in unknowns:-1:1
            right = work[row, unknowns + 1]
            for column in (row + 1):unknowns
                right -= work[row, column] * multipliers[column]
            end
            multipliers[row] = right / work[row, row]
            IS.finite_interval(multipliers[row]) || return (:rank, nothing)
        end
        return (:ok, multipliers)
    end
end

end
