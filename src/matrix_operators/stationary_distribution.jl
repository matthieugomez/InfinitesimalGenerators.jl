function _resolve_rebirth_argument(rebirth, ψ, default)
    if ψ !== nothing
        Base.depwarn("the `ψ` keyword argument of `stationary_distribution` is deprecated; use `rebirth` instead", :stationary_distribution)
        rebirth === nothing || throw(ArgumentError("pass only one of `rebirth` and `ψ`"))
        return ψ
    end
    return rebirth === nothing ? default : rebirth
end

"""
    stationary_distribution(𝔸::AbstractMatrix; δ = 0.0, rebirth = Ones(size(𝔸, 1)))

Compute the stationary distribution corresponding to the generator matrix `𝔸` — the
solution of the Kolmogorov forward equation `𝔸'g = 0`, normalized to sum to one.

The result is a vector of probability *masses*, one per state — `sum(g) == 1` with no
grid weights — so expectations are unweighted dot products `sum(g .* f)`. To get a
*density* for a discretized diffusion, divide the masses by the cell widths of the
grid.

The process may have transient states: they get zero mass. If it has several closed classes
of states, the stationary distribution is not unique and an `ArgumentError` says so.

With a death rate `δ > 0` and a rebirth distribution `ψ` given by `rebirth`, returns
instead the resolvent `(δI - 𝔸')⁻¹ δψ` — the stationary distribution when units die at
rate `δ` and are reborn with distribution `ψ`.
"""
function stationary_distribution(𝔸::AbstractMatrix; δ = 0.0, rebirth = nothing, ψ = nothing)
    rebirth = _resolve_rebirth_argument(rebirth, ψ, Ones(size(𝔸, 1)))
    size(𝔸, 1) == size(𝔸, 2) || throw(DimensionMismatch("𝔸 must be a square generator matrix"))
    δ >= 0 || throw(ArgumentError("δ needs to be nonnegative"))
    n = size(𝔸, 1)
    rebirth = vec(rebirth)
    length(rebirth) == n || throw(DimensionMismatch("𝔸 and rebirth should have the same length"))
    # an actual matrix rather than a lazy transpose, which is very slow for sparse matrices
    𝔸t = copy(𝔸')
    o = float(real(one(eltype(𝔸))))
    scale = max(o, maximum(abs, diag(𝔸)))
    # tighter than `_default_atol`: it only needs to absorb the rounding of generator assembly
    atol_generator = 1000 * eps(o) * scale
    if δ > 0
        g = abs.((δ * I - 𝔸t) \ (δ * collect(rebirth)))
    elseif maximum(abs, 𝔸 * fill(o, n)) < atol_generator
        check_metzler(𝔸)
        # 𝔸'g = 0 only determines g up to scale. Pin down the scale by killing units at rate c
        # in a single state k, where they are immediately reborn: this leaves the distribution
        # unchanged, but the system (c eₖeₖ' - 𝔸')g = c eₖ is nonsingular, with gₖ = 1.
        # State k must have non-negligible mass (gₖ = 1 is impossible in a transient state), so
        # take the largest mass in the resolvent for a tiny death rate.
        k = argmax(abs.((atol_generator * I - 𝔸t) \ fill(o, n)))

        # The solution is unique if and only if k can be reached from every state. Walk
        # backward from k: column j of 𝔸 stores the states that jump to j.
        𝔸s = sparse(𝔸)
        reaches_k = falses(n)
        reaches_k[k] = true
        stack = [k]
        while !isempty(stack)
            j = pop!(stack)
            for p in nzrange(𝔸s, j)
                i = rowvals(𝔸s)[p]
                if !reaches_k[i] && !iszero(nonzeros(𝔸s)[p])
                    reaches_k[i] = true
                    push!(stack, i)
                end
            end
        end
        all(reaches_k) ||
            throw(ArgumentError("the generator is reducible: state $k cannot be reached from " *
                "state $(findfirst(!, reaches_k)), so the stationary distribution is not unique. " *
                "Restrict the process to a single communicating class."))

        killing = [i == k ? scale : zero(scale) for i in 1:n]
        g = abs.((Diagonal(killing) - 𝔸t) \ killing)
    else
        η, g = principal_eigenvalue(𝔸t)
        # tolerance scaled by the size of the diagonal, as in `check_generator`
        abs(η) <= _default_atol(𝔸) ||
            @warn "Principal Eigenvalue does not seem to be zero (η = $η); `𝔸` may not be a generator (transition-rate) matrix"
    end
    total_mass = sum(g)
    isfinite(total_mass) && total_mass > 0 || throw(ArgumentError("stationary distribution has zero or non-finite mass; pass a positive rebirth distribution when δ > 0"))
    g ./ total_mass
end
