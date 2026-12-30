"""
    principal_eigenvalue(𝔸; r0 = ones(size(𝔸, 1)), η0 = nothing, maxiter = 100, tol = 1e-12)

Compute the principal eigenvalue and eigenvector of a Metzler matrix 𝔸
(i.e. a matrix with non-negative off-diagonal entries), returned as a tuple `(η, r)`.
The eigenvector has unit Euclidean norm.

By Perron-Frobenius, the eigenvalue η with largest real part is real,
and the corresponding eigenvector r is positive. Metzlerity is what makes this
hold — generators and tilted generators both satisfy it — so the matrix is checked on
entry, with a warning if an off-diagonal entry is negative (results may still be accurate
when the violation is small).

The method is Noda iteration (Noda 1971): inverse iteration in which each shift is an upper
bound on η, so that it converges to the principal eigenvalue rather than to another one. If
𝔸 is reducible (some states do not communicate), η is still well defined but the
eigenvector may not be unique.

`r0` is an initial guess for the eigenvector and `η0` for the eigenvalue; by default, the
iteration starts from the largest row sum. For tridiagonal 𝔸, each iteration costs O(n).
"""
function principal_eigenvalue(𝔸::AbstractMatrix; r0 = ones(size(𝔸, 1)), η0 = nothing, maxiter = 100, tol = 1e-12)
    check_metzler(𝔸)
    if 𝔸 isa Union{Adjoint, Transpose}
        # the sparse solver needs an actual matrix, not a lazy transpose
        𝔸 = copy(𝔸)
    end
    o = float(real(one(eltype(𝔸))))
    # size of the rounding errors made when multiplying by 𝔸
    rounding = 100 * eps(o) * max(o, maximum(abs, diag(𝔸)))

    # Noda iteration.
    #
    # Inverse iteration solves (σI - 𝔸)w = r and replaces r by w, normalized. It converges to
    # the eigenvector whose eigenvalue is closest to the shift σ, so everything hinges on σ.
    # The usual choice, the Rayleigh quotient σ = r'𝔸r, converges fast but can converge to the
    # wrong eigenvalue: when r is still far from the principal eigenvector, r'𝔸r is an average
    # of 𝔸 over states, which can lie well below η and next to another eigenvalue. This can
    # happen when growth is non-monotone in the state.
    #
    # Noda's shift avoids this. For any positive vector r (Collatz-Wielandt),
    #     min_i (𝔸r)_i / r_i  ≤  η  ≤  max_i (𝔸r)_i / r_i.
    # (If x_t is the Markov process and 𝔸 its tilted generator, (𝔸r)_i / r_i is the local growth
    # rate of r in state i, and the long-run growth rate η lies between the lowest and the
    # highest local growth rates.) Take the upper bound as the shift. Then:
    # - no eigenvalue is above σ, so the closest one to σ is η;
    # - σI - 𝔸 is an M-matrix, so its inverse is non-negative: w is positive whenever r is, and
    #   the bounds hold again at the next step;
    # - the upper bound decreases at each step, and converges quadratically to η;
    # - the gap between the two bounds measures the error on η, which gives a stopping rule.
    r = collect(float.(r0)) .* o
    r = r ./ sqrt(r' * r)
    if η0 === nothing
        # the upper bound for r = ones
        shift = maximum(𝔸 * fill(o, size(𝔸, 2)))
    else
        # `η0` need not be an upper bound: |w| is positive, so the next shift is one anyway
        shift = float(η0) * o
    end
    η = shift
    upper = oftype(o, Inf)
    converged = false
    # With dual numbers (automatic differentiation), convergence is assessed on values, and
    # derivatives lag behind: take a few extra steps for first and second derivatives to
    # converge too.
    extra_steps = o isa AbstractFloat ? 0 : 5
    for _ in 1:maxiter
        # stay slightly above the bound: at convergence, σI - 𝔸 would be singular. Extra steps
        # stay further above, since rounding errors on derivatives scale with 1 / (σ - η).
        margin = (converged ? 1e-9 : tol) * (1 + abs(shift)) + rounding
        w = ((shift + margin) * I - 𝔸) \ r
        # w is positive up to rounding and underflow
        r = max.(abs.(w) ./ sqrt(w' * w), floatmin(eps(o)) / eps(o))
        𝔸r = 𝔸 * r
        η_old, η = η, (r' * 𝔸r) / (r' * r)
        lower_new, upper_new = extrema(𝔸r ./ r)
        if converged
            extra_steps -= 1
        else
            atol = tol * (1 + abs(η)) + rounding
            # The second condition is for reducible matrices: `lower_new` can remain below η
            # because it picks up states that do not communicate with the principal ones.
            converged = (upper_new - lower_new <= atol) ||
                (upper_new >= upper - atol && abs(η - η_old) <= atol)
        end
        converged && extra_steps == 0 && return η, r
        upper = min(upper, upper_new)
        shift = converged ? η : upper
    end
    @warn "Inverse iteration did not converge in $maxiter iterations"
    return η, r
end
