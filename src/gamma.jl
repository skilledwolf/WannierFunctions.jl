# Localisation at Γ with real Wannier functions.
#
# With real orbitals the overlaps M(b) are complex symmetric and the gauge is a real orthogonal
# matrix O. The sweeps lower Ω_I + Ω_OD by raising Σ_b w_b Σ_n |(OᵀM(b)O)_nn|² (Ω_D, which is small
# at the minimum, is not part of the objective). This is the joint approximate diagonalisation of the real symmetric matrices √w Re M(b), √w Im M(b) by Jacobi
# rotations: Cardoso & Souloumiac, SIAM J. Matrix Anal. Appl. 17, 161 (1996); Gygi, Fattebert &
# Schwegler, Comput. Phys. Commun. 155, 1 (2003).

"""
Real symmetric matrices to diagonalise jointly, as `A[p, m, n]` with p running over the real and
imaginary parts of √w M(b) for one half of the ±b pairs. p comes first because every step of the
Jacobi method sums over it.
"""
function _gamma_matrices(M::Array{ComplexF64,4}, bv::BVectors)
    nw = size(M, 1)
    nhalf = size(M, 3) ÷ 2
    A = Array{Float64,3}(undef, 2nhalf, nw, nw)
    for n in 1:nw, m in 1:nw, b in 1:nhalf
        w = bv.wb[b, 1]
        # A negative weight (higher-order meshes) would need a minimisation for that b.
        w >= 0 || error("gamma_only requires positive b-vector weights")
        z = sqrt(w) * (M[m, n, b, 1] + M[n, m, b, 1]) / 2
        A[2b-1, m, n], A[2b, m, n] = reim(z)
    end
    return A
end

"(x, y) ← (c x + s y, c y − s x), elementwise."
function _rotate_pair!(x, y, c::Float64, s::Float64)
    @inbounds @simd for i in eachindex(x, y)
        xi, yi = x[i], y[i]
        x[i] = c * xi + s * yi
        y[i] = c * yi - s * xi
    end
end

"""
Angle of the rotation in the plane (i, j) that maximises Σ_p (A_ii² + A_jj²). With
h = A_ii − A_jj, Σ_p h² varies as const + (α−β)/2·cos 4t + γ·sin 4t. Returns 0 if the pair is
degenerate to within `floor`, where the angle would only follow rounding noise.
"""
function _jacobi_angle(A::Array{Float64,3}, i::Int, j::Int, floor::Float64)
    α = β = γ = 0.0
    @inbounds @simd for p in axes(A, 1)
        h = A[p, i, i] - A[p, j, j]
        o = A[p, i, j]
        α += h^2
        β += 4 * o^2
        γ += 2 * h * o
    end
    return hypot(α - β, 2γ) <= floor ? 0.0 : atan(2γ, α - β) / 4
end

"One sweep of Jacobi rotations over all pairs, A ← JᵀAJ and O ← O·J."
function _jacobi_sweep!(A::Array{Float64,3}, O::Matrix{Float64})
    nw = size(O, 1)
    floor = eps() * sum(abs2, A) / nw
    for i in 1:nw-1, j in i+1:nw
        t = _jacobi_angle(A, i, j, floor)
        iszero(t) && continue
        s, c = sincos(t)
        _rotate_pair!((@view A[:, :, i]), (@view A[:, :, j]), c, s)
        for n in 1:nw
            _rotate_pair!((@view A[:, i, n]), (@view A[:, j, n]), c, s)
        end
        _rotate_pair!((@view O[:, i]), (@view O[:, j]), c, s)
    end
    return O
end

"M̃(b) = OᵀM(b)O on the first half of the b-vectors, and the adjoints on the opposite half."
function _gamma_rotated_overlaps(M::Array{ComplexF64,4}, O::Matrix{Float64})
    Mrot = similar(M)
    nhalf = size(M, 3) ÷ 2
    for b in 1:nhalf
        Mrot[:, :, b, 1] = O' * (@view M[:, :, b, 1]) * O
        Mrot[:, :, nhalf+b, 1] = (@view Mrot[:, :, b, 1])'
    end
    return Mrot
end

"""
Γ-only localiser: Jacobi sweeps over real rotations of the real gauge `U0`. One iteration is one
sweep over all pairs. `Mrot0` and `bv` hold the closed set of b-vectors, slot nb/2+i being the
opposite of slot i. The guides do not steer the rotations; they only choose the log branch of the
centres and spreads.
"""
function _localize_gamma(U0::Array{ComplexF64,3}, Mrot0::Array{ComplexF64,4}, bv::BVectors;
                         num_iter::Int=100, conv_tol::Float64=CONV_TOL_DEFAULT,
                         conv_window::Int=-1, verbose::Bool=false,
                         guides::Union{Nothing,Matrix{Float64}}=nothing, kwargs...)
    size(U0, 3) == 1 || error("gamma_only requires a single k-point (got $(size(U0, 3)))")
    maximum(abs ∘ imag, U0) < 1e-8 || error("gamma_only requires a real initial gauge")
    A = _gamma_matrices(Mrot0, bv)
    O = Matrix{Float64}(I, size(U0, 2), size(U0, 2))
    Mrot = copy(Mrot0)
    sr = compute_spread(Mrot, bv; guides=guides)
    omega_trace = Float64[sr.Ω]
    converged = false
    iter = 0
    while iter < num_iter && !converged
        iter += 1
        _jacobi_sweep!(A, O)
        Mrot = _gamma_rotated_overlaps(Mrot0, O)
        sr = compute_spread(Mrot, bv; guides=guides)
        push!(omega_trace, sr.Ω)
        verbose && @info "sweep $iter" Ω=sr.Ω
        converged = conv_window > 1 && _settled(omega_trace, conv_window, conv_tol)
    end
    U = complex(reshape(real(U0[:, :, 1]) * O, size(U0)))
    return WannieriseResult(U, Mrot, sr, omega_trace, iter, converged)
end

"Real orthonormal basis of the column span of a (numerically conjugation-closed) complex
embedding; errors if the span is not real. Used to realify the Γ disentangled subspace."
function realify_subspace(Uopt::Matrix{ComplexF64})
    nb, nw = size(Uopt)
    F = svd(hcat(real.(Uopt), imag.(Uopt)))
    B = F.U[:, 1:nw]                                  # nb × nw real orthonormal
    resid = maximum(abs.(Uopt .- B * (B' * Uopt)))
    resid < 1e-8 || error("gamma_only: disentangled subspace is not conjugation-closed " *
                          "(realification residual $resid)")
    return B
end
