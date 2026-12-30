# Maximal localisation (Marzari & Vanderbilt, PRB 56, 12847 (1997)): the gradient of the spread
# with respect to the gauge, and two conjugate-gradient minimisers that update U ← U·exp(X) with
# X anti-Hermitian at each k.

using LinearAlgebra

"""
Eigenvalues and eigenvectors of the Hermitian matrix in the upper triangle of `H`, which is
overwritten. QR iteration, because the default solver of `eigen` (MRRR) can return vectors of nearly
equal eigenvalues that are orthogonal to 1e-8 only, and the gauge must stay unitary to rounding.
"""
_hermitian_eigen!(H::Matrix{ComplexF64}) = LAPACK.syev!('V', 'U', H)

"exp of an anti-Hermitian matrix `X`."
expm_antiherm(X::AbstractMatrix{ComplexF64}) = expm_all(reshape(Array(X), size(X)..., 1))[:, :, 1]

"Per-k anti-Hermitian generators → per-k unitary rotations."
expm_all(gen::Array{ComplexF64,3}) =
    expm_all!(Array{ComplexF64,3}(undef, size(gen)...), gen)

"In-place [`expm_all`](@ref): rotations into a preallocated `R` (chunked, gemm-buffered)."
function expm_all!(R::Array{ComplexF64,3}, gen::Array{ComplexF64,3})
    nw, _, nk = size(gen)
    threaded_ksum(
        (st, k) -> begin
            st.t1 .= im .* @view gen[:, :, k]        # i·X is Hermitian
            values, V = _hermitian_eigen!(st.t1)
            st.t2 .= V .* transpose(cis.(.-values))
            mul!((@view R[:, :, k]), st.t2, V')
        end,
        () -> (t1=zeros(ComplexF64, nw, nw), t2=zeros(ComplexF64, nw, nw)),
        nk)
    return R
end

"Apply gauge rotation `R[:,:,k]` in place: U ← U·R and M̃_{k,b} ← R_k† M̃_{k,b} R_{k+b}."
function apply_rotation!(U::Array{ComplexF64,3}, Mrot::Array{ComplexF64,4},
                        kpb::Matrix{Int}, R::Array{ComplexF64,3})
    nw, _, nk = size(U)
    nntot = size(Mrot, 3)
    # NB: Mrot[:, :, b, k] reads R at both k and its neighbour, but writes only slice (b, k),
    # and R is not mutated here — safe to run k-points concurrently.
    threaded_ksum(
        (st, k) -> begin
            Uk = @view U[:, :, k]
            mul!(st.t1, Uk, (@view R[:, :, k]))
            copyto!(Uk, st.t1)
            for b in 1:nntot
                kb = kpb[b, k]
                Mk = @view Mrot[:, :, b, k]
                mul!(st.t1, (@view R[:, :, k])', Mk)
                mul!(Mk, st.t1, (@view R[:, :, kb]))
            end
        end,
        () -> (t1=zeros(ComplexF64, nw, nw),),
        nk)
    return nothing
end

"""
    _column_gradient(factor, Mrot) -> G

Descent field of a spread functional that depends on the gauge only through the diagonal overlaps
M_nn(k,b). `factor(mnn, n, b, k)` returns the complex number c_n(k,b) by which such a functional
weights column n of M(k,b); then

    G_k = (4/N_k) A[ Σ_b M(k,b) diag(c(k,b)) ],     A[Y] = (Y − Y†)/2.

Derivation. Under U_k ← U_k exp(X_k), δM(k,b) = M X_{k+b} − X_k M. The set of b is closed under
b → −b and M(k+b,−b) = M(k,b)†, so both terms contribute equally to a real functional. For
δΩ = (2/N_k) Σ_{kbn} w_b Re[(−z̄_n − i q_n/M_nn) δM_nn] (modulus and phase parts) this gives
δΩ = −Re⟨G, X⟩ with c_n = w_b (z̄_n + i q_n/M_nn).
"""
function _column_gradient(factor::F, Mrot::Array{ComplexF64,4}) where {F}
    nw, _, nntot, nk = size(Mrot)
    G = zeros(ComplexF64, nw, nw, nk)
    @maybe_threads (nk >= THREAD_MIN) for k in 1:nk
        Gk = @view G[:, :, k]
        for b in 1:nntot
            _add_scaled_columns!(Gk, factor, Mrot, b, k)
        end
        _antihermitian_part!(Gk, 4 / nk)
    end
    return G
end

"Y ← Y + M(k,b)·diag(c), skipping the columns with c = 0."
function _add_scaled_columns!(Y, factor::F, Mrot, b::Int, k::Int) where {F}
    @inbounds for n in axes(Y, 2)
        c = factor(Mrot[n, n, b, k], n, b, k)::ComplexF64
        iszero(c) && continue
        @simd for m in axes(Y, 1)
            Y[m, n] += Mrot[m, n, b, k] * c
        end
    end
end

"Y ← scale·(Y − Y†)/2, in place."
function _antihermitian_part!(Y, scale::Float64)
    @inbounds for n in axes(Y, 2), m in 1:n
        y = (scale / 2) * (Y[m, n] - conj(Y[n, m]))
        Y[m, n] = y
        Y[n, m] = -conj(y)
    end
end

"""
Column weight c_n = w_b (M̄_nn + i q/M_nn) of the spread functionals built on ⟨r²⟩_n; q is the phase
derivative φ_n + b·r_n. The phase of a vanishing overlap is undefined: such a pair has no phase term.
"""
@inline _spread_column_weight(mnn::ComplexF64, q::Float64, w::Float64) =
    iszero(mnn) ? 0.0im : w * (conj(mnn) + im * q / mnn)

"b·r_n for the b-vector `b` of k-point `k` and column `n` of the 3 × num_wann matrix `r`."
@inline _b_dot(bv::BVectors, b::Int, k::Int, r::Matrix{Float64}, n::Int) =
    @inbounds bv.bvec[1, b, k] * r[1, n] + bv.bvec[2, b, k] * r[2, n] + bv.bvec[3, b, k] * r[3, n]

"""
    omega_gradient(Mrot, bv, centres; guides=nothing) -> G

Gradient of the Marzari–Vanderbilt spread (PRB 56, 12847, Sec. IV) in the current gauge, given its
Wannier centres. `G[:, :, k]` is anti-Hermitian and points downhill: under
U_k ← U_k exp(s X_k/4W), W = Σ_b w_b, the spread changes at the rate −Re⟨G, X⟩/4W.
`guides` selects the branch of Im ln M_nn, as in [`compute_spread`](@ref).
"""
function omega_gradient(Mrot::Array{ComplexF64,4}, bv::BVectors, centres::Matrix{Float64};
                        guides::Union{Nothing,Matrix{Float64}}=nothing)
    return _column_gradient(Mrot) do mnn, n, b, k
        φ = _guided_imln(mnn, guides, n, bv.bvec[1, b, k], bv.bvec[2, b, k], bv.bvec[3, b, k])
        q = φ + _b_dot(bv, b, k, centres, n)
        _spread_column_weight(mnn, q, bv.wb[b, k])
    end
end

"""
    _precond_filter(G, pc, total_spread, nw) -> Gp

Preconditioned gradient: damp the long-range part of `G` in real space, in the spirit of kinetic
preconditioning (Payne et al., RMP 64, 1045 (1992)). Gradient components at a lattice vector R much
longer than a Wannier function are the stiff ones. The filter is the Lorentzian
f(R) = 1/(1 + |R|²/L²), where L² is ten times the mean spread `total_spread/nw`. f is even and positive,
so `Gp` stays anti-Hermitian and Re⟨Gp, G⟩ > 0.

`pc = (; kfrac, irvec, ndegen, Rcart)` describes the k-mesh and its Wigner–Seitz supercell.
"""
function _precond_filter(G::Array{ComplexF64,3}, pc::NamedTuple, total_spread::Float64, nw::Int)
    nk = size(G, 3)
    L2 = 10 * total_spread / nw
    phase = [cispi(2 * dot(R, k)) for R in pc.irvec, k in pc.kfrac]       # e^{ik·R}, (R, k)
    GR = reshape(G, :, nk) * phase'
    for (iR, R) in enumerate(pc.Rcart)
        GR[:, iR] .*= 1 / (nk * pc.ndegen[iR] * (1 + sum(abs2, R) / L2))
    end
    return reshape(GR * phase, size(G))
end

"""
    _parabola_minimum(Ω0, slope, Ωt, step) -> Union{Float64,Nothing}

Stationary point of the parabola with value `Ω0` and derivative `slope` at 0 and value `Ωt` at
`step`. `nothing` if the curvature is lost in rounding or the point does not lie ahead.
"""
function _parabola_minimum(Ω0::Float64, slope::Float64, Ωt::Float64, step::Float64)
    bend = Ωt - Ω0 - slope * step                 # curvature term × step²
    abs(bend) <= 4 * eps(abs(Ω0)) && return nothing
    s = -slope * step^2 / (2 * bend)
    return s > 0 ? s : nothing
end

"Result of a wannierisation run."
struct WannieriseResult
    U::Array{ComplexF64,3}         # final gauge (num_wann × num_wann × nkpt, applied on projections)
    Mrot::Array{ComplexF64,4}      # final gauge-rotated overlaps
    spread::SpreadResult           # final centres / spreads / Ω decomposition
    omega_trace::Vector{Float64}   # total Ω at iteration 0,1,…,num_iter
    niter::Int
    converged::Bool
end

"""
    wannierise(model; algorithm=:rcg, num_iter=(algorithm === :rcg ? 1000 : 100), ...) -> WannieriseResult

Minimise the Wannier spread starting from the Löwdin-projected gauge (isolated-bands case,
num_bands == num_wann). `algorithm = :rcg` (default) uses Riemannian conjugate gradient with a
true convergence criterion (`num_iter` is a maximum); `algorithm = :w90` follows the same iterates
as `wannier90.x` to within rounding (fixed `num_iter` iterations unless `conv_window > 1`).
"""
function wannierise(model::Model; algorithm::Symbol=:rcg,
                    num_iter::Int=default_num_iter(algorithm), sitesym=nothing, kwargs...)
    U0 = initial_gauge(model.A)
    # site_symmetry: symmetrise the initial gauge so the whole trajectory stays symmetry-adapted.
    # The reconstruction U(Rk) = d_band·U(k)·d_wann† uses the band representation on the left
    # (for the isolated case d_band is the original .dmn band-rep; the rotation/gradient use
    # d_wann on both sides, keeping the relation invariant under U ← U·R).
    sitesym === nothing || symmetrize_u!(U0, sitesym, sitesym.d_band, sitesym.d_wann)
    Mrot0 = rotate_overlaps(model.M, U0, model.bvectors.kpb)
    return localize(U0, Mrot0, model.bvectors; algorithm=algorithm, num_iter=num_iter,
                    sitesym=sitesym, kwargs...)
end

"""
    localize(U0, Mrot0, bv; algorithm=:rcg, kwargs...) -> WannieriseResult

Run the spread minimisation from an initial square gauge `U0` (num_wann × num_wann × nkpt) and
its gauge-rotated overlaps `Mrot0`. Shared by the isolated-bands path (`wannierise`) and the
post-disentanglement handoff. Ω_I is invariant under this step.

`algorithm`:
- `:rcg` — Riemannian Polak–Ribière+ conjugate gradient on the product-of-unitaries manifold,
  parabolic-model line search with Armijo backtracking safeguard, convergence when |ΔΩ| stays
  below `conv_tol` (default 1e-10 Ų) for `conv_window` (default 3) iterations. If the search runs
  into a zero of a diagonal overlap, where Ω is not smooth, it takes one step that may raise Ω
  and goes on; the lowest state found is returned. Modern default.
- `:w90` — Fletcher–Reeves CG with a parabolic line search and a fixed number of iterations
  (convergence is only checked if `conv_window > 1`). Its iterates equal those of `wannier90.x` to
  within rounding, not bit for bit. Use it to compare runs of the two programs.
- `:gamma` — Jacobi rotations of a real gauge, for Γ-only calculations.
"""
function localize(U0::Array{ComplexF64,3}, Mrot0::Array{ComplexF64,4}, bv::BVectors;
                  algorithm::Symbol=:rcg, kwargs...)
    algorithm === :w90 && return _localize_w90(U0, Mrot0, bv; kwargs...)
    algorithm === :rcg && return _localize_rcg(U0, Mrot0, bv; kwargs...)
    algorithm === :gamma && return _localize_gamma(U0, Mrot0, bv; kwargs...)
    error("unknown localisation algorithm $algorithm (expected :rcg, :w90 or :gamma)")
end

const FR_MAX_RATIO = 3.0          # restart when the gradient norm grows by more than this

"Whether the last `window` changes in `trace` are all at most `tol` in magnitude."
_settled(trace::Vector{Float64}, window::Int, tol::Float64) =
    length(trace) > window &&
    all(i -> abs(trace[i] - trace[i-1]) <= tol, lastindex(trace)-window+1:lastindex(trace))

"""
Nonlinear conjugate gradients (Fletcher & Reeves, Comput. J. 7, 149 (1964)) with one trial step and
one parabolic step per iteration, without a check that Ω decreases. The iterates
equal those of `wannier90.x` to within rounding.
"""
function _localize_w90(U0::Array{ComplexF64,3}, Mrot0::Array{ComplexF64,4}, bv::BVectors;
                  num_iter::Int=100, trial_step::Float64=2.0, num_cg_steps::Int=5,
                  conv_tol::Float64=CONV_TOL_DEFAULT, conv_window::Int=-1,
                  verbose::Bool=false,
                  guides::Union{Nothing,Matrix{Float64}}=nothing,
                  precond::Union{Nothing,NamedTuple}=nothing, slwf=nothing, sitesym=nothing,
                  ss=nothing)
    slwf === nothing || error("SLWF+C requires algorithm = :rcg (the Ω_C objective path)")
    sitesym === nothing || error("site_symmetry requires algorithm = :rcg")
    kpb = bv.kpb
    nw = size(U0, 1)
    nk = size(U0, 3)
    wbtot = sum(@view bv.wb[:, 1])
    # Stengel–Spaldin: swap in the single-point objective and its gradient; the optimiser
    # (trial step + parabolic fit, FR-CG) is the same. This surface has several minima, and the
    # path decides which one is reached.
    _spread(M) = ss === nothing ? compute_spread(M, bv; guides=guides) : ss_spread(M, bv, ss)
    _grad(M, centres) = ss === nothing ? omega_gradient(M, bv, centres; guides=guides) :
                                         ss_gradient(M, bv, ss)

    U = copy(U0)
    Mrot = copy(Mrot0)
    sr = _spread(Mrot)
    omega_trace = Float64[sr.Ω]
    verbose && @info "iter 0" Ω=sr.Ω ΩI=sr.ΩI ΩOD=sr.ΩOD ΩD=sr.ΩD

    # Move along the current direction by `s` (in units of the generator d/4W).
    gen = similar(U); rot = similar(U)
    function advance!(d, s)
        gen .= d .* (s / 4wbtot)
        apply_rotation!(U, Mrot, kpb, expm_all!(rot, gen))
        return _spread(Mrot)
    end
    inner(A, B) = real(dot(A, B))                 # Re Σ_k tr(A_k† B_k)

    d = zeros(ComplexF64, size(U))
    gp_prev = 0.0                                 # ⟨p, g⟩ of the previous iteration
    nconj = 0                                     # conjugate iterations since the last restart
    converged = false
    iter = 0
    while iter < num_iter && !converged
        iter += 1
        g = _grad(Mrot, sr.centres)
        p = precond === nothing ? g : _precond_filter(g, precond, sr.Ω, nw)

        # Fletcher–Reeves direction, restarted from p when conjugacy is worn out or meaningless.
        gp = inner(p, g)
        β = gp_prev > eps() ? gp / gp_prev : 0.0
        (nconj >= num_cg_steps || β > FR_MAX_RATIO) && (β = 0.0)
        nconj = β == 0 ? 0 : nconj + 1
        d .= p .+ β .* d
        gp_prev = gp
        if inner(g, d) <= 0                       # not downhill: steepest descent, always downhill
            d .= g
            nconj = 0
        end

        # Trial step, then on to the minimum of the parabola through it. Both moves share one
        # generator, so they commute and the second only covers the remaining distance.
        slope = -inner(g, d) / 4wbtot
        Ω_old = sr.Ω
        sr = advance!(d, trial_step)
        s = _parabola_minimum(Ω_old, slope, sr.Ω, trial_step)
        s === nothing || (sr = advance!(d, s - trial_step))

        push!(omega_trace, sr.Ω)
        verbose && @info "iter $iter" Ω=sr.Ω ΔΩ=sr.Ω-Ω_old step=something(s, trial_step)
        converged = conv_window > 1 && _settled(omega_trace, conv_window, conv_tol)
    end

    # Stengel–Spaldin: report the standard MV decomposition at the converged gauge.
    ss === nothing || (sr = compute_spread(Mrot, bv))
    return WannieriseResult(U, Mrot, sr, omega_trace, iter, converged)
end

# ---------------------------------------------------------------------------
# :rcg — Riemannian Polak–Ribière+ conjugate gradient on ∏_k U(N).
#
# The localisation problem is optimisation over the product of unitary groups; anti-Hermitian
# matrices are the Lie algebra (tangent space at identity), and U ← U·exp(s·X) moves along the
# geodesic generated by X. `omega_gradient` returns the field G with dΩ/ds along exp(s·X/(4w_tot))
# equal to −Re⟨G,X⟩/(4w_tot), i.e. +G is the steepest-descent generator. Steps s are measured in
# the unit 1/(4w_tot) in both conjugate-gradient algorithms, so their scales are comparable.
#
# G carries a factor 1/N_k, so the optimal step s grows with the k-mesh (hundreds on a 6×6×6
# mesh). Steps are therefore bounded by the rotation they produce, never by a fixed number: a
# fixed ceiling throttles the search on dense meshes until it stalls near saddle points.
# ---------------------------------------------------------------------------

const RCG_MAX_ROTATION = 1.0      # largest ‖s·d_k/4w_tot‖_F of a trial step, over k

# Ω is not smooth where a diagonal overlap M_nn vanishes: its phase winds around the zero and the
# gradient grows like 1/|M_nn|. A descent that runs into such a point can only take ever smaller
# steps, although Ω is not at a minimum (seen for ferromagnetic iron). The search then leaves the
# point with one step along a gradient without the singular part, whatever that does to Ω, and
# goes on from there. The best state is kept, so the result is never worse than without the step.
const RCG_MAX_ESCAPES = 20        # escapes in a row that do not lower the best Ω
const RCG_ESCAPE_ROTATION = 0.1   # largest rotation of an escape step, as RCG_MAX_ROTATION
const RCG_SINGULAR_OVERLAP = 0.05 # |M_nn| below which the phase term of the gradient is damped
const RCG_STATIONARY_SLOPE = 1e-6 # steepest |dΩ/ds| above which a search that stands still is stuck

"Gradient field of Ω with the 1/M_nn of small overlaps replaced by M̄_nn/δ², δ = RCG_SINGULAR_OVERLAP."
function _regular_gradient(Mrot::Array{ComplexF64,4}, bv::BVectors, centres::Matrix{Float64})
    return _column_gradient(Mrot) do mnn, n, b, k
        q = imag(log(mnn)) + _b_dot(bv, b, k, centres, n)
        bv.wb[b, k] * conj(mnn) * (1 + im * q / max(abs2(mnn), RCG_SINGULAR_OVERLAP^2))
    end
end

"Largest Frobenius norm of the generators `d[:, :, k]`."
_max_generator_norm(d) = maximum(k -> norm(@view d[:, :, k]), axes(d, 3))

function _localize_rcg(U0::Array{ComplexF64,3}, Mrot0::Array{ComplexF64,4}, bv::BVectors;
                       num_iter::Int=1000, trial_step::Float64=2.0,
                       conv_tol::Float64=CONV_TOL_DEFAULT, conv_window::Int=3,
                       verbose::Bool=false, num_cg_steps::Int=0,
                       guides::Union{Nothing,Matrix{Float64}}=nothing,
                       precond::Union{Nothing,NamedTuple}=nothing,
                       slwf=nothing, sitesym=nothing,
                       ss=nothing)                      # num_cg_steps/guides/precond: :w90-only
    (guides === nothing && precond === nothing) ||
        error("guiding_centres / precond require algorithm = :w90")
    (ss === nothing || slwf === nothing) || error("use_ss_functional is incompatible with SLWF+C")
    kpb = bv.kpb
    wbtot = sum(@view bv.wb[:, 1])
    fourw = 4.0 * wbtot

    U = copy(U0)
    Mrot = copy(Mrot0)
    sr = ss === nothing ? compute_spread(Mrot, bv; slwf=slwf) : ss_spread(Mrot, bv, ss)
    omega_trace = Float64[sr.Ω]

    inner(A, B) = real(dot(A, B))            # Re Σ_k tr(A_k† B_k)

    G_prev = zeros(ComplexF64, size(U))
    d = zeros(ComplexF64, size(U))
    # line-search buffers, reused across iterations and backtracking trials
    gen = zeros(ComplexF64, size(U))
    Rbuf = zeros(ComplexF64, size(U))
    Ut = similar(U); Mt = similar(Mrot)
    Uo = similar(U); Mo = similar(Mrot)
    step = trial_step
    history = fill(Inf, max(conv_window, 1))
    converged = false
    iter = 0
    restart = true                            # next direction: steepest descent
    best = nothing                            # (U, Mrot, sr) before an escape step
    escapes = 0
    settled = false                           # Ω has stopped changing
    stuck = false                             # the search is at a zero of an overlap
    while iter < num_iter || settled
        iter += 1
        G = ss !== nothing ? ss_gradient(Mrot, bv, ss) :
            slwf === nothing ? omega_gradient(Mrot, bv, sr.centres) : slwf_gradient(Mrot, bv, slwf)
        sitesym === nothing || symmetrize_gradient!(G, sitesym)   # project onto symmetric tangent
        gnorm2 = inner(G, G)
        if gnorm2 < 1e-24                     # stationary point
            converged = true
            iter -= 1
            break
        end
        if settled
            # A minimum, unless the gradient is still large: then the steps are tiny because the
            # search is stuck at a zero of an overlap.
            converged = gnorm2 / fourw < RCG_STATIONARY_SLOPE
            iter -= converged
            (converged || iter > num_iter) && break
            settled = false
            stuck = true
        end
        if stuck
            if best === nothing || sr.Ω < best.sr.Ω - conv_tol
                best = (; U=copy(U), Mrot=copy(Mrot), sr)
                escapes = 0
            end
            escapes += 1
            escapes > RCG_MAX_ESCAPES && break
            d .= _regular_gradient(Mrot, bv, sr.centres)
            sitesym === nothing || symmetrize_gradient!(d, sitesym)
            sitesym === nothing || symmetrize_rotation!(d, sitesym)
            gen .= d .* (RCG_ESCAPE_ROTATION / _max_generator_norm(d))
            apply_rotation!(U, Mrot, kpb, expm_all!(Rbuf, gen))
            sr = compute_spread(Mrot, bv)
            push!(omega_trace, sr.Ω)
            verbose && @info "rcg iter $iter: left a singular point" Ω=sr.Ω
            step = trial_step
            fill!(history, Inf)
            restart = true
            stuck = false
            continue
        end

        # Polak–Ribière+ with automatic reset.
        if restart
            d .= G
            restart = false
        else
            β = max(0.0, inner(G, G .- G_prev) / inner(G_prev, G_prev))
            d .= G .+ β .* d
            # reset to steepest descent if not a descent direction
            inner(G, d) <= 0 && (d .= G)
        end
        G_prev = G
        # site_symmetry: propagate the (representative-k) rotation to the star so U stays
        # symmetry-adapted after the step.
        sitesym === nothing || symmetrize_rotation!(d, sitesym)

        slope = -inner(G, d) / fourw          # dΩ/ds at s=0 (negative)

        # Parabolic-model step (one trial evaluation), Armijo backtracking as safeguard.
        smax = RCG_MAX_ROTATION * fourw / _max_generator_norm(d)
        s = min(step, smax)
        local srt
        accepted = false
        for bt in 1:12
            gen .= d .* (s / fourw)
            expm_all!(Rbuf, gen)
            copyto!(Ut, U); copyto!(Mt, Mrot)
            apply_rotation!(Ut, Mt, kpb, Rbuf)
            srt = ss === nothing ? compute_spread(Mt, bv; slwf=slwf) : ss_spread(Mt, bv, ss)
            if srt.Ω <= sr.Ω + 1.0e-4 * s * slope    # Armijo sufficient decrease
                # one parabolic refinement through (0, sr.Ω), slope, (s, srt.Ω)
                denom = srt.Ω - sr.Ω - slope * s
                if denom > 0
                    s_opt = clamp(-slope * s^2 / (2 * denom), 0.1 * s, smax)
                    if abs(s_opt - s) > 1e-3 * s
                        gen .= d .* (s_opt / fourw)
                        expm_all!(Rbuf, gen)
                        copyto!(Uo, U); copyto!(Mo, Mrot)
                        apply_rotation!(Uo, Mo, kpb, Rbuf)
                        sro = ss === nothing ? compute_spread(Mo, bv; slwf=slwf) : ss_spread(Mo, bv, ss)
                        if sro.Ω < srt.Ω
                            Ut, Uo = Uo, Ut       # refined trial becomes the trial state
                            Mt, Mo = Mo, Mt
                            srt, s = sro, s_opt
                        end
                    end
                end
                accepted = true
                break
            end
            s *= 0.5
        end
        if !accepted
            # Line search cannot decrease Ω. With a vanishing slope this *is* convergence
            # (we are at the minimum to within line-search resolution), not a failure.
            converged = abs(slope) < 1e-9
            (converged || ss !== nothing || slwf !== nothing) && break
            stuck = true
            continue
        end

        old_om = sr.Ω
        U, Ut = Ut, U                         # swap buffer bindings: trial becomes current
        Mrot, Mt = Mt, Mrot
        sr = srt
        step = 2.0 * s                        # carry an adaptive initial step (bounded by smax)
        push!(omega_trace, sr.Ω)
        verbose && @info "rcg iter $iter" Ω=sr.Ω step=s

        history = circshift(history, -1)
        history[end] = sr.Ω - old_om
        if iter >= conv_window && all(h -> abs(h) <= conv_tol, history)
            settled = true
            if ss !== nothing || slwf !== nothing
                converged = true
                break
            end
        end
    end
    iter = min(iter, num_iter)

    if best !== nothing && best.sr.Ω < sr.Ω - conv_tol
        (; U, Mrot, sr) = best
        converged = false
    end

    # Stengel–Spaldin: the objective drove the minimisation; report the standard MV
    # decomposition at the converged gauge for the final state.
    ss === nothing || (sr = compute_spread(Mrot, bv))
    return WannieriseResult(U, Mrot, sr, omega_trace, iter, converged)
end

# :rcg stops by itself, so its limit is a generous maximum; `:w90` runs all its iterations.
default_num_iter(algorithm::Symbol) = algorithm === :rcg ? 1000 : 100
