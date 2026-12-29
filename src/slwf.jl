# Selectively localised Wannier functions with an optional constraint on their centres (SLWF+C):
# Wang, Lazar, Park, Millis & Marianetti, PRB 90, 165125 (2014).

"""
    SLWF

Selective-localisation controls: minimise the spread of Wannier functions `1..num`, with an
optional centre constraint (`constrain`) of strength `lambda` toward the Cartesian sites
`centres` (3×num).
"""
struct SLWF
    num::Int
    lambda::Float64
    constrain::Bool
    centres::Matrix{Float64}     # 3 × num (Cartesian Å)
end

"""
    slwf_omega(Mrot, bv, slwf) -> (; ΩC, centres)

The objective Ω_C = Σ_{n≤S} [⟨r²⟩_n − |r_n|² + λ|r_n − c_n|²] over the S selected functions (λ = 0
without a constraint), and the centres of all functions. Principal branch of Im ln M_nn.
"""
function slwf_omega(Mrot::Array{ComplexF64,4}, bv::BVectors, slwf::SLWF)
    nk = size(Mrot, 4)
    centres = slwf_centres(Mrot, bv)
    ΩC = 0.0
    for k in 1:nk, b in axes(Mrot, 3), n in 1:slwf.num
        mnn = Mrot[n, n, b, k]
        ΩC += bv.wb[b, k] * (1 - abs2(mnn) + angle(mnn)^2) / nk
    end
    for n in 1:slwf.num
        r = @view centres[:, n]
        ΩC -= sum(abs2, r)
        slwf.constrain && (ΩC += slwf.lambda * sum(abs2, r .- @view slwf.centres[:, n]))
    end
    return (; ΩC, centres)
end

"Standard MV Wannier centres of all WFs from the gauge-rotated overlaps (shared by the
SLWF+C objective and gradient — the gradient needs only the centres, not the full Ω_C)."
function slwf_centres(Mrot::Array{ComplexF64,4}, bv::BVectors)
    nw = size(Mrot, 1); nntot = size(Mrot, 3); nk = size(Mrot, 4)
    invNk = 1.0 / nk
    r = zeros(3, nw)
    for k in 1:nk, b in 1:nntot
        w = bv.wb[b, k]
        bb = SVector(bv.bvec[1, b, k], bv.bvec[2, b, k], bv.bvec[3, b, k])
        for n in 1:nw
            r[:, n] .-= (invNk * w * imag(log(Mrot[n, n, b, k]))) .* bb
        end
    end
    return r
end

"""
    slwf_gradient(Mrot, bv, slwf) -> G

Gradient of Ω_C, with the conventions of [`omega_gradient`](@ref). Only the selected columns
contribute. The constraint changes −2 r_n·δr_n into −2[(1−λ) r_n + λ c_n]·δr_n, so the gradient is
that of the spread with r_n replaced by this mixture.
"""
function slwf_gradient(Mrot::Array{ComplexF64,4}, bv::BVectors, slwf::SLWF)
    pull = slwf_centres(Mrot, bv)[:, 1:slwf.num]
    if slwf.constrain                             # without a constraint `slwf.centres` may be empty
        pull .= (1 - slwf.lambda) .* pull .+ slwf.lambda .* slwf.centres
    end
    return _column_gradient(Mrot) do mnn, n, b, k
        n > slwf.num && return 0.0im
        q = angle(mnn) + _b_dot(bv, b, k, pull, n)
        _spread_column_weight(mnn, q, bv.wb[b, k])
    end
end
