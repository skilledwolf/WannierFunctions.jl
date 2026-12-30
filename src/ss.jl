# The single-point-like spread functional of Stengel & Spaldin, PRB 73, 075121 (2006). The diagonal
# overlaps are averaged over k before the modulus is taken, Ω = Σ_n Σ_b w_b (1 − |M̄_nn(b)|²). This is
# the Γ-only spread of the equivalent supercell without its phase term Σ_b w_b φ_b² − r̄².
using LinearAlgebra

"""
    SSData

Match between the b-vector lists of different k-points: `same[b, k]` is the slot at k that holds the
vector `bvec[:, b, 1]`. The average over k in the Stengel–Spaldin functional runs at fixed b.
"""
struct SSData
    same::Matrix{Int}
end

"Match the b-vectors of every k-point to those of the first one."
function ss_data(bv::BVectors)
    vectors(k) = [SVector{3,Float64}(@view bv.bvec[:, b, k]) for b in 1:bv.nntot]
    slot(list, v) = something(findfirst(u -> norm(u - v) < 1e-8, list), 0)
    first_list = vectors(1)
    same = stack(slot.(Ref(vectors(k)), first_list) for k in axes(bv.bvec, 3))
    any(iszero, same) && error("ss_data: b-vector sets differ across k-points")
    # The gradient relies on b and −b both being present.
    all(v -> slot(first_list, -v) > 0, first_list) || error("ss_data: b-vector set not closed under −b")
    return SSData(same)
end

"k-averaged diagonal overlaps M̄_nn(b) in the uniform b-order (num_wann × nntot)."
function _mean_diagonal_overlaps(Mrot::Array{ComplexF64,4}, ss::SSData)
    nw, _, nntot, nk = size(Mrot)
    total = zeros(ComplexF64, nw, nntot)
    for k in 1:nk, b in 1:nntot
        slot = ss.same[b, k]
        for n in 1:nw
            total[n, b] += Mrot[n, n, slot, k]
        end
    end
    return total ./ nk
end

"""
    ss_spread(Mrot, bv, ss) -> SpreadResult

The SS objective and single-point centres. Only `Ω` (the objective) and `centres` are
meaningful during minimisation; the ΩI/OD/D fields are zeroed — the standard MV decomposition
is recomputed at the converged gauge for reporting.
"""
function ss_spread(Mrot::Array{ComplexF64,4}, bv::BVectors, ss::SSData)
    nw = size(Mrot, 1)
    Mbar = _mean_diagonal_overlaps(Mrot, ss)
    centres = zeros(3, nw)
    spreads = zeros(nw)
    for b in 1:bv.nntot
        w = bv.wb[b, 1]
        for n in 1:nw
            phase = angle(Mbar[n, b])
            for i in 1:3
                centres[i, n] -= w * bv.bvec[i, b, 1] * phase
            end
            spreads[n] += w * (1.0 - abs2(Mbar[n, b]))
        end
    end
    return SpreadResult(centres, spreads, sum(spreads), 0.0, 0.0, 0.0)
end

"""
    ss_gradient(Mrot, bv, ss) -> G

Gradient of the Stengel–Spaldin functional, with the conventions of [`omega_gradient`](@ref). From
δ|M̄_nn(b)|² = (2/N_k) Σ_k Re[conj(M̄_nn(b)) δM_nn(k,b)], M̄_nn(b) takes the place of M_nn(k,b) in
the modulus part of the spread gradient, and there is no phase part.
"""
function ss_gradient(Mrot::Array{ComplexF64,4}, bv::BVectors, ss::SSData)
    Mbar = _mean_diagonal_overlaps(Mrot, ss)
    weight = Array{ComplexF64,3}(undef, size(Mrot, 1), bv.nntot, size(Mrot, 4))   # w_b conj(M̄_nn)
    for k in axes(weight, 3), b in 1:bv.nntot
        weight[:, ss.same[b, k], k] .= bv.wb[b, 1] .* conj.(@view Mbar[:, b])
    end
    return _column_gradient((mnn, n, b, k) -> weight[n, b, k], Mrot)
end
