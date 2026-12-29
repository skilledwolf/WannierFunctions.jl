# Wannier interpolation: the lattice vectors R dual to the k-mesh, H(R), and band energies at
# arbitrary k from the Fourier sum over R (Souza, Marzari, Vanderbilt, PRB 65, 035109 (2001);
# minimal-distance images: Pizzi et al., J. Phys.: Condens. Matter 32, 165902 (2020)).
#
# A k-mesh N1×N2×N3 only sees R modulo the Born–von Kármán supercell with vectors N_i a_i. Both
# R sets below therefore ask one question: which images of a vector, under the supercell
# translations, are the shortest?

using LinearAlgebra
using StaticArrays

"""
    ShortestImage(lattice, mp_grid)

Search for the shortest images `v + T` of a vector over all supercell translations `T`.

A vector folded to supercell coordinates in [−½, ½]³ is no longer than half the longest body
diagonal, ρ. A vector of length ≤ ρ has |coordinate i| ≤ ρ|B_i|/2π, with B_i the reciprocal
vectors of the supercell. The few translations of `steps` thus reach every candidate, for any
cell shape.
"""
struct ShortestImage
    A::SMatrix{3,3,Float64,9}              # supercell vectors N_i a_i (columns), Å
    Ainv::SMatrix{3,3,Float64,9}
    steps::Vector{SVector{3,Int}}          # ascending lexicographic
end

function ShortestImage(lattice::Lattice, mp_grid::NTuple{3,Int})
    A = lattice.A * Diagonal(SVector{3,Float64}(mp_grid))
    Ainv = inv(A)
    ρ = maximum(norm(A * SVector(1, s, t)) for s in (-1, 1), t in (-1, 1)) / 2
    reach = ntuple(i -> floor(Int, ρ * norm(Ainv[i, :]) + 0.5 + 1e-6), 3)
    steps = [SVector(t1, t2, t3) for t1 in -reach[1]:reach[1] for t2 in -reach[2]:reach[2]
             for t3 in -reach[3]:reach[3]]
    return ShortestImage(A, Ainv, steps)
end

"Fold `v` into the supercell: `(w, n)` with `w = v + A·n` and coordinates in [−½, ½]."
function _fold(s::ShortestImage, v::SVector{3,Float64})
    n = -round.(Int, s.Ainv * v)
    return v + s.A * n, n
end

"""
    wigner_seitz(lattice, mp_grid; ws_search_size=2, tol=1e-5) -> (irvec, ndegen)

Lattice vectors R in the Wigner–Seitz cell of the supercell `mp_grid`, in ascending
lexicographic order, and the number `ndegen` of images equivalent to each (1 inside the cell,
more on its boundary). `Σ_R 1/ndegen(R)` is the number of k-points.

Squared lengths within `tol`² (Å²) of the shortest count as equal to it. The search is complete
for every cell, so `ws_search_size` has no effect; it is accepted for compatibility.
"""
function wigner_seitz(lattice::Lattice, mp_grid::NTuple{3,Int};
                      ws_search_size::Int=2, tol::Float64=1e-5)
    images = ShortestImage(lattice, mp_grid)
    N = SVector(mp_grid)
    found = Tuple{NTuple{3,Int},Int}[]
    dist2 = Vector{Float64}(undef, length(images.steps))
    # One residue class of the mesh at a time: its shortest members are the wanted R.
    for r3 in 0:N[3]-1, r2 in 0:N[2]-1, r1 in 0:N[1]-1
        r = SVector(r1, r2, r3)
        v, n = _fold(images, lattice.A * r)
        for (i, t) in enumerate(images.steps)
            dist2[i] = sum(abs2, v + images.A * t)
        end
        shortest = minimum(dist2)
        isclosest = dist2 .< shortest + tol^2
        for t in images.steps[isclosest]
            push!(found, (Tuple(r + N .* (n + t)), count(isclosest)))
        end
    end
    sort!(found)
    irvec, ndegen = first.(found), last.(found)
    return irvec, ndegen
end

"""
    build_hr(U, eig, kgrid, irvec) -> (Hr, Hk)

Wannier-gauge Hamiltonian in reciprocal space `Hk[:,:,k] = U_k† diag(ε_k) U_k` and its Fourier
transform to real space `Hr[:,:,R]` (undivided by ndegen). `U` is (num_wann × num_wann × nkpt),
`eig` is (num_bands × nkpt) with num_bands == num_wann for the isolated case.
"""
function build_hr(U::Array{ComplexF64,3}, eig::Matrix{Float64}, kgrid::KGrid,
                 irvec::Vector{NTuple{3,Int}})
    nw = size(U, 1); nk = size(U, 3); nr = length(irvec)
    Hk = Array{ComplexF64,3}(undef, nw, nw, nk)
    @maybe_threads (nk >= THREAD_MIN) for k in 1:nk
        Uk = @view U[:, :, k]
        Hk[:, :, k] = Uk' * Diagonal(@view eig[:, k]) * Uk
    end
    Hr = fourier_q_to_R(Hk, kgrid, irvec)
    return Hr, Hk
end

"""
    interpolate_hk(Hr, irvec, ndegen, kfrac) -> H

Interpolated Wannier-gauge Hamiltonian at a single fractional k-point `kfrac`
(num_wann × num_wann, Hermitian).
"""
function interpolate_hk(Hr::Array{ComplexF64,3}, irvec::Vector{NTuple{3,Int}},
                       ndegen::Vector{Int}, kfrac::SVector{3,Float64})
    nw = size(Hr, 1)
    H = zeros(ComplexF64, nw, nw)
    for ir in 1:length(irvec)
        R = SVector{3,Float64}(irvec[ir]...)
        fac = cis(TWOPI * dot(kfrac, R)) / ndegen[ir]
        @views H .+= fac .* Hr[:, :, ir]
    end
    return H
end

"""
    generate_kpath(win, lattice; bands_num_points=100) -> (kpts, xvals, labels, label_idx)

Sample the `kpoint_path` block of a `.win` in segment mode: each segment gets a point count
proportional to its length (the first segment gets `bands_num_points`), linearly interpolated in
fractional coordinates. `xvals` is the cumulative Cartesian path length (Å⁻¹). `labels`/`label_idx`
mark the special points for axis ticks.
"""
function generate_kpath(win::WinInput, lattice::Lattice; bands_num_points::Int=100)
    haskey(win.blocks, "kpoint_path") || return (SVector{3,Float64}[], Float64[], String[], Int[])
    segs = Tuple{String,SVector{3,Float64},String,SVector{3,Float64}}[]
    for ln in win.blocks["kpoint_path"]
        t = split(ln)
        length(t) >= 8 || continue
        push!(segs, (String(t[1]), SVector{3,Float64}(parse_f64.(t[2:4])...),
                     String(t[5]), SVector{3,Float64}(parse_f64.(t[6:8])...)))
    end
    isempty(segs) && return (SVector{3,Float64}[], Float64[], String[], Int[])
    seglen = [norm(lattice.B * (s[4] - s[2])) for s in segs]
    base = seglen[1] > 0 ? seglen[1] : 1.0
    # Halves round up, as in the band files of wannier90.x (Julia's default rounds them to even).
    npts = [max(1, round(Int, bands_num_points * l / base, RoundNearestTiesAway)) for l in seglen]

    kpts = SVector{3,Float64}[]; xvals = Float64[]; labels = String[]; lidx = Int[]
    x = 0.0
    for (i, s) in enumerate(segs)
        push!(labels, s[1]); push!(lidx, length(kpts) + 1)     # segment-start special point
        for j in 0:npts[i]-1
            f = j / npts[i]
            push!(kpts, s[2] + (s[4] - s[2]) * f)
            push!(xvals, x + seglen[i] * f)
        end
        x += seglen[i]
        # Emit the segment endpoint here only if the path does not continue smoothly into the next
        # segment (last segment, or a discontinuity where the next segment starts elsewhere). For a
        # continuous join, the shared point is emitted as the next segment's first sample.
        is_last = i == length(segs)
        continuous = !is_last && norm(segs[i+1][2] - s[4]) < 1e-6
        if is_last || !continuous
            push!(kpts, s[4]); push!(xvals, x)
            push!(labels, s[3]); push!(lidx, length(kpts))
        end
    end
    return kpts, xvals, labels, lidx
end

"""
    interpolate_bands(Hr, irvec, ndegen, kpts) -> eigs

Interpolated band energies (num_wann × npts, ascending per column) at fractional k-points `kpts`.
"""
function interpolate_bands(Hr::Array{ComplexF64,3}, irvec::Vector{NTuple{3,Int}},
                          ndegen::Vector{Int}, kpts::Vector{SVector{3,Float64}})
    nw = size(Hr, 1)
    eigs = Matrix{Float64}(undef, nw, length(kpts))
    @maybe_threads (length(kpts) >= 32) for ik in 1:length(kpts)
        H = interpolate_hk(Hr, irvec, ndegen, kpts[ik])
        eigs[:, ik] = eigvals(Hermitian((H + H') / 2))
    end
    return eigs
end

"""
    ws_translate_dist(irvec, centres, lattice, mp_grid; ws_search_size=2, tol=1e-5) -> closest

Minimal-distance images for each pair of Wannier functions (Pizzi et al. 2020; the keyword
`use_ws_distance`). `closest[i, j, ir]` lists, in ascending lexicographic order, every `R + T`
(T a supercell translation, `R = irvec[ir]`) for which function j in cell `R + T` is closest to
function i in the home cell. `centres` is 3 × num_wann, Cartesian Å.

Distances closer than `tol` (Å) count as equal; a pair at distance zero has one image. The
search is complete wherever the centres lie, so `ws_search_size` has no effect.
"""
function ws_translate_dist(irvec::Vector{NTuple{3,Int}}, centres::Matrix{Float64}, lat::Lattice,
                           mp_grid::NTuple{3,Int}; ws_search_size::Int=2, tol::Float64=1e-5)
    images = ShortestImage(lat, mp_grid)
    r = [SVector{3,Float64}(c) for c in eachcol(centres)]
    nw, nr = length(r), length(irvec)
    closest = Array{Vector{NTuple{3,Int}},3}(undef, nw, nw, nr)
    @maybe_threads (nr >= THREAD_MIN) for ir in 1:nr
        R = SVector(irvec[ir])
        for j in 1:nw, i in 1:nw
            v, n = _fold(images, r[j] - r[i] + lat.A * R)
            closest[i, j, ir] = _closest_images(images, v, R + SVector(mp_grid) .* n, mp_grid, tol)
        end
    end
    return closest
end

"Lattice vectors `R + T` whose separation `v + T` is minimal, given the folded separation `v`."
function _closest_images(images::ShortestImage, v::SVector{3,Float64}, R::SVector{3,Int},
                         mp_grid::NTuple{3,Int}, tol::Float64)
    shift(t) = Tuple(R + SVector(mp_grid) .* t)
    distance2(t) = sum(abs2, v + images.A * t)
    dmin2, imin = findmin(distance2, images.steps)
    dmin = sqrt(dmin2)
    dmin < tol && return [shift(images.steps[imin])]
    longest2 = (dmin + tol)^2
    return [shift(t) for t in images.steps if distance2(t) < longest2]
end

"Interpolated H(k') with the per-pair minimal-image (ws_distance) weighting."
function interpolate_hk_ws(Hr::Array{ComplexF64,3}, ndegen::Vector{Int},
                          closest::Array{Vector{NTuple{3,Int}}}, kfrac::SVector{3,Float64})
    nw = size(Hr, 1); nr = size(closest, 3)
    H = zeros(ComplexF64, nw, nw)
    for ir in 1:nr, jw in 1:nw, iw in 1:nw
        dl = closest[iw, jw, ir]
        nd = length(dl)
        acc = zero(ComplexF64)
        for R in dl
            acc += cis(TWOPI * dot(kfrac, SVector{3,Float64}(R...)))
        end
        H[iw, jw] += acc / (ndegen[ir] * nd) * Hr[iw, jw, ir]
    end
    return H
end

"""
    interpolate_bands_ws(Hr, irvec, ndegen, centres, lattice, mp_grid, kpts) -> eigs

Band interpolation with the `use_ws_distance=.true.` minimal-image improvement (the
user-guide default). `centres` are the (3 × num_wann) Cartesian Wannier centres.
"""
function interpolate_bands_ws(Hr::Array{ComplexF64,3}, irvec::Vector{NTuple{3,Int}},
                             ndegen::Vector{Int}, centres::Matrix{Float64}, lattice::Lattice,
                             mp_grid::NTuple{3,Int}, kpts::Vector{SVector{3,Float64}})
    closest = ws_translate_dist(irvec, centres, lattice, mp_grid)
    nw = size(Hr, 1)
    eigs = Matrix{Float64}(undef, nw, length(kpts))
    @maybe_threads (length(kpts) >= 32) for ik in 1:length(kpts)
        H = interpolate_hk_ws(Hr, ndegen, closest, kpts[ik])
        eigs[:, ik] = eigvals(Hermitian((H + H') / 2))
    end
    return eigs
end
