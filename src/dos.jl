# Density of states on the Wannier-interpolated bands (postw90's dos module), with the same
# adaptive Gaussian smearing as the Kubo path: per-band width η_n = min(fac·|∇ε_n|·Δk, η_max).
#
#   DOS(ε) = (1/N_k) Σ_{n,k} g_s w_n(k) δ_{η_nk}(ε − ε_nk)      [states/eV per cell]
#
# w_n(k) = Σ_{j∈project} |U_jn(k)|² for a WF-projected DOS (1 otherwise); with a `SpinModel`
# the DOS is split into up/down channels with weights (1 ± ⟨σ·n̂⟩_nk)/2. These
# channels never carry g_s: a spin decomposition needs spinor bands, which hold one electron each.

using LinearAlgebra
using StaticArrays

"""
    density_of_states(bm; energies, kmesh, adaptive=true, adpt_fac=√2, adpt_max=1.0,
                      smr_width=0.0, spin=nothing, project=nothing, polar=0.0, azimuth=0.0,
                      elec_per_state=2) -> (energies, dos[, dos_up, dos_dn])

DOS on the uniform ascending energy grid `energies` (eV). With `spin` (a `SpinModel`), also
returns the DOS decomposed along the spin axis `polar`, `azimuth` (degrees); pass
`elec_per_state = 1` for spinor bands. With `project` (WF indices), the DOS is projected onto
those Wannier functions.

Each level is a unit-area Gaussian exp(−(x/w)²)/(w√π); a level whose width w (adaptive or
fixed) is below two steps of `energies` is put in the nearest bin instead. The adaptive width
uses the largest spacing |b_i|/N_i of the mesh, so it needs a mesh that is fine in all three
directions. Levels within six widths of the ends of the grid lose weight beyond it.
"""
function density_of_states(bm::BerryModel; energies::AbstractVector{<:Real},
                           kmesh::NTuple{3,Int}=(25, 25, 25),
                           adaptive::Bool=true, adpt_fac::Float64=sqrt(2.0),
                           adpt_max::Float64=1.0, smr_width::Float64=0.0,
                           spin::Union{Nothing,SpinModel}=nothing,
                           project::Union{Nothing,Vector{Int}}=nothing,
                           polar::Float64=0.0, azimuth::Float64=0.0,
                           elec_per_state::Int=2)
    es = _uniform_grid(energies)
    ne = length(es)
    nktot = prod(kmesh)
    Δk = kmesh_spacing(bm.lattice, kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    nch = spin === nothing ? 1 : 3            # total / up / down
    nw = num_wann(bm)
    states = threaded_ksum(
        (st, idx) -> _dos_kpoint!(st.acc, st.work, bm, kl[idx], es, Δk, adaptive, adpt_fac,
                                  adpt_max, smr_width, spin, project, polar, azimuth,
                                  elec_per_state),
        () -> (work=BerryKWork(nw), acc=zeros(ne, nch)),
        nktot)
    tot = sum(st.acc for st in states) ./ nktot
    return spin === nothing ? (es, tot[:, 1]) : (es, tot[:, 1], tot[:, 2], tot[:, 3])
end

# Broadening of a level on a uniform energy grid of spacing h, shared by the DOS and the
# transport distribution function: a unit-area Gaussian exp(−(x/w)²)/(w√π), or, when the width w
# is below two grid steps and the Gaussian could not be resolved, all weight in the nearest bin.

# The bin rule needs one spacing for the whole grid, so other grids are refused.
function _uniform_grid(energies::AbstractVector{<:Real})
    es = collect(Float64, energies)
    n = length(es)
    n == 0 && error("the energy grid is empty")
    n == 1 && return es
    h = es[2] - es[1]
    h > 0 && all(abs(es[i] - es[1] - (i - 1) * h) < 0.01h for i in 1:n) ||
        error("the energy grid must be uniform and ascending")
    return es
end

"Indices of the energies in `es` that receive weight from `level` (empty if it is off the grid)."
function _level_bins(es::Vector{Float64}, h::Float64, level::Float64, width::Float64)
    position = (level - es[1]) / h + 1
    if width < 2h
        i = round(Int, position)
        return i:(checkbounds(Bool, es, i) ? i : i - 1)
    end
    reach = 6 * width / h                      # the lost tail is below 1e-15 of the weight
    return max(1, ceil(Int, position - reach)):min(length(es), floor(Int, position + reach))
end

"Value (1/eV) of the broadened delta function at distance `x` from the level."
_level_height(x::Float64, h::Float64, width::Float64) =
    width < 2h ? 1 / h : _w0gauss(x / width) / width

# Contribution of one k-point, added to `out[energy, channel]` (total[, up, down]).
function _dos_kpoint!(out::Matrix{Float64}, kwork::BerryKWork, bm::BerryModel,
                      kf::SVector{3,Float64}, es::Vector{Float64}, Δk::Float64,
                      adaptive::Bool, adpt_fac::Float64, adpt_max::Float64, smr_width::Float64,
                      spin::Union{Nothing,SpinModel}, project::Union{Nothing,Vector{Int}},
                      polar::Float64, azimuth::Float64, elec_per_state::Int)
    E, dE, U = eig_deleig_vec!(kwork, bm, kf; deriv=adaptive)
    s = spin === nothing ? nothing : _spin_diag(spin, kf, U; polar=polar, azimuth=azimuth)
    h = length(es) > 1 ? es[2] - es[1] : 1.0
    for (n, level) in enumerate(E)
        # adaptive width: Yates, Wang, Vanderbilt & Souza, PRB 75, 195121 (2007), Eq. 35
        width = adaptive ?
                min(adpt_fac * hypot(dE[1, n], dE[2, n], dE[3, n]) * Δk, adpt_max) : smr_width
        weight = project === nothing ? 1.0 : sum(abs2(U[j, n]) for j in project)
        for i in _level_bins(es, h, level, width)
            d = weight * _level_height(es[i] - level, h, width)
            out[i, 1] += elec_per_state * d
            if s !== nothing
                out[i, 2] += d * (1 + s[n]) / 2
                out[i, 3] += d * (1 - s[n]) / 2
            end
        end
    end
    return out
end

"Write `seedname-dos.dat` in the postw90 format (energy, dos[, up, down])."
function write_dos(path::AbstractString, es::Vector{Float64}, cols::Vector{Float64}...)
    open(path, "w") do io
        for i in 1:length(es)
            print(io, fortran_e(es[i], 16, 8))
            for c in cols
                print(io, fortran_e(c[i], 16, 8))
            end
            println(io)
        end
    end
    return path
end
