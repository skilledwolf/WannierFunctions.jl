# Ballistic (Landauer) transport along a periodic chain of principal layers.
#
# The Wannier Hamiltonian is cut into layers so thick that only adjacent ones couple: H00 inside a
# layer, H01 from a layer to the next. Transfer matrices give the self-energies of the two
# semi-infinite halves (López Sancho, López Sancho, Rubio, J. Phys. F 15, 851 (1985)), and these the
# conductance Tr[Γ_L G Γ_R G†] (Fisher, Lee, PRB 23, 6851 (1981); Buongiorno Nardelli, PRB 60,
# 7828 (1999)).

using LinearAlgebra
using StaticArrays

"Imaginary part of the energy in the leads (eV), as in the `_qc.dat` and `_dos.dat` of wannier90.x."
const LEAD_BROADENING = 0.0005
const DECIMATION_TOL = 1e-12              # size of the last correction to the end layers (eV)

"""
Enough doublings of the period for waves of energy `z` to die out. They travel at most
bandwidth/Im z layers, to within a factor of order one; ten more doublings bring their amplitude
far below rounding.
"""
function _max_doublings(H00, H01, z::ComplexF64)
    bandwidth = opnorm(H00, 1) + 2opnorm(H01, 1)
    η = max(abs(imag(z)), 1e-12 * bandwidth, floatmin())
    return ceil(Int, log2(max(bandwidth / η, 1.0))) + 10
end

"""
    tran_transfer(H00, H01, ecmp) -> (T, Tbar)

Transfer matrices at the complex energy `z = ecmp`: the decaying solutions of
`T = (z − H00 − H01·T)⁻¹ H01†` and `Tbar = (z − H00 − H01†·Tbar)⁻¹ H01`.

Eliminating every second layer leaves a chain of the same form with twice the period and weaker
couplings α, β. The layers that end a half-chain keep all their corrections, and converge to
`H00 + H01·T` and `H00 + H01†·Tbar`.
"""
function tran_transfer(H00::AbstractMatrix, H01::AbstractMatrix, ecmp::ComplexF64)
    α, β = Matrix{ComplexF64}(H01), Matrix{ComplexF64}(H01')   # couplings to the next / previous
    inner = Matrix{ComplexF64}(H00)                            # a layer deep in the chain
    first_layer, last_layer = copy(inner), copy(inner)         # ends of right / left half-chain
    max_doublings = _max_doublings(H00, H01, ecmp)
    for _ in 1:max_doublings
        g = lu!(ecmp * I - inner)
        gα, gβ = g \ α, g \ β
        via_next, via_previous = α * gβ, β * gα
        first_layer .+= via_next
        last_layer .+= via_previous
        if sum(abs, via_next) + sum(abs, via_previous) < DECIMATION_TOL
            return (ecmp * I - first_layer) \ Matrix{ComplexF64}(H01'),
                   (ecmp * I - last_layer) \ Matrix{ComplexF64}(H01)
        end
        inner .+= via_next .+ via_previous
        α, β = α * gα, β * gβ
    end
    error("tran_transfer: no convergence after $max_doublings doublings at E = $ecmp eV")
end

"""
    tran_green(T, Tbar, H00, H01, e; igreen=0) -> G

Green function of one layer at the real energy `e`: in the infinite chain (`igreen = 0`), at the
surface of the right half-chain (`1`) or of the left one (`-1`).
"""
function tran_green(T::AbstractMatrix, Tbar::AbstractMatrix, H00::AbstractMatrix,
                    H01::AbstractMatrix, e::Float64; igreen::Int=0)
    igreen in (-1, 0, 1) || error("tran_green: igreen must be -1, 0 or 1, got $igreen")
    Ginv = Matrix{ComplexF64}(e * I - H00)
    igreen >= 0 && mul!(Ginv, H01, T, -1, 1)
    igreen <= 0 && mul!(Ginv, H01', Tbar, -1, 1)
    return inv(Ginv)
end

"""
    transport_bulk(H00, H01; win_min=-3.0, win_max=3.0, energy_step=0.01) -> (energies, qc, dos)

Conductance `qc` (units of 2e²/h) and density of states per layer `dos` (states/eV) of the
perfect chain, at energies from `win_min` to `win_max` (eV).
"""
function transport_bulk(H00::AbstractMatrix, H01::AbstractMatrix;
                        win_min::Float64=-3.0, win_max::Float64=3.0, energy_step::Float64=0.01)
    ne = floor(Int, (win_max - win_min) / energy_step + 1e-8) + 1   # keep win_max despite rounding
    energies = [win_min + j * energy_step for j in 0:ne-1]
    qc, dos = zeros(ne), zeros(ne)
    @maybe_threads (ne >= THREAD_MIN) for i in 1:ne
        qc[i], dos[i] = _transport_point(H00, H01, energies[i])
    end
    return energies, qc, dos
end

"Conductance and density of states at one energy."
function _transport_point(H00, H01, e::Float64)
    # The leads are evaluated slightly off the real axis, the layer between them on it.
    T, Tbar = tran_transfer(H00, H01, complex(e, LEAD_BROADENING))
    G = tran_green(T, Tbar, H00, H01, e)
    ΓL, ΓR = _broadening(H01' * Tbar), _broadening(H01 * T)
    return _retr_prod(ΓL * G, ΓR * G'), -imag(tr(G)) / π
end

_broadening(Σ) = im * (Σ - Σ')

"""
    transport_from_tb(lattice, irvec, Hr, centres, mp_grid; one_dim_axis=:z, fermi_energy,
                      dist_cutoff=1000.0, dist_cutoff_mode="three_dim", hr_cutoff=0.0)
        -> (H00, H01, P)

Principal-layer blocks of the chain along the Cartesian axis `one_dim_axis`, from the
Hamiltonian `Hr[m, n, ir]` (undivided by the degeneracy) and the Wannier centres (Å). A layer is
`P` unit cells: the longest range that survives the cutoffs. Energies count from the Fermi
energy.

Elements between functions further apart than `dist_cutoff` (Å) or half the supercell are
dropped, and so are elements below `hr_cutoff` (eV). The distance is taken along the axis if
`dist_cutoff_mode` contains `one_dim`, else in space.

A function exactly half a supercell away has two equidistant images; each gets half of the element,
as in Wannier interpolation. The blocks are complex, so spinors and complex gauges are covered.
"""
function transport_from_tb(lattice::Lattice, irvec::Vector{NTuple{3,Int}},
                           Hr::Array{ComplexF64,3}, centres::Matrix{Float64},
                           mp_grid::NTuple{3,Int}; one_dim_axis::Symbol=:z,
                           fermi_energy::Float64, dist_cutoff::Float64=1000.0,
                           dist_cutoff_mode::AbstractString="three_dim", hr_cutoff::Float64=0.0)
    axis = findfirst(==(one_dim_axis), (:x, :y, :z))
    axis === nothing && error("transport: one_dim_axis must be x, y or z, got $one_dim_axis")
    along = _chain_vector(lattice, axis)
    a = lattice.A[:, along]
    distance = occursin("one_dim", lowercase(dist_cutoff_mode)) ? (v -> abs(v[axis])) : norm
    cutoff = min(dist_cutoff, mp_grid[along] * norm(a) / 2)
    r = [SVector{3,Float64}(c) for c in eachcol(centres)]

    # No pair of functions is within the cutoff beyond `reach` cells.
    lo, hi = extrema(c -> c[axis], r)
    reach = floor(Int, (cutoff + hi - lo) / norm(a)) + 1
    N = mp_grid[along]
    ir_of = _cells_along_chain(irvec, along, N)
    # The slack keeps pairs exactly at the cutoff in spite of rounding.
    kept(i, j, n) = distance(r[j] + n * a - r[i]) <= cutoff + 1e-8
    h = Dict{Int,Matrix{ComplexF64}}()
    for n in -reach:reach
        hn = Hr[:, :, ir_of[mod(n, N)]]
        for j in eachindex(r), i in eachindex(r)
            # H(R) is periodic in N cells: share the element among its images within the cutoff.
            hn[i, j] *= kept(i, j, n) ? 1 / count(m -> kept(i, j, m), n-2N:N:n+2N) : 0
        end
        maximum(abs, hn) > hr_cutoff && (h[n] = hn)
    end
    P = maximum(abs, keys(h); init=0)
    P > 0 || error("transport: no coupling between unit cells along $one_dim_axis is left " *
                   "after dist_cutoff and hr_cutoff")
    foreach(hn -> hn[abs.(hn) .< hr_cutoff] .= 0, values(h))

    nw = length(r)
    none = zeros(ComplexF64, nw, nw)
    H00 = _layer_block(n -> get(h, n, none), nw, P)
    H01 = _layer_block(n -> get(h, n + P, none), nw, P)
    return H00 - fermi_energy * I, H01, P
end

"Index of the lattice vector parallel to the Cartesian `axis`."
function _chain_vector(lattice::Lattice, axis::Int)
    transverse = setdiff(1:3, axis)
    along = findfirst(a -> all(<(1e-8), abs.(a[transverse])), collect(eachcol(lattice.A)))
    along === nothing && error("transport: no lattice vector is parallel to one_dim_axis")
    return along
end

"Positions in `irvec` of the cells n = 0…N−1 along the chain; H(R) is periodic in n with period N."
function _cells_along_chain(irvec, along::Int, N::Int)
    ir_of = Dict(mod(R[along], N) => ir for (ir, R) in enumerate(irvec)
                 if all(i -> i == along || R[i] == 0, 1:3))
    length(ir_of) == N || error("transport: the R vectors do not cover the $N cells of the chain")
    return ir_of
end

"Matrix of P × P cells whose block (p, q) is `block(q − p)`."
function _layer_block(block, nw::Int, P::Int)
    H = Matrix{ComplexF64}(undef, nw * P, nw * P)
    for q in 0:P-1, p in 0:P-1
        H[p*nw .+ (1:nw), q*nw .+ (1:nw)] = block(q - p)
    end
    return H
end

"""
    translate_centres_home(centres, lattice, cfrac) -> Matrix

Move each centre (3 × num_wann, Cartesian Å) by a lattice vector into the unit cell around the
fractional point `cfrac`: every coordinate lies in `[c − 1/2, c + 1/2)`.
"""
function translate_centres_home(centres::AbstractMatrix, lattice::Lattice, cfrac)
    frac = lattice.A \ centres
    return Matrix(centres - lattice.A * floor.(frac .- cfrac .+ 0.5))
end

"""
    run_transport(model, win, res; seedname) -> (energies, qc, dos)

The `.win`-driven `transport_mode = bulk` flow: build H(R) from the wannierised result,
translate the WF centres home, assemble the principal layers and scan the energy window,
writing `_qc.dat` / `_dos.dat` (and `_htB.dat` with `tran_write_ht`).
"""
function run_transport(model::Model, win::WinInput, res::WannierResult;
                       seedname::AbstractString=model.seedname)
    occursin("bulk", lowercase(get(win.raw, "transport_mode", "bulk"))) ||
        error("transport: only transport_mode = bulk is implemented (tran_lcr is not)")
    haskey(win.raw, "fermi_energy") ||
        error("transport requires fermi_energy to be set")
    op = hamiltonian_operator(model, res)
    # The home cell is centred on the mean atomic position (fractional).
    sites = last.(parse_atoms(win))
    cfrac = isempty(sites) ? zeros(3) : sum(sites) / length(sites)
    centres = translate_centres_home(res.spread.centres, model.lattice, cfrac)
    axis = Symbol(lowercase(strip(get(win.raw, "one_dim_axis", "z"))))
    H00, H01, _ = transport_from_tb(model.lattice, op.irvec, op.data[:, :, :, 1], centres,
                                    model.kgrid.mp_grid;
                                    one_dim_axis=axis,
                                    fermi_energy=_getfloat(win.raw, "fermi_energy", 0.0),
                                    dist_cutoff=_getfloat(win.raw, "dist_cutoff", 1000.0),
                                    dist_cutoff_mode=get(win.raw, "dist_cutoff_mode", "three_dim"),
                                    hr_cutoff=_getfloat(win.raw, "hr_cutoff", 0.0))
    _getbool(win.raw, "tran_write_ht", false) && write_ht(seedname * "_htB.dat", H00, H01)
    energies, qc, dos = transport_bulk(H00, H01;
                                       win_min=_getfloat(win.raw, "tran_win_min", -3.0),
                                       win_max=_getfloat(win.raw, "tran_win_max", 3.0),
                                       energy_step=_getfloat(win.raw, "tran_energy_step", 0.01))
    write_transport(seedname, energies, qc, dos)
    return energies, qc, dos
end

"""
    write_ht(path, H00, H01; header) — write a `seedname_htB.dat` (reference format).

The format holds real numbers only; a warning is issued if an imaginary part is lost.
"""
function write_ht(path::AbstractString, H00::AbstractMatrix, H01::AbstractMatrix;
                  header::AbstractString="written by WannierFunctions.jl")
    lost = max(maximum(abs ∘ imag, H00), maximum(abs ∘ imag, H01))
    lost > 5e-7 && @warn "write_ht: the file format is real; Im H (up to $lost eV) is not written"
    n = size(H00, 1)
    open(path, "w") do io
        println(io, " ", header)
        println(io, lpad(n, 6))
        _write_f126(io, real(H00))
        println(io, lpad(n, 6))
        _write_f126(io, real(H01))
    end
    return path
end

"Column-major 6F12.6 block writer as in the `_htB.dat` of wannier90.x."
function _write_f126(io::IO, M::Matrix{Float64})
    vals = vec(M)                                # column-major
    for start in 1:6:length(vals)
        stop = min(start + 5, length(vals))
        println(io, join((@sprintf("%12.6f", v) for v in vals[start:stop])))
    end
end

"""
    read_ht(path) -> (H00, H01)  — read a `seedname_htB.dat`.
"""
function read_ht(path::AbstractString)
    lines = readlines(path)                      # line 1 is a free-text header
    p = 2
    n = parse(Int, strip(lines[p]))
    vals = Float64[]
    p += 1
    while length(vals) < n * n
        append!(vals, parse.(Float64, split(lines[p])))
        p += 1
    end
    H00 = reshape(vals[1:n*n], n, n)
    n2 = parse(Int, strip(lines[p]))
    n2 == n || error("read_ht: inconsistent block sizes $n vs $n2")
    vals2 = Float64[]
    p += 1
    while length(vals2) < n * n && p <= length(lines)
        append!(vals2, parse.(Float64, split(lines[p])))
        p += 1
    end
    H01 = reshape(vals2[1:n*n], n, n)
    return Matrix(H00), Matrix(H01)
end

"""
    write_transport(seedname, energies, qc, dos) — write `_qc.dat` / `_dos.dat` (reference format).
"""
function write_transport(seedname::AbstractString, energies, qc, dos)
    open(seedname * "_qc.dat", "w") do io
        println(io, " ## written by WannierFunctions.jl")
        for (e, q) in zip(energies, qc)
            @printf(io, "%15.9f%18.9f\n", e, q)
        end
    end
    open(seedname * "_dos.dat", "w") do io
        println(io, " ## written by WannierFunctions.jl")
        for (e, d) in zip(energies, dos)
            @printf(io, "%15.9f%18.9f\n", e, d)
        end
    end
    return seedname * "_qc.dat"
end
