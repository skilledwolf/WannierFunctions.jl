# Real-space Wannier-function plotting (`wannier_plot = .true.`): read the periodic parts
# u_{bk}(r) from UNK files, assemble w_n(r) on a plotting supercell in the converged gauge, and
#
#   w_n(r) = (1/N_k) Σ_k e^{i k·r} Σ_b [U_opt(k) U(k)]_{b n} u_{b k}(r mod cell)
#
# Grid index n ↔ fractional coordinate (n−1)/ng (index 1 is the origin). The global phase of
# each WF is fixed so the point of maximum |w| is real and positive.

using Printf
using StaticArrays

"""
    read_unk(path) -> (ng, ik, u)

Read a formatted UNK file: `ng = (ngx, ngy, ngz)`, the k-index `ik`, and
`u[npoint, band]` with the x-fastest linear index `npoint = nx + (ny−1)ngx + (nz−1)ngx·ngy`.
"""
function read_unk(path::AbstractString)
    open(path, "r") do io
        hdr = parse.(Int, split(readline(io)))
        ngx, ngy, ngz, ik, nbnd = hdr
        npts = ngx * ngy * ngz
        u = Matrix{ComplexF64}(undef, npts, nbnd)
        for b in 1:nbnd, p in 1:npts
            t = split(readline(io))
            u[p, b] = complex(parse(Float64, t[1]), parse(Float64, t[2]))
        end
        return (ngx, ngy, ngz), ik, u
    end
end

"""
    parse_range_list(str) -> Vector{Int}

Parse a list of positive integers and ranges such as `"2, 6-8, 12"` into sorted, unique indices.
Entries are separated by commas or blanks, and a range is written `6-8` or `6:8`.
"""
function parse_range_list(str::AbstractString)
    entry = r"(\d+)(?:\s*[-:]\s*(\d+))?"
    rest = replace(str, entry => " ")
    all(c -> isspace(c) || c == ',', rest) || error("cannot read `$str` as a list of integers")
    out = Int[]
    for m in eachmatch(entry, str)
        first = parse(Int, m[1])
        last = m[2] === nothing ? first : parse(Int, m[2])
        first <= last || error("descending range `$(m.match)` in `$str`")
        append!(out, first:last)
    end
    return sort!(unique!(out))
end

"""
    wannier_function_grid(model, win, result; list, supercell=(2,2,2), dir=".")
        -> (w, ng, los)

Real-space Wannier functions on a plotting supercell, from the UNK files in `dir`. Returns the
complex array `w[ix, iy, iz, n]` (`n` counts the entries of `list`), the grid `ng` of one cell
and the first grid index `los` of each axis: axis `d` holds the indices
`los[d] : los[d] + supercell[d]*ng[d] − 1`.
"""
function wannier_function_grid(model::Model, win::WinInput, result::WannierResult;
                               list::Vector{Int}=collect(1:model.num_wann),
                               supercell::NTuple{3,Int}=(2, 2, 2), dir::AbstractString=".")
    nk = nkpt(model.kgrid)
    nw = model.num_wann
    all(1 .<= list .<= nw) || error("wannier_plot_list entries must be in 1..$nw")
    all(supercell .>= 1) || error("wannier_plot_supercell must be positive (got $supercell)")

    ng, u = _read_unk_k(dir, 1)
    los = .-(supercell .÷ 2) .* ng
    w = zeros(ComplexF64, (supercell .* ng)..., length(list))
    for k in 1:nk
        if k > 1
            ngk, u = _read_unk_k(dir, k)
            ngk == ng || error("UNK file of k-point $k has grid $ngk, the first one has $ng")
        end
        rows, V = _bloch_to_wannier(model, result, k)
        size(u, 2) >= maximum(rows) ||
            error("UNK file of k-point $k has $(size(u, 2)) bands, band $(maximum(rows)) is needed")
        ucell = reshape(u[:, rows] * V[:, list], ng..., length(list))
        _add_bloch_sum!(w, ucell, model.kgrid.frac[k], los, 1 / nk)
    end
    foreach(_fix_phase!, eachslice(w; dims=4))
    return w, ng, los
end

# Bands (rows) and coefficients V(k) of w̃_n = Σ_b V_bn u_b: V = U for isolated bands, V = U_opt U
# for a disentangled subspace, whose rows are the bands kept by the outer window.
function _bloch_to_wannier(model::Model, result::WannierResult, k::Int)
    U = result.U[:, :, k]
    result.disentangled || return collect(1:model.num_bands), U
    return result.dis.window_data.winbands[k], result.dis.Uopt[k] * U
end

function _read_unk_k(dir::AbstractString, k::Int)
    path = joinpath(dir, @sprintf("UNK%05d.1", k))
    ng, ik, u = read_unk(path)
    ik == k || error("$path is for k-point $ik, expected $k")
    return ng, u
end

# w[r, n] += scale · e^{ik·r} ucell[r mod cell, n]. The plane wave is a product of one factor
# per axis, so only 1-D tables of phases are needed.
function _add_bloch_sum!(w::Array{ComplexF64,4}, ucell::Array{ComplexF64,4},
                         kfrac::SVector{3,Float64}, los::NTuple{3,Int}, scale::Float64)
    ng = size(ucell)[1:3]
    axis = ntuple(d -> los[d]:los[d]+size(w, d)-1, 3)
    phase = ntuple(d -> [cis(TWOPI * kfrac[d] * (m - 1) / ng[d]) for m in axis[d]], 3)
    point = ntuple(d -> mod1.(axis[d], ng[d]), 3)          # index inside the unit cell
    @maybe_threads (size(w, 4) > 1) for n in axes(w, 4)
        for z in axes(w, 3), y in axes(w, 2)
            f = scale * phase[2][y] * phase[3][z]
            cy, cz = point[2][y], point[3][z]
            @inbounds for x in axes(w, 1)
                w[x, y, z, n] += f * phase[1][x] * ucell[point[1][x], cy, cz, n]
            end
        end
    end
    return w
end

# Make the value at the point of largest modulus real and positive.
function _fix_phase!(wn::AbstractArray{ComplexF64,3})
    peak = wn[argmax(abs2.(wn))]
    iszero(peak) || (wn .*= conj(peak) / abs(peak))
    return wn
end

"""
    write_xsf(path, lattice, atoms, w, ng, los, supercell)

Write one WF's real part as an XCrySDen .xsf (crystal mode, Å): CRYSTAL/PRIMVEC/CONVVEC/
PRIMCOORD blocks, then a general 3-D datagrid over the whole plotting supercell.
"""
function write_xsf(path::AbstractString, lattice::Lattice,
                   atoms::Vector{Tuple{String,SVector{3,Float64}}},
                   w::AbstractArray{ComplexF64,3}, ng::NTuple{3,Int}, los::NTuple{3,Int},
                   supercell::NTuple{3,Int})
    A = lattice.A
    open(path, "w") do io
        println(io, "      # Generated by WannierFunctions.jl")
        println(io, "      #")
        println(io, "      #")
        println(io, "      #")
        println(io, "CRYSTAL")
        println(io, "PRIMVEC")
        for i in 1:3
            @printf(io, "%12.7f%12.7f%12.7f\n", A[1, i], A[2, i], A[3, i])
        end
        println(io, "CONVVEC")
        for i in 1:3
            @printf(io, "%12.7f%12.7f%12.7f\n", A[1, i], A[2, i], A[3, i])
        end
        println(io, "PRIMCOORD")
        @printf(io, "%6d  1\n", length(atoms))
        for (sp, frac) in atoms
            cart = A * frac
            @printf(io, "%-2s   %12.7f%12.7f%12.7f\n", sp, cart[1], cart[2], cart[3])
        end
        println(io)
        println(io, "BEGIN_BLOCK_DATAGRID_3D")
        println(io, "3D_field")
        println(io, "BEGIN_DATAGRID_3D_UNKNOWN")
        N = supercell .* ng
        @printf(io, "%6d%6d%6d\n", N[1], N[2], N[3])
        # origin = grid point (los .- 1)/ng in fractional coordinates
        orig = A * SVector((los[1] - 1) / ng[1], (los[2] - 1) / ng[2], (los[3] - 1) / ng[3])
        @printf(io, "%12.6f%12.6f%12.6f\n", orig[1], orig[2], orig[3])
        for j in 1:3
            span = A[:, j] * ((N[j] - 1) / ng[j])
            @printf(io, "%12.7f%12.7f%12.7f\n", span[1], span[2], span[3])
        end
        vals = vec(real.(w))                              # x fastest, matching array order
        for i in 1:6:length(vals)
            println(io, join((fortran_e(v, 13, 5) for v in vals[i:min(i + 5, end)]), ""))
        end
        println(io, "END_DATAGRID_3D")
        println(io, "END_BLOCK_DATAGRID_3D")
    end
    return path
end

"""
    plot_wannier_functions(model, win, result; seedname, dir) -> paths

Assemble and write `seedname_0000n.xsf` for each WF in `wannier_plot_list` (default: all).
Honours `wannier_plot_supercell`. Only the formatted-UNK, xsf, crystal-mode path is
implemented (`wannier_plot_format = cube` is not yet supported).
"""
function plot_wannier_functions(model::Model, win::WinInput, result::WannierResult;
                                seedname::AbstractString=model.seedname,
                                dir::AbstractString=dirname(abspath(seedname * ".win")))
    fmt = lowercase(get(win.raw, "wannier_plot_format", "xcrysden"))
    occursin("xcrys", fmt) || error("wannier_plot_format=$fmt not supported (xsf only)")
    _getbool(win.raw, "wvfn_formatted", false) ||
        @warn "wvfn_formatted=.false.: attempting formatted UNK read anyway" maxlog = 1
    list = haskey(win.raw, "wannier_plot_list") ?
           parse_range_list(win.raw["wannier_plot_list"]) : collect(1:model.num_wann)
    sc = if haskey(win.raw, "wannier_plot_supercell")
        v = parse.(Int, split(win.raw["wannier_plot_supercell"]))
        length(v) == 1 ? (v[1], v[1], v[1]) : (v[1], v[2], v[3])
    else
        (2, 2, 2)
    end
    w, ng, los = wannier_function_grid(model, win, result; list=list, supercell=sc, dir=dir)
    atoms = parse_atoms(win)
    paths = String[]
    for (i, n) in enumerate(list)
        p = @sprintf("%s_%05d.xsf", seedname, n)
        write_xsf(p, model.lattice, atoms, (@view w[:, :, :, i]), ng, los, sc)
        push!(paths, p)
    end
    return paths
end
