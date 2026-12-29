# Small wannier90.x output writers: Gaussian .cube Wannier-function plots, the `_r.dat`
# position matrix elements (write_rmn), and the XCrySDen .bxsf Fermi-surface grid.

using Printf
using StaticArrays

const _PERIODIC_TABLE = split(
    "h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn ga ge " *
    "as se br kr rb sr y zr nb mo tc ru rh pd ag cd in sn sb te i xe cs ba la ce pr nd pm sm " *
    "eu gd tb dy ho er tm yb lu hf ta w re os ir pt au hg tl pb bi po at rn fr ra ac th pa u " *
    "np pu am cm bk cf es fm md no lr rf db sg bh hs mt ds rg cn")

_atomic_number(sym::AbstractString) =
    something(findfirst(==(lowercase(strip(sym))), _PERIODIC_TABLE), 0)

"gfortran-style date/time pair, e.g. (\" 4Jul2026\", \"19:40:52\")."
function _w90_datetime()
    t = _NOW[]
    months = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
    cdate = @sprintf("%2d%s%4d", t.day, months[t.month], t.year)
    ctime = @sprintf("%02d:%02d:%02d", t.hour, t.minute, t.second)
    return cdate, ctime
end

# injectable clock (keeps the writers testable without wall-time)
struct _DT
    year::Int
    month::Int
    day::Int
    hour::Int
    minute::Int
    second::Int
end
const _NOW = Ref(_DT(2026, 1, 1, 0, 0, 0))
function _set_now!()
    c = round(Int, time())
    days = c ÷ 86400
    secs = c % 86400
    # civil-from-days (Howard Hinnant's algorithm)
    z = days + 719468
    era = fld(z, 146097)
    doe = z - era * 146097
    yoe = (doe - doe ÷ 1460 + doe ÷ 36524 - doe ÷ 146096) ÷ 365
    y = yoe + era * 400
    doy = doe - (365 * yoe + yoe ÷ 4 - yoe ÷ 100)
    mp = (5 * doy + 2) ÷ 153
    d = doy - (153 * mp + 2) ÷ 5 + 1
    m = mp < 10 ? mp + 3 : mp - 9
    y = m <= 2 ? y + 1 : y
    _NOW[] = _DT(y, m, d, secs ÷ 3600, (secs % 3600) ÷ 60, secs % 60)
    return nothing
end

"""
    write_rmn(seedname, model, Mrot) -> path

Write `seedname_r.dat`: the position matrix elements ⟨0n|r|Rm⟩ (Å) on the Wigner–Seitz R-set,
from the final-gauge overlaps `Mrot`: the same operator as [`position_operator`](@ref), `n` being
the row (bra) index. Rows hold R, n, m and three complex numbers (`5I5,6F12.6`), n varying fastest.
"""
function write_rmn(seedname::AbstractString, model::Model, Mrot::Array{ComplexF64,4})
    kgrid, bv = model.kgrid, model.bvectors
    nw = model.num_wann
    nk = nkpt(kgrid)
    irvec, _ = wigner_seitz(model.lattice, kgrid.mp_grid)
    Ak = zeros(ComplexF64, nw, nw, nk, 3)
    for k in 1:nk
        _berry_connection!(view(Ak, :, :, k, :), Mrot, bv, k)
    end
    pos = fourier_to_R(Ak, kgrid, irvec)
    _set_now!()
    cdate, ctime = _w90_datetime()
    open(seedname * "_r.dat", "w") do io
        println(io, " written on ", cdate, " at ", ctime, " ")
        @printf(io, "%12d\n", nw)
        @printf(io, "%12d\n", length(irvec))
        for ir in 1:length(irvec), m in 1:nw, n in 1:nw
            @printf(io, "%5d%5d%5d%5d%5d", irvec[ir][1], irvec[ir][2], irvec[ir][3], n, m)
            for α in 1:3
                @printf(io, "%12.6f%12.6f", real(pos[n, m, ir, α]), imag(pos[n, m, ir, α]))
            end
            println(io)
        end
    end
    return seedname * "_r.dat"
end

"""
    hr_diagonal(Hr, irvec, ndegen) -> Vector{Float64}

The on-site Hamiltonian matrix elements ⟨0n|H|0n⟩ (eV) = real diagonal of H(R = 0) / ndegen.
"""
function hr_diagonal(Hr::Array{ComplexF64,3}, irvec::Vector{NTuple{3,Int}}, ndegen::Vector{Int})
    ir0 = findfirst(==((0, 0, 0)), irvec)
    ir0 === nothing && error("hr_diagonal: no R = 0 vector")
    nw = size(Hr, 1)
    return [real(Hr[i, i, ir0]) / ndegen[ir0] for i in 1:nw]
end

"""
    write_hr_diag(io, Hr, irvec, ndegen)

Print the on-site energies `⟨0n|H|0n⟩` (eV) as a table to `io` (default `stdout`) and return them.
"""
function write_hr_diag(io::IO, Hr::Array{ComplexF64,3}, irvec::Vector{NTuple{3,Int}},
                       ndegen::Vector{Int})
    d = hr_diagonal(Hr, irvec, ndegen)
    println(io, " On-site energies <0n|H|0n> of the Wannier functions")
    println(io, "      n        E (eV)")
    for (n, e) in enumerate(d)
        @printf(io, "%7d%14.6f\n", n, e)
    end
    return d
end
write_hr_diag(Hr, irvec, ndegen) = write_hr_diag(stdout, Hr, irvec, ndegen)

"""
    translate_home(vec, lattice) -> SVector{3,Float64}

Shift a Cartesian vector (Å) by lattice vectors into the home cell, i.e. to fractional
coordinates in [0, 1). Values within 1e-12 of 1 count as 0.
"""
function translate_home(vec::AbstractVector, lattice::Lattice)
    f = _fractional(lattice, vec)
    f = f .- floor.(f)
    return lattice.A * map(x -> x > 1 - 1e-12 ? 0.0 : x, f)
end

"Fractional coordinates of a Cartesian vector (Å)."
_fractional(lattice::Lattice, x::AbstractVector) = lattice.B' * SVector{3,Float64}(x) / TWOPI

"""
    write_xyz(path, centres, atoms_cart; translate_home_cell=false, lattice=nothing) -> path

Write `seedname_centres.xyz`: Wannier centres as pseudo-atoms `X`, then the real atoms.
`centres` is a 3×nw matrix (Å), `atoms_cart` a vector of `(symbol, position)` pairs (Å). With
`translate_home_cell`, centres are rationalised into the home cell (needs `lattice`).
"""
function write_xyz(path::AbstractString, centres::AbstractMatrix,
                   atoms_cart::Vector{<:Tuple{<:AbstractString,<:AbstractVector}};
                   translate_home_cell::Bool=false, lattice::Union{Nothing,Lattice}=nothing)
    nw = size(centres, 2)
    wc = translate_home_cell ?
         hcat([translate_home(centres[:, i], lattice) for i in 1:nw]...) : centres
    _set_now!()
    cdate, ctime = _w90_datetime()
    open(path, "w") do io
        @printf(io, "%6d\n", nw + length(atoms_cart))
        println(io, " Wannier centres, written by WannierFunctions.jl on ", cdate, " at ", ctime)
        for i in 1:nw
            @printf(io, "X      %14.8f   %14.8f   %14.8f\n", wc[1, i], wc[2, i], wc[3, i])
        end
        for (sym, p) in atoms_cart
            @printf(io, "%-2s     %14.8f   %14.8f   %14.8f\n", sym, p[1], p[2], p[3])
        end
    end
    return path
end

"""
    write_bxsf(seedname, lattice, Hr, irvec, ndegen; fermi_energy=0.0, num_points=50) -> path

Write `seedname.bxsf` (XCrySDen Fermi-surface grid): all interpolated bands on the inclusive
(num_points+1)³ fractional grid (x outer, z fastest).
"""
function write_bxsf(seedname::AbstractString, lattice::Lattice, Hr::Array{ComplexF64,3},
                    irvec::Vector{NTuple{3,Int}}, ndegen::Vector{Int};
                    fermi_energy::Float64=0.0, num_points::Int=50)
    nw = size(Hr, 1)
    np = num_points
    _set_now!()
    cdate, ctime = _w90_datetime()
    eigs = Array{Float64,2}(undef, nw, (np + 1)^3)
    kpts = [SVector((lx - 1) / np, (ly - 1) / np, (lz - 1) / np)
            for lx in 1:np+1 for ly in 1:np+1 for lz in 1:np+1]     # z fastest
    threaded_ksum(
        (st, ik) -> begin
            H = st.H
            fill!(H, 0)
            for ir in 1:length(irvec)
                fac = cis(TWOPI * dot(kpts[ik], SVector{3,Float64}(irvec[ir]...))) / ndegen[ir]
                @views H .+= fac .* Hr[:, :, ir]
            end
            eigs[:, ik] = eigvals!(Hermitian(H))
        end,
        () -> (H=zeros(ComplexF64, nw, nw),),
        length(kpts))
    B = lattice.B
    open(seedname * ".bxsf", "w") do io
        println(io, " BEGIN_INFO")
        println(io, "   # Interpolated bands (eV) for a Fermi-surface plot, by WannierFunctions.jl")
        println(io, "   # ", cdate, " ", ctime)
        @printf(io, "   Fermi Energy: %.8f\n", fermi_energy)
        println(io, " END_INFO")
        println(io, " BEGIN_BLOCK_BANDGRID_3D")
        println(io, "  wannier_bands")
        println(io, "  BEGIN_BANDGRID_3D_fermi")
        @printf(io, "%12d\n", nw)
        @printf(io, "%12d%12d%12d\n", np + 1, np + 1, np + 1)
        println(io, " 0.0 0.0 0.0")
        for i in 1:3
            @printf(io, "%21.9f%21.9f%21.9f\n", B[1, i], B[2, i], B[3, i])
        end
        for n in 1:nw
            @printf(io, " BAND: %12d\n", n)
            for ik in 1:(np+1)^3
                println(io, fortran_e(eigs[n, ik], 16, 8))
            end
        end
        println(io, " END_BANDGRID_3D")
        println(io, "  END_BLOCK_BANDGRID_3D")
    end
    return seedname * ".bxsf"
end

"""
    tabulate_3d(bm; mesh, colour=nothing) -> (energies, colours)

Tabulate interpolated band energies on a regular (Γ-inclusive, no boundary doubling) 3-D grid
`k = ((i1-1)/n1, (i2-1)/n2, (i3-1)/n3)`. `energies` is `nband × n1 × n2 × n3`. If `colour` is a
function `(bm, kf, E, U) -> Vector{Float64}` (one scalar per band), its values are tabulated in
the same layout and returned as `colours` (else `nothing`). Useful for FermiSurfer surfaces
coloured by velocity, spin, or Berry curvature.
"""
function tabulate_3d(bm::BerryModel; mesh::NTuple{3,Int}, colour=nothing)
    nw = num_wann(bm)
    n1, n2, n3 = mesh
    E = Array{Float64,4}(undef, nw, n1, n2, n3)
    C = colour === nothing ? nothing : Array{Float64,4}(undef, nw, n1, n2, n3)
    kl = [(i1, i2, i3) for i1 in 1:n1 for i2 in 1:n2 for i3 in 1:n3]
    threaded_ksum(
        (st, idx) -> begin
            i1, i2, i3 = kl[idx]
            kf = SVector((i1 - 1) / n1, (i2 - 1) / n2, (i3 - 1) / n3)
            Ek, _, U = eig_deleig_vec!(st.work, bm, kf; deriv=false)
            E[:, i1, i2, i3] = Ek
            colour !== nothing && (C[:, i1, i2, i3] = colour(bm, kf, Ek, U))
        end,
        () -> (work=BerryKWork(nw),),
        length(kl))
    return E, C
end

"""
    write_frmsf(path, lattice, energies; fermi_energy=0.0, colours=nothing) -> path

Write a FermiSurfer `.frmsf` file: grid dims, shift flag 1, band count, the three reciprocal
vectors (Å⁻¹), then band-outer / i3-fastest energies (shifted by `fermi_energy` so the surface
lands at 0), and optionally a colour block in the same order. `energies`/`colours` are the
`nband × n1 × n2 × n3` arrays from [`tabulate_3d`](@ref).
"""
function write_frmsf(path::AbstractString, lattice::Lattice, energies::Array{Float64,4};
                     fermi_energy::Float64=0.0, colours::Union{Nothing,Array{Float64,4}}=nothing)
    nb, n1, n2, n3 = size(energies)
    B = lattice.B
    open(path, "w") do io
        @printf(io, "%d %d %d\n", n1, n2, n3)
        println(io, "1")
        @printf(io, "%d\n", nb)
        for i in 1:3
            @printf(io, "  %14.8f  %14.8f  %14.8f\n", B[1, i], B[2, i], B[3, i])
        end
        # band outer, i3 fastest
        for b in 1:nb, i1 in 1:n1, i2 in 1:n2, i3 in 1:n3
            @printf(io, "%15.8e\n", energies[b, i1, i2, i3] - fermi_energy)
        end
        if colours !== nothing
            for b in 1:nb, i1 in 1:n1, i2 in 1:n2, i3 in 1:n3
                @printf(io, "%15.8e\n", colours[b, i1, i2, i3])
            end
        end
    end
    return path
end

"""
    write_cube(seedname, index, lattice, ng, w, los, centre, atoms_cart;
               radius=3.5, scale=1.0, mode=:crystal, supercell=(2,2,2),
               mp_grid=nothing) -> path

Write `seedname_<index>.cube` for one Wannier function: `w` is its complex supercell grid
(from [`wannier_function_grid`](@ref), offsets `los`, UNK grid `ng`), `centre` its Cartesian
centre (Å), `atoms_cart` a vector of `(symbol, position)` pairs (Å). The file, in bohr, holds the
real part on the smallest grid-aligned parallelepiped that contains the sphere of `radius` (Å)
around the centre. With `mode = :crystal` it lists every periodic atom image within
`scale·radius` of the centre, otherwise the atoms as given.

The box must fit into the grid of `w`. If it does not, pass `mp_grid`, the (Γ-containing) k-mesh
of the calculation: along axes where `supercell` is a multiple of it, `w` is periodic and is
continued exactly. Otherwise an error asks for a larger supercell or a smaller radius.
"""
function write_cube(seedname::AbstractString, index::Int, lattice::Lattice,
                    ng::NTuple{3,Int}, w::AbstractArray{ComplexF64,3},
                    los::NTuple{3,Int}, centre::AbstractVector,
                    atoms_cart::Vector{<:Tuple{<:AbstractString,<:AbstractVector}};
                    radius::Float64=3.5, scale::Float64=1.0, mode::Symbol=:crystal,
                    supercell::NTuple{3,Int}=(2, 2, 2),
                    mp_grid::Union{Nothing,NTuple{3,Int}}=nothing)
    size(w) == supercell .* ng ||
        error("write_cube: w has size $(size(w)), expected supercell × ng = $(supercell .* ng)")
    A = lattice.A
    box = _cube_box(lattice, ng, centre, radius)         # grid indices, 1 = origin
    first_index = SVector(first.(box))
    orig = A * ((first_index .- 1) ./ SVector(ng))
    ix, iy, iz = ntuple(3) do d
        periodic = mp_grid !== nothing && supercell[d] % mp_grid[d] == 0
        _supercell_indices(box[d], los[d], size(w, d), periodic, d)
    end
    kept = mode === :crystal ? _atom_images(lattice, atoms_cart, centre, scale * radius) :
           [(_atomic_number(sym), SVector{3,Float64}(p)) for (sym, p) in atoms_cart]

    _set_now!()
    cdate, ctime = _w90_datetime()
    path = @sprintf("%s_%05d.cube", seedname, index)
    open(path, "w") do io
        println(io, " Wannier function ", index, " (real part), written by WannierFunctions.jl")
        println(io, " lengths in bohr; ", cdate, " ", ctime)
        @printf(io, "%4d%13.5f%13.5f%13.5f\n", length(kept), orig[1] / BOHR, orig[2] / BOHR,
                orig[3] / BOHR)
        for i in 1:3
            @printf(io, "%4d%13.5f%13.5f%13.5f\n", length(box[i]),
                    A[1, i] / (ng[i] * BOHR), A[2, i] / (ng[i] * BOHR), A[3, i] / (ng[i] * BOHR))
        end
        for (Z, pos) in kept
            @printf(io, "%4d%13.5f%13.5f%13.5f%13.5f\n", Z, 1.0,
                    pos[1] / BOHR, pos[2] / BOHR, pos[3] / BOHR)
        end
        for x in ix, y in iy, line in Iterators.partition(iz, 6)
            for z in line
                print(io, fortran_e(real(w[x, y, z]), 13, 5))
            end
            println(io)
        end
    end
    return path
end

# Half-width in fractional coordinates of the parallelepiped that encloses a sphere: along aᵢ the
# lattice planes are 2π/|bᵢ| apart.
_sphere_halfwidth(lattice::Lattice, radius::Float64) =
    SVector(ntuple(d -> radius * norm(lattice.B[:, d]) / TWOPI, 3))

# Grid-index ranges (index 1 = origin, `ng` points per cell) around the sphere, rounded outward.
function _cube_box(lattice::Lattice, ng::NTuple{3,Int}, centre::AbstractVector, radius::Float64)
    c, h = _fractional(lattice, centre), _sphere_halfwidth(lattice, radius)
    return ntuple(d -> floor(Int, (c[d] - h[d]) * ng[d])+1:ceil(Int, (c[d] + h[d]) * ng[d])+1, 3)
end

# Array positions of the box indices along axis `d` of a supercell grid that starts at `lo`.
function _supercell_indices(box::UnitRange{Int}, lo::Int, n::Int, periodic::Bool, d::Int)
    positions = box .- lo .+ 1
    periodic && return mod1.(positions, n)
    first(positions) >= 1 && last(positions) <= n ||
        error("write_cube: the plotting box leaves the supercell along lattice vector $d; " *
              "enlarge wannier_plot_supercell or reduce the radius (wannier_plot_radius)")
    return collect(positions)
end

# All periodic images (atomic number, position) of the atoms within `cutoff` of `centre`.
function _atom_images(lattice::Lattice, atoms_cart, centre::AbstractVector, cutoff::Float64)
    c = SVector{3,Float64}(centre)
    h = _sphere_halfwidth(lattice, cutoff)
    images = Tuple{Int,SVector{3,Float64}}[]
    for (sym, p) in atoms_cart
        x = SVector{3,Float64}(p)
        f = _fractional(lattice, c - x)
        cells = ntuple(d -> ceil(Int, f[d] - h[d]):floor(Int, f[d] + h[d]), 3)
        for R in Iterators.product(cells...)
            image = x + lattice.A * SVector(R)
            norm(image - c) <= cutoff && push!(images, (_atomic_number(sym), image))
        end
    end
    return images
end
