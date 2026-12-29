# The `-pp` mode: neighbour mesh, projections and the `.nnkp` file, from the `.win` alone.

using LinearAlgebra
using Printf
using StaticArrays

# ---------------------------------------------------------------------------
# Neighbour mesh: shells of b-vectors whose weights satisfy Σ_b w_b b_α b_β = δ_αβ (Marzari,
# Vanderbilt, PRB 56, 12847 (1997), Appendix B; Mostofi et al., Comput. Phys. Commun. 178, 685
# (2008)), and the neighbours k + b = k_j + G of every k-point.
#
# Vectors between points of the N1×N2×N3 mesh are integer triples n, b = Σ_i (n_i/N_i) b_i. All
# matching is done on these integers, so the digits to which the k-points are written do not matter.
# ---------------------------------------------------------------------------

"Vectors of equal length between mesh points, in steps of the mesh."
struct Shell
    radius::Float64                          # Å⁻¹
    steps::Vector{SVector{3,Int}}
end

"Cartesian vectors (columns, Å⁻¹) of one step along each direction of the mesh."
_mesh_steps(lattice::Lattice, mp_grid) = lattice.B * Diagonal(1 ./ SVector{3,Float64}(mp_grid))

"The `count` innermost shells; a shell holds the radii within `tol` (Å⁻¹) of its first one."
function mesh_shells(lattice::Lattice, mp_grid::NTuple{3,Int}, count::Int, tol::Float64)
    S = _mesh_steps(lattice, mp_grid)
    Sinv = inv(S)
    # Start from a sphere that holds a dozen mesh points per shell; grow it if that is too few.
    rmax = cbrt(12count * abs(det(S)))
    while true
        reach = Tuple(floor(Int, rmax * norm(Sinv[i, :])) for i in 1:3)   # |n_i| within rmax
        steps = [SVector(n) for n in Iterators.product((-r:r for r in reach)...) if any(!=(0), n)]
        sphere = sort!([(norm(S * n), n) for n in steps]; by=first)
        shells = Shell[]
        for (r, n) in sphere
            r <= rmax || break
            if isempty(shells) || r > shells[end].radius + tol
                push!(shells, Shell(r, SVector{3,Int}[]))
            end
            push!(shells[end].steps, n)
        end
        filter!(s -> s.radius + tol <= rmax, shells)      # the sphere may cut the last one
        length(shells) >= count && return shells[1:count]
        rmax *= 1.5
    end
end

# Tensors of unit norm are independent if their smallest singular value exceeds this, and directions
# differ if the sine of their angle does.
const SHELL_INDEPENDENCE = 1e-4

"""
    select_shells(shells, S, tol) -> (chosen, weights)

Shells, from the innermost outwards, that satisfy the completeness relation (B1) of MV97, and
their weights (Å²). `S` holds the mesh steps. Two kinds of shell are passed over:

- one with a vector parallel to a chosen one. It would measure the same derivative with a longer
  step, and could take the weight from the nearer neighbours;
- one whose tensor `Σ_b b_α b_β` is linearly dependent on those of the chosen shells.
"""
function select_shells(shells::Vector{Shell}, S, tol::Float64)
    identity6 = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
    chosen = Int[]
    directions = SVector{3,Float64}[]
    sizes = Float64[]
    tensors = zeros(6, 0)                                 # one column per chosen shell, normalised
    for (i, shell) in enumerate(shells)
        bs = [S * n for n in shell.steps]
        units = normalize.(bs)
        any(norm(cross(u, v)) < SHELL_INDEPENDENCE for u in units, v in directions) && continue
        column = sum(_symmetric_components, bs)
        F = svd(hcat(tensors, normalize(column)))
        minimum(F.S) < SHELL_INDEPENDENCE && continue
        push!(chosen, i)
        append!(directions, units)
        push!(sizes, norm(column))
        tensors = hcat(tensors, normalize(column))
        x = F.V * ((F.U' * identity6) ./ F.S)             # least squares
        all(abs.(tensors * x - identity6) .< tol) && return chosen, x ./ sizes
    end
    error("k-mesh: no weights satisfy the completeness relation (B1) with the first " *
          "$(length(shells)) shells; check the k-points, or raise search_shells or kmesh_tol")
end

"The components xx, yy, zz, xy, xz, yz of `b bᵀ`."
_symmetric_components(b) =
    SVector(b[1]^2, b[2]^2, b[3]^2, b[1] * b[2], b[1] * b[3], b[2] * b[3])

"The k-points as integer positions on their mesh, counted from the first one."
struct MeshIndex
    N::SVector{3,Int}
    position::Vector{SVector{3,Int}}
    table::Array{Int,3}                      # k-point at each position modulo N, plus one
end

function MeshIndex(kfrac::Vector{SVector{3,Float64}}, mp_grid::NTuple{3,Int})
    N = SVector(mp_grid)
    position = map(kfrac) do k
        x = (k - kfrac[1]) .* N
        n = round.(Int, x)
        # A twentieth of a step leaves room for k-points written with few digits.
        maximum(abs, x - n) < 0.05 ||
            error("k-mesh: k-point $(Tuple(k)) is not on the regular mesh mp_grid = $mp_grid")
        n
    end
    table = zeros(Int, mp_grid)
    for (j, n) in enumerate(position)
        table[(mod.(n, N) .+ 1)...] = j
    end
    length(kfrac) == prod(N) && all(>(0), table) ||
        error("k-mesh: the $(length(kfrac)) k-points do not fill the mesh mp_grid = $mp_grid")
    return MeshIndex(N, position, table)
end

"A neighbour of some k-point: k-point `j` shifted by the reciprocal lattice vector `G`."
struct Neighbour
    j::Int
    G::SVector{3,Int}
end

"The neighbour of k-point `k` at `step` mesh steps."
function _neighbour(mesh::MeshIndex, k::Int, step::SVector{3,Int})
    n = mesh.position[k] + step
    j = mesh.table[(mod.(n, mesh.N) .+ 1)...]
    return Neighbour(j, (n - mesh.position[j]) .÷ mesh.N)     # an exact division
end

"Rank of |G| for each vector in `Gs`; lengths within 1e-8 Å⁻¹ share a rank."
function _length_ranks(Gs, B)
    ranks = Dict{SVector{3,Int},Int}()
    rank, level = 0, -Inf
    for (len, G) in sort!([(norm(B * G), G) for G in unique(Gs)]; by=first)
        if len - level > 1e-8
            rank, level = rank + 1, len
        end
        ranks[G] = rank
    end
    return ranks
end

"""
    mesh_neighbours(kfrac, lattice, mp_grid; tol=1e-6, search_shells=36, order=1,
                    gamma_only=false) -> (kpb, gpb, info)

Neighbours of every k-point for the finite differences: `k + b = kfrac[kpb[n, k]] + gpb[:, n, k]`,
as in [`BVectors`](@ref). Shells within `tol` (Å⁻¹) of each other are one, and at most
`search_shells` shells are tried.

The order is that of the `.nnkp` and `.mmn` files of wannier90.x and pw2wannier90.x: by shell,
|G|, G in descending lexicographic order, k-point index. `order` > 1 (`higher_order_n`) appends the
neighbours at 2b, …, `order`·b, one block per multiple in the order of the first. `gamma_only`
keeps the first vector of each pair ±b, since M(−b) = M(b)† at Γ.

`info` describes the first-order shells: `shells` (positions in the list of all shells by
radius), `weights` (Å²), radii `dnn` (Å⁻¹) and multiplicities `multi`. `info.nntot` is the total
number of neighbours per k-point.
"""
function mesh_neighbours(kfrac::Vector{SVector{3,Float64}}, lattice::Lattice,
                         mp_grid::NTuple{3,Int}; tol::Float64=KMESH_TOL_DEFAULT,
                         search_shells::Int=36, order::Int=1, gamma_only::Bool=false)
    mesh = MeshIndex(kfrac, mp_grid)
    all_shells = mesh_shells(lattice, mp_grid, search_shells, tol)
    chosen, weights = select_shells(all_shells, _mesh_steps(lattice, mp_grid), tol)
    shells = all_shells[chosen]

    steps = _ordered_steps(mesh, shells, lattice)
    gamma_only && (steps = _keep_half(steps, order))
    neighbours = [_neighbour(mesh, k, m * steps[n, k])
                  for n in axes(steps, 1), m in 1:order, k in axes(steps, 2)]
    neighbours = reshape(neighbours, :, length(kfrac))
    kpb = [nb.j for nb in neighbours]
    gpb = [neighbours[n, k].G[i] for i in 1:3, n in axes(neighbours, 1), k in axes(neighbours, 2)]
    return kpb, gpb, (; shells=chosen, weights, nntot=size(kpb, 1),
                      dnn=[s.radius for s in shells], multi=[length(s.steps) for s in shells])
end

"The mesh steps `[n, k]` to the first-order neighbours of each k-point, in file order."
function _ordered_steps(mesh::MeshIndex, shells::Vector{Shell}, lattice::Lattice)
    steps = [(s, n) for (s, shell) in enumerate(shells) for n in shell.steps]
    neighbours = [_neighbour(mesh, k, n) for (_, n) in steps, k in eachindex(mesh.position)]
    ranks = _length_ranks((nb.G for nb in neighbours), lattice.B)
    ordered = Matrix{SVector{3,Int}}(undef, size(neighbours))
    for k in axes(neighbours, 2)
        key(i) = (nb = neighbours[i, k]; (steps[i][1], ranks[nb.G], Tuple(-nb.G), nb.j))
        ordered[:, k] = last.(steps[sort(eachindex(steps); by=key)])
    end
    return ordered
end

"At Γ alone, keep the first of each pair ±b."
function _keep_half(steps::Matrix{SVector{3,Int}}, order::Int)
    size(steps, 2) == 1 || error("gamma_only requires a single k-point")
    order == 1 || error("gamma_only does not support higher_order_n > 1")
    list = vec(steps)
    partner = [findfirst(==(-b), list) for b in list]
    any(isnothing, partner) && error("gamma_only: the neighbours do not come in pairs ±b")
    return steps[partner .> eachindex(list), :]
end

# ---------------------------------------------------------------------------
# Projections: parse the .win `projections` block into per-orbital entries.
# ---------------------------------------------------------------------------

"""
One projection: site (fractional), angular character (l, mr), radial node count, axes; for
spinor projections `s = ±1` selects the spin component along `s_qaxis` (`s = 0` ⇒ spatial).
"""
struct Projection
    site::SVector{3,Float64}
    l::Int
    mr::Int
    radial::Int
    z::SVector{3,Float64}
    x::SVector{3,Float64}
    zona::Float64
    s::Int
    s_qaxis::SVector{3,Float64}
end
Projection(site, l, mr, radial, z, x, zona) =
    Projection(site, l, mr, radial, z, x, zona, 0, SVector(0.0, 0.0, 1.0))

# Names of the angular functions of each l (l < 0: hybrids), in the order of `mr`: Wannier90 user
# guide, "Projections".
const ORBITAL_NAMES = Dict{Int,Vector{String}}(
    0 => ["s"],
    1 => ["pz", "px", "py"],
    2 => ["dz2", "dxz", "dyz", "dx2-y2", "dxy"],
    3 => ["fz3", "fxz2", "fyz2", "fz(x2-y2)", "fxyz", "fx(x2-3y2)", "fy(3x2-y2)"],
    -1 => ["sp-1", "sp-2"],
    -2 => ["sp2-1", "sp2-2", "sp2-3"],
    -3 => ["sp3-1", "sp3-2", "sp3-3", "sp3-4"],
    -4 => ["sp3d-1", "sp3d-2", "sp3d-3", "sp3d-4", "sp3d-5"],
    -5 => ["sp3d2-1", "sp3d2-2", "sp3d2-3", "sp3d2-4", "sp3d2-5", "sp3d2-6"],
)
const ORBITAL_SETS = Dict("s" => 0, "p" => 1, "d" => 2, "f" => 3, "sp" => -1, "sp2" => -2,
                          "sp3" => -3, "sp3d" => -4, "sp3d2" => -5)

# label → (l, [mr...]); the name of a set stands for all its functions.
const ORBITALS = merge(
    Dict(name => (l, [mr]) for (l, names) in ORBITAL_NAMES for (mr, name) in enumerate(names)),
    Dict(set => (l, collect(eachindex(ORBITAL_NAMES[l]))) for (set, l) in ORBITAL_SETS))

"""
Angular functions `(l, [mr...])` in the orbital part of a projection line. States are separated
by `;` and names also by `,`; numbers are given as `l=2`, `l=2,mr=1` or `l=2,mr=1,4`. The result is
sorted by l, as in the `.nnkp` files of wannier90.x ("Pt: d;s;p" gives s, p, d).
"""
function _parse_orbitals(spec::AbstractString)
    orbitals = Tuple{Int,Vector{Int}}[]
    for state in split(replace(lowercase(spec), r"\s" => ""), ';')
        numbers = match(r"^l=([+-]?\d+)(?:,mr=(\d+(?:,\d+)*))?$", state)
        if numbers === nothing
            for name in split(state, ',')
                haskey(ORBITALS, name) || error("projections: unknown orbital `$name` in `$spec` " *
                    "(supported: l=…[,mr=…], $(join(sort(collect(keys(ORBITALS))), ", ")))")
                push!(orbitals, ORBITALS[name])
            end
        else
            l = parse(Int, numbers[1])
            names = get(ORBITAL_NAMES, l, nothing)
            names === nothing && error("projections: l = $l is not in -5:3")
            mrs = numbers[2] === nothing ? collect(eachindex(names)) :
                  parse.(Int, split(numbers[2], ','))
            issubset(mrs, eachindex(names)) ||
                error("projections: mr must be in 1:$(length(names)) for l = $l, got `$state`")
            push!(orbitals, (l, mrs))
        end
    end
    return sort!(orbitals; by=first)
end

"Parse the atoms_frac / atoms_cart block into (species, fractional site) pairs."
function parse_atoms(win::WinInput)
    atoms = Tuple{String,SVector{3,Float64}}[]
    if haskey(win.blocks, "atoms_frac")
        for ln in win.blocks["atoms_frac"]
            t = split(ln)
            length(t) >= 4 || continue
            push!(atoms, (String(t[1]), SVector{3,Float64}(parse_f64.(t[2:4])...)))
        end
    elseif haskey(win.blocks, "atoms_cart")
        scale = 1.0
        Ainv = inv(win.unit_cell)
        for ln in win.blocks["atoms_cart"]
            t = split(ln)
            if length(t) == 1
                u = lowercase(t[1])
                (u == "bohr" || u == "b") && (scale = BOHR)
                continue
            end
            length(t) >= 4 || continue
            cart = scale .* SVector{3,Float64}(parse_f64.(t[2:4])...)
            push!(atoms, (String(t[1]), Ainv * cart))
        end
    end
    return atoms
end

"""
    parse_projections(win) -> Vector{Projection}

Parse the `projections` block: `Species:orb[;orb2...]`, `f=x,y,z:orb`, or `c=x,y,z:orb` sites
(Å, or Bohr after a line `bohr`), with orbitals by name or as `l=2,mr=1,4`
(a species expands to every atom of that species, in atoms-block order). Default z-axis (0,0,1),
x-axis (1,0,0), zona 1.0, radial 1, the user-guide defaults.
"""
function parse_projections(win::WinInput; spinors::Bool=_getbool(win.raw, "spinors", false))
    haskey(win.blocks, "projections") || return Projection[]
    atoms = parse_atoms(win)
    projs = Projection[]
    scale = 1.0
    for ln in win.blocks["projections"]
        lc = strip(ln)
        (isempty(lc) || lowercase(lc) in ("random", "ang")) && continue
        if lowercase(lc) == "bohr"           # unit of the `c=` sites below
            scale = BOHR
            continue
        end
        parts = split(lc, ':')
        length(parts) >= 2 || error("projections: cannot parse line `$ln`")
        sitespec = strip(parts[1])
        orbspec = strip(parts[2])            # axis/zona modifiers (parts 3+) not yet supported
        length(parts) > 2 && @warn "projections: axis/zona modifiers not supported, using defaults" line = ln maxlog = 1
        # resolve site(s)
        sites = SVector{3,Float64}[]
        low = lowercase(sitespec)
        if startswith(low, "f=")
            push!(sites, SVector{3,Float64}(parse_f64.(split(sitespec[3:end], ','))...))
        elseif startswith(low, "c=")
            cart = scale * SVector{3,Float64}(parse_f64.(split(sitespec[3:end], ','))...)
            push!(sites, inv(win.unit_cell) * cart)
        else
            for (sp, frac) in atoms
                sp == sitespec && push!(sites, frac)
            end
            isempty(sites) && error("projections: no atoms of species `$sitespec` " *
                                    "(have: $(unique(first.(atoms))))")
        end
        orbs = _parse_orbitals(orbspec)
        for site in sites, (l, mrs) in orbs, mr in mrs
            if spinors
                for spin in (1, -1)     # up/down interleaved, as in the .nnkp of wannier90.x
                    push!(projs, Projection(site, l, mr, 1, SVector(0.0, 0.0, 1.0),
                                            SVector(1.0, 0.0, 0.0), 1.0, spin,
                                            SVector(0.0, 0.0, 1.0)))
                end
            else
                push!(projs, Projection(site, l, mr, 1,
                                        SVector(0.0, 0.0, 1.0), SVector(1.0, 0.0, 0.0), 1.0))
            end
        end
    end
    return projs
end

# ---------------------------------------------------------------------------
# The file
# ---------------------------------------------------------------------------

_f(x, w, d) = lpad(@sprintf("%.*f", d, x), w)

"""
    write_nnkp(path, lattice, kfrac, projs, nnlist, nncell; exclude_bands=Int[], calc_only_A=false)

Write a `.nnkp` file in the format of `wannier90.x -pp`.
"""
function write_nnkp(path::AbstractString, lattice::Lattice, kfrac::Vector{SVector{3,Float64}},
                   projs::Vector{Projection}, nnlist::Matrix{Int}, nncell::Array{Int,3};
                   exclude_bands::Vector{Int}=Int[], calc_only_A::Bool=false)
    nk = length(kfrac)
    nntot = size(nnlist, 2)
    open(path, "w") do io
        println(io, "# File written by WannierFunctions.jl\n")
        println(io, "calc_only_A  :  ", calc_only_A ? "T" : "F", "\n")
        println(io, "begin real_lattice")
        for i in 1:3   # row i = lattice vector a_i (columns of lattice.A)
            println(io, _f(lattice.A[1, i], 12, 7), _f(lattice.A[2, i], 12, 7), _f(lattice.A[3, i], 12, 7))
        end
        println(io, "end real_lattice\n")
        println(io, "begin recip_lattice")
        for i in 1:3   # row i = reciprocal vector b_i
            println(io, _f(lattice.B[1, i], 12, 7), _f(lattice.B[2, i], 12, 7), _f(lattice.B[3, i], 12, 7))
        end
        println(io, "end recip_lattice\n")
        println(io, "begin kpoints")
        println(io, lpad(nk, 6))
        for k in kfrac
            println(io, _f(k[1], 14, 8), _f(k[2], 14, 8), _f(k[3], 14, 8))
        end
        println(io, "end kpoints\n")
        spinor = !isempty(projs) && projs[1].s != 0
        blockname = spinor ? "spinor_projections" : "projections"
        println(io, "begin ", blockname)
        println(io, lpad(length(projs), 6))
        for p in projs
            println(io, _f(p.site[1], 10, 5), " ", _f(p.site[2], 10, 5), " ", _f(p.site[3], 10, 5),
                    "   ", lpad(p.l, 3), lpad(p.mr, 3), lpad(p.radial, 3))
            println(io, "  ", _f(p.z[1], 11, 7), _f(p.z[2], 11, 7), _f(p.z[3], 11, 7), " ",
                    _f(p.x[1], 11, 7), _f(p.x[2], 11, 7), _f(p.x[3], 11, 7), " ", _f(p.zona, 7, 2))
            spinor && println(io, "  ", lpad(p.s, 3), " ", _f(p.s_qaxis[1], 11, 7),
                              _f(p.s_qaxis[2], 11, 7), _f(p.s_qaxis[3], 11, 7))
        end
        println(io, "end ", blockname, "\n")
        println(io, "begin nnkpts")
        println(io, lpad(nntot, 4))
        for k in 1:nk, nn in 1:nntot
            println(io, lpad(k, 8), lpad(nnlist[k, nn], 8), "   ",
                    lpad(nncell[1, k, nn], 4), lpad(nncell[2, k, nn], 4), lpad(nncell[3, k, nn], 4))
        end
        println(io, "end nnkpts\n")
        println(io, "begin exclude_bands")
        println(io, lpad(length(exclude_bands), 4))
        for b in exclude_bands
            println(io, lpad(b, 4))
        end
        println(io, "end exclude_bands")
    end
    return path
end

"""
    parse_exclude_bands(win) -> Vector{Int}

Parse the `exclude_bands` range list (`exclude_bands = 1-4,10`) into a sorted index list.
"""
function parse_exclude_bands(win::WinInput)
    haskey(win.raw, "exclude_bands") || return Int[]
    out = Int[]
    for tok in split(win.raw["exclude_bands"], ',')
        t = strip(tok)
        isempty(t) && continue
        m = match(r"^(\d+)\s*-\s*(\d+)$", t)
        if m !== nothing
            append!(out, parse(Int, m.captures[1]):parse(Int, m.captures[2]))
        else
            push!(out, parse(Int, t))
        end
    end
    return sort!(unique!(out))
end

"""
    generate_nnkp(seedname; out=seedname * ".nnkp") -> (out, info)

The `-pp` mode: choose the b-vectors for the mesh in `seedname.win` (no `.mmn` required) and write
the `.nnkp` file for the DFT interface. `info` is that of [`mesh_neighbours`](@ref).
"""
function generate_nnkp(seedname::AbstractString; out::AbstractString=seedname * ".nnkp")
    win = read_win(seedname * ".win")
    lattice = Lattice(win.unit_cell)
    kpb, gpb, info = mesh_neighbours(win.kpoints, lattice, win.mp_grid; tol=win.kmesh_tol,
                                     search_shells=win.search_shells,
                                     order=_getint(win.raw, "higher_order_n", 1),
                                     gamma_only=win.gamma_only)
    write_nnkp(out, lattice, win.kpoints, parse_projections(win), permutedims(kpb),
               permutedims(gpb, (1, 3, 2)); exclude_bands=parse_exclude_bands(win))
    return out, info
end
