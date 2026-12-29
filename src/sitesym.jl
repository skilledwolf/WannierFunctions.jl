# Symmetry-adapted Wannier functions (SAWF / site_symmetry; Sakuma PRB 87, 235109 (2013)).
# Reads the `.dmn` file written by pw2wannier90 — the k-point↔irreducible map and the band- and
# Wannier-representation matrices — and symmetrises the gauge so the Wannier functions transform
# according to the chosen site-symmetry representation:
#
#     U(gk) = d_g(k) U(k) D_g(k)†,       and U = d_g U D_g† for g in the little group L(k),
#
# with d the band and D the Wannier representation. U(k) is projected onto the symmetric isometries
# at the representative k and the rest of its star follows; the gradient is projected likewise.
# Compare with other codes through gauge-invariant quantities only (Ω, centres, bands).

using LinearAlgebra
using StaticArrays

"""
    Sitesym

Site-symmetry data from a `.dmn`: `ik2ir[ik]` (irreducible index of k), `ir2ik[ir]`
(representative k of irreducible index ir), `kptsym[isym, ir]` (the k reached by applying
`isym` to irreducible point `ir`), and the band/Wannier representation matrices
`d_band[:,:,isym,ir]` (num_bands²) and `d_wann[:,:,isym,ir]` (num_wann²).
"""
struct Sitesym
    nsym::Int
    nkptirr::Int
    ik2ir::Vector{Int}
    ir2ik::Vector{Int}
    kptsym::Matrix{Int}                  # (nsym, nkptirr)
    d_wann::Array{ComplexF64,4}          # (nw, nw, nsym, nkptirr)
    d_band::Array{ComplexF64,4}          # (nb, nb, nsym, nkptirr)
    eps::Float64                         # symmetrize_eps convergence threshold
end

Sitesym(nsym, nkptirr, ik2ir, ir2ik, kptsym, d_wann, d_band) =
    Sitesym(nsym, nkptirr, ik2ir, ir2ik, kptsym, d_wann, d_band, 1e-3)

"""
The same symmetry data with the Wannier representation also on the band side. Once the gauge is
square and built from symmetric Wannier functions, both of its indices transform with D.
"""
wannier_only(s::Sitesym) =
    Sitesym(s.nsym, s.nkptirr, s.ik2ir, s.ir2ik, s.kptsym, s.d_wann, s.d_wann, s.eps)

Base.show(io::IO, ::MIME"text/plain", s::Sitesym) =
    print(io, "Sitesym: ", s.nsym, " symmetries, ", s.nkptirr, " irreducible k")

"""
    read_dmn(path, num_bands, num_wann) -> Sitesym

Read a `seedname.dmn` (formatted, list-directed). Line 2 is `num_bands nsym nkptirr num_kpts`;
then `ik2ir` (num_kpts), `ir2ik` (nkptirr), `kptsym` (nsym×nkptirr, isym fastest), `d_wann`
(nw²×nsym×nkptirr, complex, i fastest), `d_band` (nb²×nsym×nkptirr, complex).
"""
function read_dmn(path::AbstractString, num_bands::Int, num_wann::Int; eps::Float64=1e-3)
    lines = readlines(path)
    # Line 1 is the header comment; everything after is list-directed data. Strip () and commas.
    raw = replace(join(lines[2:end], " "), '(' => ' ', ')' => ' ', ',' => ' ')
    f = split(raw)
    p = 1
    nextint() = (v = parse(Int, f[p]); p += 1; v)
    nb = nextint(); nsym = nextint(); nkptirr = nextint(); nk = nextint()
    nb == num_bands || error("read_dmn: num_bands $nb ≠ $num_bands")
    ik2ir = [nextint() for _ in 1:nk]
    ir2ik = [nextint() for _ in 1:nkptirr]
    kptsym = Matrix{Int}(undef, nsym, nkptirr)
    for ir in 1:nkptirr, is in 1:nsym          # isym fastest
        kptsym[is, ir] = nextint()
    end
    nextcplx() = (re = parse(Float64, f[p]); im = parse(Float64, f[p+1]); p += 2; complex(re, im))
    d_wann = Array{ComplexF64,4}(undef, num_wann, num_wann, nsym, nkptirr)
    for ir in 1:nkptirr, is in 1:nsym, j in 1:num_wann, i in 1:num_wann   # i fastest
        d_wann[i, j, is, ir] = nextcplx()
    end
    d_band = Array{ComplexF64,4}(undef, num_bands, num_bands, nsym, nkptirr)
    for ir in 1:nkptirr, is in 1:nsym, j in 1:num_bands, i in 1:num_bands
        d_band[i, j, is, ir] = nextcplx()
    end
    return Sitesym(nsym, nkptirr, ik2ir, ir2ik, kptsym, d_wann, d_band, eps)
end

"Löwdin orthonormalisation of a square matrix: U = W·V† from the SVD A = W·Σ·V†."
function _ortho_lowdin(A::AbstractMatrix{ComplexF64})
    F = svd(A)
    return F.U * F.Vt
end

"Little-group symmetry indices of irreducible point `ir` (those fixing its representative k)."
_little_group(s::Sitesym, ir::Int) = findall(is -> s.kptsym[is, ir] == s.ir2ik[ir], 1:s.nsym)

"Leading n × n block of the representation matrix of symmetry `g` at irreducible point `ir`."
_rep(d::Array{ComplexF64,4}, g::Int, ir::Int, n::Int=size(d, 1)) = @view d[1:n, 1:n, g, ir]

"""
Largest factor by which one symmetrisation pass can leave the amplitude of incomplete states. If the
window keeps p of the d partners of a multiplet, the group average multiplies them by p/d; the
irreducible representations of the little groups have d ≤ 8.
"""
const INCOMPLETE_RETENTION = 7 / 8

"Number of symmetrisation passes after which incomplete states have an amplitude below `δ`."
_passes_to_reach(δ::Float64) = ceil(Int, log(δ) / log(INCOMPLETE_RETENTION))

"""
    nearest_symmetric_isometry(U0, s, ir, dband, dwann, n; eps=s.eps) -> U

Symmetric isometry (n × num_wann) near the first `n` rows of `U0` at the representative of `ir`.
Averaging d_g† U D_g over the little group and orthonormalising is exact in one pass for unitary
representations. An energy window that cuts a degenerate multiplet makes d non-unitary; each pass
then only reduces the weight of the incomplete states. The passes stop when the residual
Σ_ij |Σ_g (1 − U† d_g† U D_g)|_ij is below `eps` (`symmetrize_eps`). It is quadratic in the amplitude
δ of the incomplete states, about |L| num_wann δ², which also gives the number of passes needed.
"""
function nearest_symmetric_isometry(U0::AbstractMatrix{ComplexF64}, s::Sitesym, ir::Int,
                                    dband::Array{ComplexF64,4}, dwann::Array{ComplexF64,4},
                                    n::Int; eps::Float64=s.eps)
    U = _ortho_lowdin(@view U0[1:n, :])
    L = _little_group(s, ir)
    length(L) == 1 && return U
    half = similar(U)
    average = similar(U)
    for _ in 0:_passes_to_reach(sqrt(min(eps, 0.1) / (length(L) * size(U, 2))))
        fill!(average, 0)
        for g in L
            mul!(half, _rep(dband, g, ir, n)', U)
            mul!(average, half, _rep(dwann, g, ir), 1 / length(L), 1)
        end
        length(L) * sum(abs, I - U' * average) < eps && return U
        U = _ortho_lowdin(average)
    end
    @warn "symmetrisation of the gauge did not converge" ir eps maxlog = 10
    return U
end

"Set X(gk) = left_g X(k) right_g† on the star of `ir`, each k-point once, from its representative."
function _fill_star!(X::AbstractArray{ComplexF64,3}, s::Sitesym, ir::Int, left, right)
    k = s.ir2ik[ir]
    n = size(X, 1)
    done = Set(k)
    for g in 1:s.nsym
        gk = s.kptsym[g, ir]
        gk in done && continue
        push!(done, gk)
        X[:, :, gk] = _rep(left, g, ir, n) * (@view X[:, :, k]) * _rep(right, g, ir)'
    end
    return X
end

"""
    symmetrize_u!(U, s, dband, dwann; n=size(U, 1)) -> U

Make the gauge symmetry-adapted: symmetrise it at the representatives and carry it over to their
stars. Only the first `n` rows are used and changed.
"""
function symmetrize_u!(U::Array{ComplexF64,3}, s::Sitesym, dband::Array{ComplexF64,4},
                       dwann::Array{ComplexF64,4}; n::Int=size(U, 1))
    Un = @view U[1:n, :, :]
    for ir in 1:s.nkptirr
        k = s.ir2ik[ir]
        Un[:, :, k] = nearest_symmetric_isometry((@view U[:, :, k]), s, ir, dband, dwann, n)
        _fill_star!(Un, s, ir, dband, dwann)
    end
    return U
end

"Extend generators from the representatives to their stars, X(gk) = D_g X(k) D_g†."
function symmetrize_rotation!(d::Array{ComplexF64,3}, s::Sitesym)
    for ir in 1:s.nkptirr
        _fill_star!(d, s, ir, s.d_wann, s.d_wann)
    end
    return d
end

"""
(1/|L|) Σ_g R_g† X(gk) R_g over all symmetries, k the representative of `ir`; `X(k)` returns a
matrix. For exact representations this is the little-group average times the size of the star.
"""
function _collect_star(X::F, s::Sitesym, ir::Int, R::Array{ComplexF64,4}) where {F}
    n = size(X(s.ir2ik[ir]), 1)
    total = zeros(ComplexF64, n, n)
    half = similar(total)
    for g in 1:s.nsym
        Rg = _rep(R, g, ir, n)
        mul!(half, X(s.kptsym[g, ir]), Rg)
        mul!(total, Rg', half, 1, 1)
    end
    return total ./ length(_little_group(s, ir))
end

"""
    symmetrize_gradient!(G, s) -> G

Gradient with respect to the symmetric rotations. The generator at a representative determines those
of its star, so the whole star contributes to its gradient; `G` is zero at all other k-points.
"""
function symmetrize_gradient!(G::Array{ComplexF64,3}, s::Sitesym)
    at_reps = [_collect_star(k -> (@view G[:, :, k]), s, ir, s.d_wann) for ir in 1:s.nkptirr]
    fill!(G, 0)
    for ir in 1:s.nkptirr
        G[:, :, s.ir2ik[ir]] = at_reps[ir]
    end
    return G
end

"""
    symmetrize_zmatrix!(Z, s) -> Z

Collect the disentanglement matrices of each star at its representative, with the weight of the whole
star. The entries of the other k-points are left as they are and mean nothing afterwards.
"""
function symmetrize_zmatrix!(Z::Vector{Matrix{ComplexF64}}, s::Sitesym)
    for ir in 1:s.nkptirr
        Z[s.ir2ik[ir]] = _collect_star(k -> Z[k], s, ir, s.d_band)
    end
    return Z
end

"A fixed dense matrix without symmetry; `seed` gives different ones."
_generic_matrix(m::Int, n::Int, seed::Int) =
    [cis(seed * (1.3i + 2.7j) + 0.9i * j^2) * (1 + sin(3.1i + seed * j)) for i in 1:m, j in 1:n]

"""
Irreducible content of the unitary matrices `D` (one per group element): a list of
`(; dim, multiplicity, character)`. A Hermitian matrix averaged over the group commutes with it, and
if it is otherwise generic each of its eigenspaces carries one irreducible copy (Schur's lemma).
"""
function _irreps(D)
    n = size(first(D), 1)
    for seed in 1:20
        X = _generic_matrix(n, n, seed)
        values, vectors = _hermitian_eigen!(sum(d' * (X + X') * d for d in D))
        tol = 1e-5 * maximum(abs, values)
        starts = [1; findall(>(tol), diff(values)) .+ 1; n + 1]
        spaces = [vectors[:, starts[i]:starts[i+1]-1] for i in 1:length(starts)-1]
        characters = [[tr(V' * d * V) for d in D] for V in spaces]
        # Σ_g |χ(g)|² = |G| marks an irreducible copy; otherwise two eigenvalues were too close.
        all(χ -> isapprox(sum(abs2, χ), length(D); rtol=1e-3), characters) || continue
        irreps = @NamedTuple{dim::Int, multiplicity::Int, character::Vector{ComplexF64}}[]
        for (V, χ) in zip(spaces, characters)
            i = findfirst(r -> abs(dot(r.character, χ)) > length(D) / 2, irreps)
            if i === nothing
                push!(irreps, (; dim=size(V, 2), multiplicity=1, character=χ))
            else
                irreps[i] = merge(irreps[i], (; multiplicity=irreps[i].multiplicity + 1))
            end
        end
        return irreps
    end
    error("site_symmetry: cannot split the Wannier representation into irreducible parts")
end

"""
Orthonormal basis of the band states whose images under all matrices `d` stay inside the window.
A window that cuts a degenerate multiplet leaves some of its states without all their partners;
those cannot build a symmetric Wannier function.
"""
function _complete_multiplets(d)
    values, vectors = _hermitian_eigen!(sum(dg' * dg for dg in d) ./ length(d))
    return vectors[:, values .> 0.99]
end

"""
Projector onto the subspace that maximises tr(P Z) among those that transform like `D` under the
group matrices `d`. Z commutes with d, so each irrep separates: from the space where d acts as that
irrep, take as many of the top multiplets of Z as `D` contains.
"""
function _symmetric_top_projector(Z::AbstractMatrix{ComplexF64}, d, D)
    W = _complete_multiplets(d)
    ZW = W' * Z * W
    dW = [W' * dg * W for dg in d]
    P = zeros(ComplexF64, size(ZW))
    for (; dim, multiplicity, character) in _irreps(D)
        isotypic = (dim / length(d)) .* sum(conj(χ) .* dg for (χ, dg) in zip(character, dW))
        values, vectors = _hermitian_eigen!(isotypic)
        Q = vectors[:, values .> 0.5]
        need = dim * multiplicity
        size(Q, 2) >= need || error("site_symmetry: the bands in the window contain too few " *
                                    "states of a symmetry that the Wannier functions need")
        V = Q * _hermitian_eigen!(Q' * ZW * Q)[2][:, end-need+1:end]
        mul!(P, V, V', 1, 1)
    end
    return W * P * W'
end

"Change of the subspace, in norm, below which it counts as settled. Ω_I follows to first order."
const SUBSPACE_ACCURACY = 1e-9

"""
    optimal_symmetric_subspace!(U, Z, s, ik, n) -> λ

Optimal symmetric subspace at the representative k-point `ik` (Sakuma, PRB 87, 235109 (2013)):
starting from `U` (n × num_wann, updated in place), maximise tr(U†ZU) over the isometries that
satisfy the little-group condition. Returns λ = U†ZU.

The direct solution per irrep comes first; within its subspace, U stays as close as possible to its
old value. It is final for an exact representation. If the window cuts a multiplet, d is not unitary
and the condition holds only to the bound of [`nearest_symmetric_isometry`](@ref), which leaves room
for a small admixture of the incomplete states. Block power steps U ← (Z − z_min)U on all columns
together, each followed by the projection, settle this admixture. Since the shifted Z is positive,
such a step never lowers tr(U†ZU). A projection forgets the previous admixture by the factor
`INCOMPLETE_RETENTION` or better, so the wanted accuracy fixes the number of steps.
"""
function optimal_symmetric_subspace!(U::AbstractMatrix{ComplexF64}, Z::AbstractMatrix{ComplexF64},
                                     s::Sitesym, ik::Int, n::Int)
    ir = s.ik2ir[ik]
    project(V) = nearest_symmetric_isometry(V, s, ir, s.d_band, s.d_wann, n)
    L = _little_group(s, ir)
    d = [_rep(s.d_band, g, ir, n) for g in L]
    P = _symmetric_top_projector(Z, d, [_rep(s.d_wann, g, ir) for g in L])
    V = P * U
    # The old subspace can be orthogonal to part of the new one. Any symmetric matrix then serves.
    if minimum(svdvals(V)) < 1e-6
        X = _generic_matrix(n, size(U, 2), 1)
        V = P * sum(_rep(s.d_band, g, ir, n)' * X * _rep(s.d_wann, g, ir) for g in L)
    end
    U .= project(V)
    if size(_complete_multiplets(d), 2) < n
        shifted = Z - eigmin(Hermitian(Z)) * I
        for _ in 1:_passes_to_reach(SUBSPACE_ACCURACY)
            U_old = copy(U)
            U .= project(shifted * U)
            norm(U - U_old) < SUBSPACE_ACCURACY && break
        end
    end
    return U' * Z * U
end
