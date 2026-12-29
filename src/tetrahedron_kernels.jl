# Building blocks of the analytic tetrahedron method: integrals of F(k) g(Δ(k)) over a
# tetrahedron on which F and Δ are linear, for the singular kernels g of a response function.
#
#  * Corner weights. For linear Δ with corner values Δ₁…Δ₄ the Hermite–Genocchi formula turns
#    the volume integral into a divided difference,
#        ∫_T F g(Δ) d³k = |det t| Σ_i F_i G[Δ₁, Δ₂, Δ₃, Δ₄, Δ_i],    G⁗ = g,
#    (t = edge vectors; the node of corner i is repeated). No gradient of Δ is needed.
#  * Divided differences are evaluated without loss of accuracy for close or equal nodes: a
#    group of nodes that is tight compared with its distance from the singular point of G is
#    summed as a Taylor series in the node spread, everything else by the usual recursion.
#  * Higher-order correction of Kawamura, Gohda and Tsuneyuki, PRB 89, 094515 (2014): the
#    corner values are replaced by those of the linear function closest (least squares over the
#    tetrahedron) to the cubic interpolant through 20 mesh points.
#  * Cut of a tetrahedron at a constant-energy plane (Blöchl, Jepsen and Andersen, PRB 49,
#    16223 (1994)), returned as barycentric corner matrices so that cuts can be chained.

using LinearAlgebra
using StaticArrays

# ---------------------------------------------------------------------------------------------
# Kernels: g(x) and the Taylor coefficients G⁽ⁿ⁾(c)/n! of a fourth antiderivative G
# ---------------------------------------------------------------------------------------------

abstract type TetraKernel end
"g(x) = 1 (volume; test case), G = x⁴/24."
struct UnitKernel <: TetraKernel end
"g(x) = δ(x), G = max(x, 0)³/6."
struct DeltaKernel <: TetraKernel end
"g(x) = PV 1/x, G = x³ ln|x| / 6."
struct PrincipalValueKernel <: TetraKernel end
"g(x) = 1/x² (Hadamard finite part), G = −x² ln|x| / 2."
struct InverseSquareKernel <: TetraKernel end

@inline function _taylor(::UnitKernel, c::Float64, n::Int)
    n == 0 && return c^4 / 24
    n == 1 && return c^3 / 6
    n == 2 && return c^2 / 4
    n == 3 && return c / 6
    return n == 4 ? 1 / 24 : 0.0
end

@inline function _taylor(::DeltaKernel, c::Float64, n::Int)
    (c <= 0 || n > 3) && return 0.0
    n == 0 && return c^3 / 6
    n == 1 && return c^2 / 2
    return n == 2 ? c / 2 : 1 / 6
end

@inline function _taylor(::PrincipalValueKernel, c::Float64, n::Int)
    # G⁽ⁿ⁾ = (−1)ⁿ (n−4)! / c^(n−3) for n ≥ 4
    n >= 4 && return (isodd(n) ? -1.0 : 1.0) / (n * (n - 1) * (n - 2) * (n - 3) * c^(n - 3))
    L = log(abs(c))
    n == 0 && return c^3 * L / 6
    n == 1 && return c^2 * (L / 2 + 1 / 6)
    return n == 2 ? c * (L + 5 / 6) / 2 : (L + 11 / 6) / 6
end

@inline function _taylor(::InverseSquareKernel, c::Float64, n::Int)
    # G⁽ⁿ⁾ = (−1)ⁿ (n−3)! / c^(n−2) for n ≥ 3
    n >= 3 && return (isodd(n) ? -1.0 : 1.0) / (n * (n - 1) * (n - 2) * c^(n - 2))
    L = log(abs(c))
    n == 0 && return -c^2 * L / 2
    return n == 1 ? -c * (L + 1 / 2) : -(L + 3 / 2) / 2
end

# ---------------------------------------------------------------------------------------------
# Divided differences that stay accurate for close and repeated nodes
# ---------------------------------------------------------------------------------------------

# A group of sorted nodes y_i ≤ … ≤ y_j is summed as a series when its spread is below this
# fraction of its distance from x = 0, the only point where the G above are not analytic.
# The series then converges like (τ/2)ᵐ; the recursion used otherwise loses at most a factor
# ~1/τ per level.
const _CLUSTER_RATIO = 0.1
const _SERIES_MAX_TERMS = 40

@inline function _is_cluster(lo::Float64, hi::Float64)
    dist = lo > 0 ? lo : (hi < 0 ? -hi : 0.0)
    return hi - lo <= _CLUSTER_RATIO * dist
end

# G[y_i … y_j] = Σ_m a_{k+m} h_m(y − c),  k = j − i,  a_n = G⁽ⁿ⁾(c)/n!,  h_m the complete
# homogeneous symmetric polynomial of degree m (exact for each power (x − c)ⁿ).
function _cluster_series(K::TetraKernel, y::NTuple{5,Float64}, i::Int, j::Int)
    k = j - i
    c = (y[i] + y[j]) / 2
    total = _taylor(K, c, k)
    y[i] == y[j] && return total
    d = ntuple(v -> v <= k + 1 ? y[i+v-1] - c : 0.0, Val(5))
    h = ntuple(_ -> 1.0, Val(5))             # h[v] = h_m(d_1 … d_v), here m = 0
    small = 0
    for m in 1:_SERIES_MAX_TERMS
        h1 = d[1] * h[1]                     # h_m(d_1…d_v) = h_m(d_1…d_{v−1}) + d_v h_{m−1}(d_1…d_v)
        h2 = h1 + d[2] * h[2]
        h3 = h2 + d[3] * h[3]
        h4 = h3 + d[4] * h[4]
        h = (h1, h2, h3, h4, h4 + d[5] * h[5])
        term = _taylor(K, c, k + m) * h[k+1]
        total += term
        # h_m can vanish by symmetry for a single m, so require two negligible terms in a row
        small = abs(term) <= eps(Float64) * abs(total) ? small + 1 : 0
        small == 2 && break
    end
    return total
end

"""
    divided_difference(K, y) -> G[y₁, …, y₅]

Fourth-order divided difference of the antiderivative G of kernel `K` on five nodes sorted
in ascending order; equal nodes are allowed (confluent difference).
"""
function divided_difference(K::TetraKernel, y::NTuple{5,Float64})
    t = ntuple(i -> _taylor(K, y[i], 0), Val(5))      # t[i] = G[y_i … y_{i+len−1}]
    for len in 2:5, i in 1:(6-len)
        j = i + len - 1
        v = _is_cluster(y[i], y[j]) ? _cluster_series(K, y, i, j) :
            (t[i+1] - t[i]) / (y[j] - y[i])
        t = Base.setindex(t, v, i)
    end
    return t[1]
end

# Sorting network for four values: returns the permutation that orders them.
@inline function _sortperm4(x::SVector{4,Float64})
    p = (1, 2, 3, 4)
    swap(p, a, b) = x[p[a]] > x[p[b]] ? Base.setindex(Base.setindex(p, p[b], a), p[a], b) : p
    p = swap(p, 1, 2); p = swap(p, 3, 4); p = swap(p, 1, 3); p = swap(p, 2, 4)
    return swap(p, 2, 3)
end

"""
    tetra_weights(K, Δ) -> SVector{4}

Corner weights w with `∫_T F g(Δ) d³k = |det t| Σ_i F_i w_i` for F and Δ linear on the
tetrahedron T with edge matrix t, `Δ` the four corner values and g the kernel `K`
(w_i = G[Δ₁, Δ₂, Δ₃, Δ₄, Δ_i]). Σ_i w_i is the integral of g(Δ) itself in units of |det t|.

A corner value lying exactly on the singular point x = 0 of a singular kernel is moved off
it by a relative 10⁻¹² (where the plane Δ = 0 only touches the tetrahedron the integral
need not exist; this keeps the result finite). All four values zero gives zero weights.
"""
function tetra_weights(K::TetraKernel, Δ::SVector{4,Float64})
    K isa DeltaKernel && maximum(Δ) <= 0 && return zero(SVector{4,Float64})
    if K isa Union{PrincipalValueKernel,InverseSquareKernel} && any(iszero, Δ)
        scale = maximum(abs, Δ)
        scale == 0 && return zero(SVector{4,Float64})
        Δ = map(x -> x == 0 ? 1e-12 * scale : x, Δ)
    end
    p = _sortperm4(Δ)
    x = (Δ[p[1]], Δ[p[2]], Δ[p[3]], Δ[p[4]])
    w = ntuple(Val(4)) do s                        # repeat the s-th smallest node
        divided_difference(K, ntuple(i -> x[i <= s ? i : i - 1], Val(5)))
    end
    q = invperm(p)
    return SVector(w[q[1]], w[q[2]], w[q[3]], w[q[4]])
end

# ---------------------------------------------------------------------------------------------
# Higher-order correction (Kawamura et al., Table I)
# ---------------------------------------------------------------------------------------------

"""
The 20 sampling points of one tetrahedron in barycentric coordinates (k = Σ_i λ_i k_i): the
corners k₁…k₄ and the 16 outer points of Kawamura et al. (2k₁−k₂, …, k₃−k₄+k₁).
"""
const TETRA_POINTS = (
    (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
    (2, -1, 0, 0), (0, 2, -1, 0), (0, 0, 2, -1), (-1, 0, 0, 2),
    (2, 0, -1, 0), (0, 2, 0, -1), (-1, 0, 2, 0), (0, -1, 0, 2),
    (2, 0, 0, -1), (-1, 2, 0, 0), (0, -1, 2, 0), (0, 0, -1, 2),
    (-1, 1, 0, 1), (1, -1, 1, 0), (0, 1, -1, 1), (1, 0, 1, -1))

# Exponents of the 20 cubic monomials λ₁^a λ₂^b λ₃^c λ₄^d (a+b+c+d = 3): a basis of the cubic
# polynomials on the tetrahedron.
_cubic_exponents() = [(a, b, c, 3 - a - b - c) for a in 0:3 for b in 0:(3-a) for c in 0:(3-a-b)]

# ∫_T Π λ_i^{e_i} d³k / |T| = 3! Π e_i! / (Σ e_i + 3)!
_simplex_moment(e) = Rational{BigInt}(6 * prod(factorial.(e)), factorial(sum(e) + 3))

"""
    tetra_correction_matrix() -> 4×20 Matrix{Rational{BigInt}}

Row i holds the weights of the 20 samples ([`TETRA_POINTS`](@ref)) in the corrected value at
corner i: the samples fix a cubic polynomial P; the corrected corner values c are those of the
linear function ℓ = Σ_i c_i λ_i that minimises ∫_T (P − ℓ)² d³k. Derived here in exact
arithmetic rather than tabulated: all entries are integers over 1260 and each row sums to 1.
"""
function tetra_correction_matrix()
    expo = _cubic_exponents()
    unit(i) = ntuple(j -> Int(j == i), 4)
    # samples = vander · (monomial coefficients of P)
    vander = [Rational{BigInt}(prod(big.(pt) .^ e)) for pt in TETRA_POINTS, e in expo]
    # normal equations  Σ_j ⟨λ_i λ_j⟩ c_j = ⟨λ_i P⟩
    gram = [_simplex_moment(unit(i) .+ unit(j)) for i in 1:4, j in 1:4]
    rhs = [_simplex_moment(unit(i) .+ e) for i in 1:4, e in expo]
    return gram \ (rhs / vander)
end

"Float64 copy of [`tetra_correction_matrix`](@ref)."
const TETRA_CORRECTION = SMatrix{4,20,Float64}(tetra_correction_matrix())

# ---------------------------------------------------------------------------------------------
# Cutting a tetrahedron at a constant-energy plane
# ---------------------------------------------------------------------------------------------

const _Bary = SMatrix{4,4,Float64,16}     # column c = barycentric coordinates of new corner c

# Three tetrahedra filling the prism with triangular faces (a₁,a₂,a₃), (b₁,b₂,b₃) and edges
# a_i–b_i. The two variants use different face diagonals; integrals must not depend on it.
@inline function _prism(a1, a2, a3, b1, b2, b3, variant::Int)
    variant == 1 && return (_Bary([a1 a2 a3 b3]), _Bary([a1 a2 b2 b3]), _Bary([a1 b1 b2 b3]))
    return (_Bary([a1 a2 a3 b1]), _Bary([a2 a3 b1 b3]), _Bary([a2 b1 b2 b3]))
end

"""
    cut_below(e, level; variant=1, inclusive=false) -> (n, pieces)

Part of a tetrahedron where the linear function with corner values `e` is below `level` (or
equal to it with `inclusive`, which matters only where the function is constant), as
`n` ∈ 0:3 tetrahedra (Blöchl et al.: none, the corner tetrahedron, a wedge cut in three, the
whole minus a corner cut in three, or the whole). `pieces[q]` is a 4×4 matrix whose columns
are the barycentric coordinates of the corners of piece q: a linear function with corner
values v has the values `pieces[q]' * v` there, and the piece fills the fraction
`abs(det(pieces[q]))` of the volume.
"""
function cut_below(e::SVector{4,Float64}, level::Float64; variant::Int=1,
                   inclusive::Bool=false)
    whole = one(_Bary)
    nbelow = inclusive ? count(<=(level), e) : count(<(level), e)
    nbelow == 0 && return 0, (whole, whole, whole)
    nbelow == 4 && return 1, (whole, whole, whole)
    p = _sortperm4(e)
    corner(i) = SVector{4,Float64}(ntuple(j -> Float64(j == p[i]), 4))
    function crossing(i, j)                   # point of edge p_i–p_j on the plane
        t = (level - e[p[i]]) / (e[p[j]] - e[p[i]])
        return (1 - t) * corner(i) + t * corner(j)
    end
    if nbelow == 1
        return 1, (_Bary([corner(1) crossing(1, 2) crossing(1, 3) crossing(1, 4)]), whole, whole)
    elseif nbelow == 2
        return 3, _prism(corner(1), crossing(1, 3), crossing(1, 4),
                         corner(2), crossing(2, 3), crossing(2, 4), variant)
    else
        return 3, _prism(corner(1), corner(2), corner(3),
                         crossing(1, 4), crossing(2, 4), crossing(3, 4), variant)
    end
end
