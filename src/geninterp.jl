# Generalised interpolation (postw90's geninterp module): band energies — and optionally their
# Cartesian k-derivatives (band velocities, Hellmann–Feynman: dE_n/dk_α = Re[U†∂_αH U]_nn) —
# at an arbitrary user-supplied k-point list, written in the seedname_geninterp.dat format.

using Printf
using StaticArrays

"""
Light per-k interpolation: eigenvalues and (optionally) their Cartesian derivatives (eV·Å),
`dE[α, n] = Re[U†∂_αH U]_nn`. Where bands are degenerate this is the diagonal in an arbitrary
basis of the degenerate subspace, not the slopes of the bands (no degenerate perturbation
theory, i.e. `use_degen_pert = false`); only the sum over the degenerate bands is defined there.
"""
function eig_deleig(bm::BerryModel, kfrac::AbstractVector; deriv::Bool=true)
    E, dE, _ = eig_deleig_vec(bm, kfrac; deriv=deriv)
    return E, dE
end

"As `eig_deleig`, additionally returning the eigenvector matrix U (WF row, band column)."
eig_deleig_vec(bm::BerryModel, kfrac::AbstractVector; deriv::Bool=true) =
    eig_deleig_vec!(BerryKWork(num_wann(bm)), bm, kfrac; deriv=deriv)

"In-place [`eig_deleig_vec`](@ref) reusing `w`'s buffers (for chunked k-loops)."
function eig_deleig_vec!(w::BerryKWork, bm::BerryModel, kfrac::AbstractVector; deriv::Bool=true)
    nw = num_wann(bm)
    H = w.H
    dH = w.dH
    fill!(H, 0)
    for c in 1:3
        fill!(dH[c], 0)
    end
    kf = SVector{3,Float64}(kfrac...)
    if bm.wsdist === nothing
        for ir in 1:length(bm.irvec)
            fac = cis(TWOPI * dot(kf, SVector{3,Float64}(bm.irvec[ir]...))) / bm.ndegen[ir]
            @views H .+= fac .* bm.Hr[:, :, ir]
            if deriv
                R = bm.Rcart[ir]
                @views for c in 1:3
                    dH[c] .+= (fac * im * R[c]) .* bm.Hr[:, :, ir]
                end
            end
        end
    else
        for ir in 1:length(bm.irvec)
            nd0 = bm.ndegen[ir]
            for j in 1:nw, i in 1:nw
                dl = bm.wsdist[i, j, ir]
                wgt = 1.0 / (nd0 * length(dl))
                h = bm.Hr[i, j, ir]
                for Rt in dl
                    ph = wgt * cis(TWOPI * dot(kf, SVector{3,Float64}(Rt...)))
                    H[i, j] += ph * h
                    if deriv
                        Rc = bm.lattice.A * SVector{3,Float64}(Rt...)
                        for c in 1:3
                            dH[c][i, j] += ph * im * Rc[c] * h
                        end
                    end
                end
            end
        end
    end
    w.tmp .= (H .+ H') ./ 2
    F = eigen!(Hermitian(w.tmp))
    E, U = F.values, F.vectors
    dE = zeros(3, nw)
    if deriv
        for c in 1:3
            mul!(w.tmp, U', dH[c])
            mul!(w.dHh[c], w.tmp, U)
            for n in 1:nw
                dE[c, n] = real(w.dHh[c][n, n])
            end
        end
    end
    return E, dE, U
end

"""
    read_geninterp_kpt(path) -> (comment, idx, kpts)

Read a `seedname_geninterp.kpt` file: comment line, coordinate flag (`crystal`/`frac`), count,
then `index kx ky kz` per line.
"""
function read_geninterp_kpt(path::AbstractString)
    lines = readlines(path)
    comment = strip(lines[1])
    flag = lowercase(strip(lines[2]))
    startswith(flag, "crystal") || startswith(flag, "frac") ||
        error("geninterp kpt: unsupported coordinate flag `$flag` (crystal/frac only)")
    n = parse(Int, strip(lines[3]))
    idx = Vector{Int}(undef, n)
    kpts = Vector{SVector{3,Float64}}(undef, n)
    for i in 1:n
        t = split(lines[3+i])
        idx[i] = parse(Int, t[1])
        kpts[i] = SVector{3,Float64}(parse_f64.(t[2:4])...)
    end
    return String(comment), idx, kpts
end

"""
    geninterp(bm, seedname; alsofirstder=true) -> path

Run generalised interpolation: read `seedname_geninterp.kpt`, interpolate E_n(k) (and dE/dk
when `alsofirstder`), write `seedname_geninterp.dat` in the postw90 format.
"""
function geninterp(bm::BerryModel, seedname::AbstractString; alsofirstder::Bool=true)
    comment, idx, kpts = read_geninterp_kpt(seedname * "_geninterp.kpt")
    out = seedname * "_geninterp.dat"
    open(out, "w") do io
        println(io, "# Written by WannierFunctions.jl")
        println(io, "# ", comment)
        columns = ["k index", "kx (1/Ang)", "ky (1/Ang)", "kz (1/Ang)", "E (eV)"]
        alsofirstder && append!(columns, "dE/d" .* ["kx", "ky", "kz"] .* " (eV Ang)")
        println(io, "# ", join(columns, " | "))
        g(x) = fortran_g(x, 18, 10)
        w = BerryKWork(num_wann(bm))
        for (i, kf) in enumerate(kpts)
            E, dE, _ = eig_deleig_vec!(w, bm, kf; deriv=alsofirstder)
            kcart = bm.lattice.B * kf
            for n in 1:length(E)
                print(io, lpad(idx[i], 10), g(kcart[1]), g(kcart[2]), g(kcart[3]), g(E[n]))
                alsofirstder && print(io, g(dE[1, n]), g(dE[2, n]), g(dE[3, n]))
                println(io)
            end
        end
    end
    return out
end
