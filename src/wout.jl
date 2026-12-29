# Human-readable `.wout` log: cell and k-mesh, b-vectors and weights, the disentanglement history,
# and the final Wannier centres, spreads and Ω_I/Ω_D/Ω_OD decomposition. The final-state block has
# the labels and number formats of a `wannier90.x` log, so that scripts which read it keep working.

using Printf

"Table of the finite-difference b-vectors of the first k-point and their weights."
function _wout_shells(io, model::Model)
    bv = model.bvectors
    println(io, " Finite-difference neighbours b of each k-point (sum_b w_b b_i b_j = delta_ij)")
    @printf(io, "   %d vectors in %d shells\n", bv.nntot, length(bv.shells))
    @printf(io, "   %5s %12s %12s %12s %14s\n", "b", "b_x (1/Ang)", "b_y (1/Ang)", "b_z (1/Ang)",
            "w_b (Ang^2)")
    for b in 1:bv.nntot
        @printf(io, "   %5d %12.6f %12.6f %12.6f %14.6f\n", b, bv.bvec[:, b, 1]..., bv.wb[b, 1])
    end
    println(io)
end

"Write a Wannier-centres-and-spreads block (used for both Initial and Final State)."
function _wout_centres(io, sr::SpreadResult)
    nw = length(sr.spreads)
    sx = sy = sz = 0.0
    for n in 1:nw
        x, y, z = sr.centres[1, n], sr.centres[2, n], sr.centres[3, n]
        @printf(io, "  WF centre and spread %4d  ( %10.6f, %10.6f, %10.6f )  %15.8f\n",
                n, x, y, z, sr.spreads[n])
        sx += x; sy += y; sz += z
    end
    @printf(io, "  Sum of centres and spreads ( %10.6f, %10.6f, %10.6f )  %15.8f\n",
            sx, sy, sz, sr.Ω)
    println(io)
end

"""
    write_wout(path, model, win, result; dis=nothing)

Write the `.wout` log. `result::WannierResult` supplies the final spread; `dis::DisentangleResult`
(optional) adds the disentanglement Ω_I convergence table.
"""
function write_wout(path::AbstractString, model::Model, win::WinInput, result::WannierResult;
                    dis=nothing)
    open(path, "w") do io
        println(io, " +---------------------------------------------------------------------------+")
        println(io, " |                            WannierFunctions.jl                            |")
        println(io, " |               Maximally localised Wannier functions in Julia              |")
        println(io, " |        Independent project; not affiliated with wannier-developers.       |")
        println(io, " +---------------------------------------------------------------------------+")
        println(io)
        @printf(io, "  Number of Wannier Functions               :  %6d\n", model.num_wann)
        @printf(io, "  Number of input Bloch states              :  %6d\n", model.num_bands)
        @printf(io, "  Number of k-points                        :  %6d\n", nkpt(model.kgrid))
        @printf(io, "  Grid size                                 =  %2d x %2d x %2d\n",
                model.kgrid.mp_grid...)
        @printf(io, "  Unit cell volume                          :  %14.6f  Ang^3\n",
                cell_volume(model.lattice))
        println(io)
        println(io, "                             Lattice Vectors (Ang)")
        for i in 1:3
            @printf(io, "                 a_%d  %11.6f %11.6f %11.6f\n",
                    i, model.lattice.A[1, i], model.lattice.A[2, i], model.lattice.A[3, i])
        end
        println(io)
        _wout_shells(io, model)

        if result.disentangled && dis !== nothing
            println(io, " Disentanglement: Omega_I (Ang^2) with the subspaces of the previous and of this iteration")
            @printf(io, "   %6s %16s %16s %14s\n", "iter", "previous", "this", "rel. change")
            for (iter, before, after, change) in dis.omega_I_trace
                @printf(io, "   %6d %16.8f %16.8f %14.3E  <-- DIS\n", iter, before, after, change)
            end
            println(io)
            @printf(io, "  Final Omega_I (disentanglement) = %15.9f Ang^2\n", dis.omega_I)
            println(io)
        end

        # Final localised state.
        println(io, " Final State")
        _wout_centres(io, result.spread)
        s = result.spread
        @printf(io, "         Spreads (Ang^2)       Omega I      = %15.9f\n", s.ΩI)
        @printf(io, "        ================       Omega D      = %15.9f\n", s.ΩD)
        @printf(io, "                               Omega OD     = %15.9f\n", s.ΩOD)
        @printf(io, "    Final Spread (Ang^2)       Omega Total  = %15.9f\n", s.Ω)
        println(io, " ------------------------------------------------------------------------------")
        println(io)
        println(io, " All done: WannierFunctions.jl exiting cleanly.")
    end
    return path
end
