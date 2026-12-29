# Data provenance and licensing

- Copied from the [Wannier90](https://github.com/wannier-developers/wannier90) test suite:
  `postw90/copper_dos/*` (`testpostw90_example04_dos`), `postw90/fe_ahc_scan/*`
  (`testpostw90_fe_ahc_adaptandfermi`), `postw90/fe_kubo/Fe.win` and `Fe-jdos.dat`
  (`testpostw90_fe_kubo_*`), `postw90/si_geninterp/silicon.win` and `silicon_geninterp.kpt`
  (`testpostw90_si_geninterp`).
- Modified copy: `te_tran/Te.win` (`testpostw90_te_gyrotropic`, with the gyrotropic keywords replaced
  by transport keywords, July 2026).
- Output of locally built Wannier90 programs: `postw90/fe_kubo/Fe-kubo_*.dat`,
  `postw90/si_geninterp/silicon_geninterp_oracle.dat`, `te_tran/Te_*.dat`.

Wannier90 is distributed under the GNU Lesser General Public License, version 2.1 or later (the GNU
General Public License, version 2 or later, up to release 3.1). The copied files stay under that
licence. They are test inputs and reference numbers, not part of the MIT-licensed source code.
