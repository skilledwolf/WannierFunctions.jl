# Data provenance and licensing

The input files in this directory (`gaas.*`, `diamond.*`) come from the
[Wannier90](https://github.com/wannier-developers/wannier90) test suite
(`test-suite/tests/testw90_example01` and `testw90_example05`). They are redistributed unmodified,
except `diamond.win`, which has band-path and plot keywords appended (July 2026).

Wannier90 is distributed under the GNU Lesser General Public License, version 2.1 or later (the GNU
General Public License, version 2 or later, up to release 3.1). These data files stay under that
licence. They are inputs for WannierFunctions.jl, not part of its MIT-licensed source code, and can be
deleted: the examples and tests that use them are then skipped or fail to find their input.
