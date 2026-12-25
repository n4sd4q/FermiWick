# Ideas and things to do

A working list, roughly by value; strike or remove an item when it is done (the CHANGELOG records what was done).

## Showcase and documents

- **Mean field against exact**, one page: the Hartree–Fock and the BCS mean field of a small cluster, solved
  self-consistently, compared with exact diagonalisation of the same cluster (energy, double occupancy, spin
  correlations): what the package is for, in one figure.
- A short **"recipes" page among the guides**: the ten most common tasks as copyable blocks (a Hamiltonian, its spectrum, a
  thermal average, a Green's function, a mean-field Hamiltonian, LaTeX of a result).

## Features

- **`LehmannCorrelation` at a finite temperature** and with symbols, with the same options as `LehmannGreen`; today it is for the ground state
  (`LehmannResponse` has the temperature).
- **Sectors above `$FockDenseLimit`**: the ground state is taken as non-degenerate (the recursion finds one vector); a second run, orthogonal to the first, would tell.
- **Inversion with conjugation** (`P K`) for a momentum with complex phases: real vectors in the large sectors, half the memory.
- **A Hamiltonian in many blocks of the same size** at a temperature: the levels of the blocks related by a symmetry, computed once.
- The Matsubara Green's function on a list of frequencies, ready to plot (as `SpectralFunction` on the real axis).
- **`SchriefferWolff` for spin–orbital models**: a large part that is not diagonal in the occupations (Hund's coupling), and sites
  with several orbitals.
- **Lattices**: a small builder for chains, ladders and square or triangular clusters with periodic boundaries and
  fluxes (the hopping lists that the documents write by hand), and Fourier modes c_k for rings.
- More symmetries of `GaussianState`: translation (amplitudes that depend on the distance only) and inversion.

## Performance

- `FockMatrix` of a power of a local operator is much slower than of its expanded form: on a ring of eight sites
  `2 Sum[(nTotOp[i] - 1)^2, {i, 8}]` takes 0.25 s against 0.045 s for `4 Sum[DOp[i], {i, 8}]` (the same operator up to a
  constant and a number term). Reduce local polynomials site by site (`NormalOrder` of the local factor, or a cache of
  the local matrices) before building the matrix.
- `LehmannGreen` with symbols at a finite temperature returns residues that need a `FullSimplify` of tens of seconds to be
  read; group the residues by symmetry (spin, the orbitals of a point group) and simplify each level once.
- Benchmark script, as in FunctionalDiagrams (`Development/benchmark.wl`): the timings of twenty representative
  calculations, each result compared with a reference, so that a faster kernel is checked to give the same results.

## Repository

- Continuous integration: run `Tests/RunTests.wls` on GitHub with the Wolfram Engine (the free engine needs an
  activation key as a secret); today the tests run only locally.
- Publish the paclet on the Wolfram Paclet Repository, so that `PacletInstall["FermiWick"]` works without the URL.
- A DOI for each release (Zenodo's GitHub integration), quoted in `CITATION.cff`.
- `CONTRIBUTING.md` and issue templates (a bug report asks for `$FermiWickVersion`, `$Version` and a minimal input).

## Rough edges seen while writing the documents

- `FullSimplify` does not always give the same form in two sessions (its caches depend on what was computed before): an
  output shown in the showcase and in the video, which run different sessions, must use `Simplify`, `Factor` or
  `Together`.
- `LehmannGreen` at zero temperature with symbols fails when the ground state depends on their values; the message says
  so, but the assumptions needed (here |μ| below the gap) are not obvious: say in the message which levels compete.
