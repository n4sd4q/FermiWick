# Guides

> These pages are easier to read on the [website](https://n4sd4q.github.io/FermiWick/guides/), with a search, the manual and the list of the functions.

Practical guides, one task each, and a FAQ for FermiWick, a Mathematica package for calculations with fermion operators: normal order, expectation values by
Wick's theorem, mean field, strong-coupling expansions, Lindblad equations, exact diagonalisation of small clusters. To start, open the
[guided tour](https://n4sd4q.github.io/FermiWick/FermiWick/Examples.nb), a notebook to run cell by cell; the
[manual](https://n4sd4q.github.io/FermiWick/manual/) has every function, with its options and an example.

## Pages

- Start
  - [Installation](Installation.md): installing, loading, updating, and what to do when loading fails
  - [Writing operators](Writing-Operators.md): ladder operators, sums, local operators, spins, "+ h.c.", any labels
  - [FAQ](FAQ.md): short answers to the usual questions
- Recipes
  - [Declaring a state](Declaring-a-State.md): Gaussian states by their symmetries or by rules, and what they contract
  - [Mean field](Mean-Field.md): the Hartree–Fock–Bogoliubov Hamiltonian of an operator, its fields, a self-consistent loop
  - [Superconductors](Superconductors.md): Bogoliubov–de Gennes matrices, Majorana modes, the self-consistent state, a junction through a dot
  - [Effective Hamiltonians](Effective-Hamiltonians.md): from Hubbard to Heisenberg at any order in the hopping, ring exchange, fluxes
  - [Exact diagonalisation](Exact-Diagonalisation.md): matrices on Fock spaces and sectors, momentum, spectra, correlations, Green's
    functions, the spectral function and the dynamical structure factor, clusters of up to sixteen sites, spin models
  - [Thermodynamics and response](Thermodynamics-and-Response.md): specific heat, entropy, compressibility, susceptibilities, Drude weight, optical and Hall conductivity, the self-energy of a cluster
  - [Open systems](Open-Systems.md): equations of motion with the Lindblad equation, steady states, currents
  - [Gutzwiller projectors](Gutzwiller-Projectors.md): projected operators and the Gutzwiller approximation
  - [LaTeX output](LaTeX-Output.md): formulas for a paper, and Wick's theorem written out
  - [Working in scripts](Working-in-Scripts.md): running the package without a notebook
- Reference
  - [Conventions](Conventions.md): operators, contractions and signs, in one place

The code on these pages is run, and gives what is shown after it: a formula as the package writes it in LaTeX
(`ToTeX`), or a number as a terminal prints it.
