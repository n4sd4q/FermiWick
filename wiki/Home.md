# FermiWick

Practical guides and a FAQ for FermiWick, a Mathematica package for calculations with fermion operators: normal order, expectation values by
Wick's theorem, mean field, strong-coupling expansions, Lindblad equations, exact diagonalisation of small clusters. To start, open the
[guided tour](https://n4sd4q.github.io/FermiWick/FermiWick/Examples.nb), a notebook to run cell by cell. The [website](https://n4sd4q.github.io/FermiWick/)
shows the package on one page, and the [manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) describes every function.

## Pages

- Start
  - [Installation](Installation): installing, loading, updating, and what to do when loading fails
  - [Writing operators](Writing-Operators): ladder operators, sums, local operators, spins, "+ h.c.", any labels
  - [FAQ](FAQ): short answers to the usual questions
- Recipes
  - [Declaring a state](Declaring-a-State): Gaussian states by their symmetries or by rules, and what they contract
  - [Mean field](Mean-Field): the Hartree–Fock–Bogoliubov Hamiltonian of an operator, its fields, a self-consistent loop
  - [Superconductors](Superconductors): Bogoliubov–de Gennes matrices, Majorana modes, the self-consistent state, a junction through a dot
  - [Open systems](Open-Systems): equations of motion with the Lindblad equation, steady states, currents
  - [Exact diagonalisation](Exact-Diagonalisation): matrices on Fock spaces and sectors, momentum, spectra, correlations, Green's
    functions, the spectral function and the dynamical structure factor, clusters of up to sixteen sites, spin models
  - [Effective Hamiltonians](Effective-Hamiltonians): from Hubbard to Heisenberg at any order in the hopping, ring exchange, fluxes
  - [Gutzwiller projectors](Gutzwiller-Projectors): projected operators and the Gutzwiller approximation
  - [LaTeX output](LaTeX-Output): formulas for a paper, and Wick's theorem written out
  - [Working in scripts](Working-in-Scripts): running the package without a notebook
- Reference
  - [Conventions](Conventions): operators, contractions and signs, in one place

The code on these pages is run, and gives what is shown after it: a formula as the package writes it in LaTeX
(`ToTeX`), or a number as a terminal prints it.
