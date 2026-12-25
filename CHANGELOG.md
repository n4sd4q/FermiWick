# Changelog

## 0.9.0 (2026-12-25)

- New: `Thermodynamics[H, space, T, μ]`, from the levels of a cluster and their fluctuations: grand potential, number of particles, energy, entropy, heat capacity, compressibility and spin susceptibility, with numbers, lists of
  temperatures or symbols. `ThermalExpectation[operators, H, space, T, μ]`, the average of any operators.
- New: `StructureFactor[O, state, sector, q]`, the static structure factor in any channel (spin, charge, pairs, any operator of a site), in a vector, at a temperature or in a Gaussian state.
- New: `LehmannResponse[H, space, {A, ...}]`, the linear response of any operators at any temperature, or in the ground state of a sector: density, spin, current. The static response contains the Curie term.
- New: `CurrentOperator[H, x]`, the derivative of a Hamiltonian with respect to a vector potential, and `Conductivity[H, space, x]`: the Drude weight, the optical conductivity, the Hall conductivity in units of $e^2/h$.
- New: `LehmannSelfEnergy[g, H0, z]`, the self-energy of a cluster, whose poles are the zeros of the Green's function.
- Corrected, results that were wrong without a message: a term of the Hamiltonian that led out of the sector (a transverse field in a sector with fixed `"Sz"`, a pairing) was dropped, and is now refused, as is a Hamiltonian that is not Hermitian;
  `GreenMatrix` with a list of frequencies as long as the list of modes; energies in very large or very small units, since the tolerance is now relative to the coefficients of the Hamiltonian. `HermitianOperatorQ` works with decimal coefficients.
- `SelfConsistentState` is ten to fifty times faster for interactions of two electrons, with the same results.
- `LehmannGreen` at a temperature is about three times faster on clusters of five or six sites, `PartitionFunction` and `GrandPotential` twice, with the same results.
- The showcase begins with eight problems, from the Hamiltonian to a result of the literature, with their figures; a guide on [thermodynamics and response](https://n4sd4q.github.io/FermiWick/guides/thermodynamics-and-response.html).

## 0.8.1 (2026-12-25)

- Fixed: `ToTeX` and `WickTeX` write the operators of a site that is an expression, such as the orbital `a` of the atom `i` in `c[d[i, a], s]`, or a list of coordinates: $c_{ia\uparrow}$,
  $\mathbf S_{ia}\cdot\mathbf S_{ib}$, $\chi_{ia,jb}$. They left them as they are in the code.

## 0.8.0 (2026-12-25)

- New: `"Symmetries" -> {T -> λ, ...}` in `FockSector`, the states with a given momentum or parity: `T` is a permutation of the sites (a function, a list or rules) and `λ` its eigenvalue. The matrices, the
  Green's functions, the expectation values and the entanglement work in the smaller sector, also with symbols.
- New: `LowestStates[H, sector, k]`. When `H` conserves the number of electrons of each spin the ground state is found without the matrix of `H`, and so is the Green's function of
  `LehmannGreen[H, sector, modes]`: with the symmetries of the lattice they reach the 4×4 Hubbard model at half filling. A state too large to be listed is a `FockState`.
- New: `LehmannCorrelation[H, sector, {A, ...}]`, the dynamical correlation functions of any operators in the ground state: the dynamical structure factor, the response of the charge, of the pairs, of a current.
- `LehmannGreen` on a sector keeps the last ground state, so that a loop over the momenta finds it once.

## 0.7.1 (2026-12-24)

- Fixed: `ToString` of a product of operators, and with it every message that contains one, wrote tens of thousands of characters, after a message on the recursion depth. In a script such a message now takes a line.
- A call that matches no form of a function says where the forms are given (`?name`). The usage message, the guide and the manual say that `GutzwillerVEV` is of first order in the contractions between
  different sites, so that it gives zero for the exchange: `WickVEV` has it.
- Documents: in the guides, two sites with different energies in `SchriefferWolff`, the ferromagnetism of three electrons on a plaquette, the hydrogen molecule from its integrals, an interacting Kitaev
  chain. The README and the website say more exactly what the Green's functions are (one particle, conserved number, finite temperature on small clusters).

## 0.7.0 (2026-12-24)

- New: `SchriefferWolff[H, U, n]`, the effective Hamiltonian at large $U$ with one electron per site, to any order $n$ in the other terms of $H$, in
  exact arithmetic: the exchange, the ring exchange and the further couplings of the Hubbard model, written with `SdotS` (and `SdotScrossS`, when a flux
  breaks time reversal). `{n}` gives the term of order $n$ alone. `SchriefferWolff[{H0, V}, P, n]` is the general form, with a projector on the states at low
  energy, or a `FockSector` that contains them: the Kondo model from that of Anderson, the *t*–*J* model with its three-site term, orbitals with spin–orbit
  coupling, SU($N$) flavours, spinless modes, perturbations that do not conserve the number of electrons.
- New: `EquationsOfMotion` and `LindbladVEV`, the equations of motion of the averages with the Lindblad equation, and their steady state, with symbols.
- New: `BdGMatrix`, the Bogoliubov–de Gennes matrix of a quadratic Hamiltonian; `GaussianState[h]`, its ground state or thermal state; `SelfConsistentState`, the
  self-consistent mean field of an interaction.
- New: `ToPauliStrings` and `FromPauliStrings`, the Jordan–Wigner transformation; `ReducedDensityMatrix` and `EntanglementEntropy`.
- `LehmannGreen[H, sector, modes]`: the Green's function in the ground state of a sector by the Lanczos recursion, on much larger clusters than those whose Fock
  space can be diagonalised. A mode may be a linear combination of the operators `c`: an orbital, a mode with given momentum. New: `SpectralFunction[g, ω, η]`.
- `LowestStates[H, 1]` finds the ground state of large sectors by the Lanczos recursion; `FockMatrix` sums the matrix elements in batches, with much less memory.
- The modules of the matrices and of the Gutzwiller projectors load by themselves, when one of their functions is first used: ``Needs["FermiWick`"]`` is enough.
- `DefineOperator` without a display gives the operator its name with the sites as indices (it was left unevaluated, and the operator was taken for a number); operators are
  recognised also when the coefficients are approximate numbers.
- `N` acts on the coefficients of an expression and leaves the labels of its operators as they are. A product `**` of numbers is their ordinary product.
- Documents: the README and the website have new examples (the Kitaev exchange, the sign of a Josephson coupling, Majorana modes, the resistance of a chain); new guides on effective
  Hamiltonians, superconductors and open systems; in the documents the chemical potential is a variable everywhere, as the temperature. The website has a page of the functions, with a search.

## 0.6.0 (2026-11-12)

- `LehmannGreen` at a finite temperature and with symbols: `"Temperature" -> T` (a number or a symbol) weighs every state
  of the Fock space with $e^{-(E-\mu N)/T}/Z$, and a Hamiltonian with symbols is diagonalised exactly, sector by sector
  (small clusters), so that the Green's function comes out in closed form; at $T=0$ with symbols the ground level is the
  lowest for every value allowed by `"Assumptions"`. The Hamiltonian can be an expression of FermiWick (no `FockMatrix`
  needed); `"ChemicalPotential" -> μ` uses $H-\mu N$; the result has the keys `"Temperature"` and, at $T>0$,
  `"GrandPotential"`. With numbers at $T=0$ nothing changes.
- New: `PartitionFunction[H, space, T, μ]`, the grand-canonical $Z=\mathrm{Tr}\,e^{-(H-\mu N)/T}$ over the whole Fock space
  (exact with symbols: differentiate $-T\log Z$ for the entropy, the particle number, the compressibility, the specific
  heat), and `GrandPotential[H, space, T, μ]`, $-T\log Z$ without overflow at low temperature; `"N"` restricts the
  particle numbers (one number: the canonical ensemble).
- Documents: the Hubbard dimer is written everywhere with the interaction in the form symmetric about half filling,
  $\frac U2\sum_i(n_i-1)^2$ (`U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}]`), so that half filling is $\mu=0$; its thermodynamics
  comes from `PartitionFunction` (the particle number, the compressibility, the free energy, the entropy) and its
  Green's function from `LehmannGreen`, at zero temperature in closed form and at a temperature with the four poles
  that the excited states add, in the showcase, the wiki, the manual, the guided tour and the video.
- Video: the card on finite temperature shows the free energy from `PartitionFunction`, the Green's function from
  `LehmannGreen` and the poles that a temperature adds; the labels are those of a notebook: the In[n] of a cell whose
  first line goes on after a binary operator is counted once, and an output wrapped in a form is labelled
  `Out[n]//MatrixForm=`, on a line of its own.
- Wiki: the workflow that publishes `wiki/` compares the pages by content; a page changed without changing its size
  (the version in the installation line and in the footer) was skipped, and the wiki still showed 0.3.0.

## 0.5.0 (2026-11-11)

- Gaussian states written by spin components, one amplitude for each contraction: $\langle c^\dagger_{i\sigma}c_{j\sigma'}\rangle$ =
  `χ[i, j, s, t]` and $\langle c_{i\sigma}c_{j\sigma'}\rangle$ = `Δ[i, j, s, t]` in the general state; `χ[i, j, s]`, and `Δ[i, j, s, t]`
  with `s ≠ t`, when $S^z$ is conserved; `χ[i, j]` and `Δ[i, j]` with SU(2): every symmetry removes indices, and the table of
  the general state reads at sight. The spin channels `χ[i, j, a]`, `Δ[i, j, a]` are gone (the magnetization is half the
  difference of the densities, the singlet and the triplet are combinations of the components). The results of states
  with less than SU(2) symmetry are written differently; `SpinSingletState` and every state invariant under spin rotations
  give the same expressions as before. `"Filling" -> ν` alone now sets $\langle n_{i\sigma}\rangle=\nu$ with no magnetization
  (before, with `"SpinRotationZ"`, $\chi^z_{ii}$ stayed free); `"Magnetization"` adds it.
- `GeneralState` (ρ, κ) is gone: `GaussianState[]` is the general state, also for modes with more labels, whose
  amplitudes group the labels by type with the spins last (`χ[i, j, o, o', s, t]`), and for spinless modes (`χ[i, j]`).
- Documents: the Gaussian states introduced from the general one, every contraction and nothing fixed, and its
  symmetries one at a time (the charge, $S^z$, spin rotations, time reversal), each removing contractions, in the wiki, the
  showcase, the manual and the guided tour; `SpinSingletState` presented as the shortcut for the state invariant under spin
  rotations at half filling, where that symmetry is explained; the on-site options after.
- Website: the link of the icon carries a hash of the file, so that browsers, which keep a favicon for long, fetch
  it again when the logo changes.

## 0.4.0 (2026-11-11)

- The adjoint of an operator defined with `DefineOperator` stays compact: `Dagger` gives the operator itself when it is
  Hermitian, the operator with the sites permuted when that is its adjoint (a hopping), otherwise
  `AdjointOperator[head][sites]`, registered automatically, displayed with a dagger, recognized by `ToSpinChargeBasis` and
  written by `ToTeX`. Operators of the user are written by `ToTeX` with their display.
- Fixed: `?GaussianState` (and `?` of other functions) in a notebook printed messages, because the display rules of
  $|x|^2$ and of a state evaluated the held code of the definitions; they now apply only to evaluated expressions.
- The logo of the banner shown at load draws both contractions, as the full logo does (the outer one in white from the
  creator on the right to the annihilator on the left, the inner one in the tint the other way), with the heavier lines of
  the small badge.
- Documents: exact diagonalisation done analytically in the showcase, the wiki and the video: the Hubbard dimer's
  eigenstates as kets, its free energy and entropy at finite temperature, and its Green's function as a Lehmann sum.
- Documents: a demo video (`Media/demo.mp4`, 1920×1080 at 60 fps, made by `Development/make_demo_video.py` from the first
  example of the README), its looping preview at the top of the README and the video under the hero of the website.
- In a notebook, the conjugate of an amplitude or of a symbol is shown as $x^\ast$ and the product $x^\ast x$ as
  $|x|^2$, as `ToTeX` writes them; only the display changes (copied, the output is the same expression).
- Documents: the bar of the website has a button, All packages, with the mark of the hub
  (https://n4sd4q.github.io/), beside GitHub.
- Documents: the README links the showcase and the manual on GitHub Pages, so that they open as PDFs in the browser,
  not on GitHub's page of the file (as the website did already, and now the hub too).
- Logo: the small badge (16 to 32 px: the icon of the website and of the hub) draws both contractions, as the full one,
  with heavier lines.
- Documents: the README and the website say what the package does in six lines, from the simplest to the heaviest, and
  build a first example up from the ladder operators to the Hubbard dimer solved exactly, the state you assume and the
  mean field. The guided tour goes the same way, one piece at a time, and ends with Wick's theorem checked against the
  exact ground state of free fermions. A wiki (`wiki/`, published by `.github/workflows/wiki.yml`): installation, writing
  operators, declaring a state, mean field with a self-consistent loop, exact diagonalisation, Gutzwiller projectors,
  LaTeX, scripts, conventions and a FAQ, every block checked by `Development/check_wiki.wl` (run by `check_docs.sh`).
- Documents: the picture of Wick's theorem follows the theme of the page (transparent, the ink in the colour of the
  text: `Development/make_readme_picture.py`); the wiki's page on Gutzwiller projectors shows projectors of your own and
  why the sandwiches are cheap.

## 0.3.0 (2026-11-10)

- The banner and the update check, as in FunctionalDiagrams: loaded in a notebook, the package prints a banner (version,
  license, how to cite it, links) and, at most once a day, in the background, asks GitHub for the latest release; if it is
  newer, the banner shows the line that installs it. `$FermiWickUpdateCheck = False` before `Needs` turns the check off,
  `FermiWickUpdateCheck[]` checks by hand; scripts print nothing and never check (`SECURITY.md`). Tested without the
  network on a saved answer of GitHub (`Tests/LatestRelease.json`).
- Installation in one line, from the GitHub release:
  `PacletInstall["https://github.com/n4sd4q/FermiWick/releases/download/v0.3.0/FermiWick-0.3.0.paclet"]`.
- Documents: a website, https://n4sd4q.github.io/FermiWick/ (`index.html`, written by `Development/make_site.py` from the
  README); the showcase and the manual in the common style of the author's packages (`Development/n4sd4q.sty`: the title
  band in the gradient of the package); a new logo in the common language (the same contractions on a badge, in the
  colours of the package), with a white and a small version.
- The first example of the README (and of the website) is one session: operators, contractions, the mean field of the
  Hubbard interaction, the exact spectrum of the Hubbard dimer, Wick's theorem written out.

## 0.2.0 (2026-11-10)

- ``FermiWick`Fock` ``: the operators of FermiWick as matrices, and exact diagonalisation.
  `FockSpace` (modes `c[i, s]`, `c[i, o, s]` with `"Orbitals"`, spinless `c[i]` with `"Spins" -> None`), `FockSector` (fixed
  `"N"`, `"Sz"`, `"Counts"`), `ModeIndex`; `FockMatrix[expr, target]` reads any expression of the package, products in the
  order written, symbolic coefficients, with no normal ordering; `FockExpectation`, `OccupationBasis`, `BasisState`,
  `StateToKet`; `LowestStates` (dense or Arnoldi, complete degenerate multiplets), `LehmannGreen`, `GreenMatrix`;
  `SpinSquared`, `ParticleHoleOperator`, `TimeReversal`, `SectorBlock`; `ClearFockCache`, `$FockFullLimit`,
  `$FockDenseLimit`.
- Operators are built directly in a sector, which is indexed through the combinatorial number system, read 12 bits at a
  time from tables; diagonal strings need no look-up of their images. A Hubbard ring of twelve sites at half filling (a
  sector of 853 776 states) is written as a matrix in 3.8 s.
- Fixed: a product with a vanishing local factor (`c[2, "↑"] ** c[2, "↑"]` inside it) gave `2*0**0` instead of `0` in
  `ToSpinChargeBasis` when its coefficient was not 1 (found by comparing the matrices of expressions with those of their
  spin–charge forms).
- Tests: `Tests/Fock.wlt` (30 tests, 85 in all): the Jordan–Wigner matrices; the matrix of an expression equals that of its
  normal order and of its spin–charge form; Wick's theorem exact in a free ground state; sectors; the
  Hubbard dimer, a magnetic plaquette, Hubbard rings with Arnoldi. The exact checks of `WickVEV` and `MeanField` use
  `FockMatrix` instead of matrices written by hand.
- Documents: a section on matrices and exact diagonalisation in the showcase and in the manual, part 7 of the guided tour,
  the README.

## 0.1.0 (2026-11-09)

First version.

- Modes with any labels, `c[l1, l2, ...]`, declared with `DeclareModeLabels` (site, spin, generic labels); the general
  state `GeneralState` for any labels.
- Gaussian states (`GaussianState`) declared by their symmetries or by rules.
- Guided tour `Examples.wl` (`FermiWick/Examples.nb` in the paclet); `Development/check_docs.sh` checks the documents.
- License: GNU GPL v3 or later, with the additional terms of `NOTICE`.

- Ladder operators with symbolic sites and spins; normal ordering done site by site, with compact local operators
  (`nOp`, `nTotOp`, `SzOp`, `SpOp`, `SmOp`, `DOp`, `B`, `Bdag`, projectors); spin–charge basis with recognition of
  `SdotS`, `SdotScrossS` and of operators defined with `DefineOperator`; `OperatorCoefficients`.
- Gaussian states as objects, declared by their symmetries (`GaussianState[{"SpinRotation", "SpinRotationZ", "Charge",
  "TimeReversal"}]`, written in spin channels χ, χ^a, Δ, Δ^a, always Hermitian) or by rules; `ContractionTable`;
  `SpinSingletState`, `GeneralState`, `StateSelect`.
- `Dagger`, `PlusHC`, `HermitianOperatorQ`.
- The recognition of operators keeps the fermion sign when the sites are out of order.
- `WickVEV` (normal and anomalous contractions, `"MaxOrder"`), `MeanField` of any order.
- ``FermiWick`Gutzwiller` ``: `GutzwillerProjector`, `LocalSandwich`, `GutzwillerVEV`.
- `DefinePeierlsHopping`, `DefineFlux`.
- LaTeX: `ToTeX`, `WickPairings`, `WickTeX` (Wick's theorem written out, contractions drawn with simpler-wick).
- `SpinUp`, `SpinDown`, `$Spins`; `OperatorCoefficients[expr, monomial]`.
- Showcase, manual, guided tour (`Examples.nb`), 39 tests.
