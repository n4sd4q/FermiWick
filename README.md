<p align="center">
  <img src="Logo/FermiWick_logo.svg" width="120" alt="FermiWick logo: two Wick contractions of c c-dagger c c-dagger, drawn as brackets with arrows from the creator (open circle) to the annihilator (filled circle)">
</p>

<h1 align="center">FermiWick</h1>

<p align="center">
  <b>Wick's theorem, mean field, effective Hamiltonians and exact diagonalisation for fermions</b><br>
  a Mathematica package for ladder operators, as symbols and as matrices
</p>

<p align="center">
  <a href="https://github.com/n4sd4q/FermiWick/releases/latest"><img src="https://img.shields.io/github/v/release/n4sd4q/FermiWick?label=release&color=8A2880" alt="latest release"></a>
  <img src="https://img.shields.io/badge/Mathematica-13.0%2B-8A2880" alt="Mathematica 13.0 or later">
  <a href="Tests/RunTests.txt"><img src="https://img.shields.io/badge/tests-187%20passed-2E7D32" alt="187 tests passed"></a>
  <a href="https://github.com/n4sd4q/FermiWick/actions/workflows/consistency.yml"><img src="https://github.com/n4sd4q/FermiWick/actions/workflows/consistency.yml/badge.svg" alt="consistency check"></a>
  <img src="https://img.shields.io/badge/license-GPL--3.0--or--later-8A2880" alt="GNU GPL v3 or later">
</p>

<p align="center">
  <a href="#installation"><b>Installation</b></a>&nbsp;·
  <a href="https://n4sd4q.github.io/FermiWick/"><b>Website</b></a>&nbsp;·
  <a href="https://n4sd4q.github.io/FermiWick/guides/"><b>Guides</b></a>&nbsp;·
  <a href="https://n4sd4q.github.io/FermiWick/manual/"><b>Manual</b></a>&nbsp;·
  <a href="https://n4sd4q.github.io/FermiWick/guides/functions.html"><b>Functions</b></a>&nbsp;·
  <a href="https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf"><b>Showcase</b></a>&nbsp;·
  <a href="Examples.wl"><b>Guided&nbsp;tour</b></a>
</p>

FermiWick is a Mathematica package for models of interacting fermions, in second quantisation. A Hamiltonian, or any product of operators, is typed with its
ladder, spin and density operators; sites, orbitals and spins can be symbols. Products are brought to normal order, those on one site are reduced in the algebra of its local
Hilbert space (empty, ↑, ↓, doubly occupied), and the result is written with spins and densities. Averages in a Gaussian state follow from Wick's theorem, with normal and anomalous
contractions, for a state declared by its symmetries.

From a Hamiltonian the package derives the Hartree–Fock–Bogoliubov mean field, with its self-consistent solution, and the effective Hamiltonian on a low-energy subspace, such as that
of singly occupied sites, by the Schrieffer–Wolff transformation. The order of the expansion is an argument: superexchange, three-site hopping and Kondo coupling come at second order,
ring exchange at fourth. The same expression is also a sparse matrix on the Fock space of a cluster, or on a symmetry sector (particle number, $S^z$, eigenvalues of translations and
reflections), for its spectrum, its thermodynamics, its Green's functions in the Lehmann representation and its dynamical correlation functions. The coefficients can be symbols;
they must be numbers for a self-consistent mean field and for clusters diagonalised numerically.

## Installation

Mathematica 13.0 or later is needed, and nothing else. Install the paclet of the latest [release](https://github.com/n4sd4q/FermiWick/releases) once:

```mathematica
PacletInstall["https://github.com/n4sd4q/FermiWick/releases/download/v0.9.0/FermiWick-0.9.0.paclet"]
```

and load it in every session:

```mathematica
Needs["FermiWick`"]
```

The guided tour, a notebook to run cell by cell, comes with the paclet:

```mathematica
NotebookOpen[PacletObject["FermiWick"]["AssetLocation", "Examples"]]
```

In a notebook the package looks for a newer release on GitHub once a day; `$FermiWickUpdateCheck = False` before `Needs` turns this off
([`SECURITY.md`](SECURITY.md) says more). Other ways to install, and updating: the guide on [Installation](https://n4sd4q.github.io/FermiWick/guides/installation.html).

## Documentation

| Document | Contents |
|---|---|
| [Guided tour](Examples.wl) | where to start: a notebook to run cell by cell, in the paclet or [to download](https://n4sd4q.github.io/FermiWick/FermiWick/Examples.nb) |
| [Guides](https://n4sd4q.github.io/FermiWick/guides/) | one task each: writing operators, declaring a state, mean field, superconductors, effective Hamiltonians, exact diagonalisation, open systems, LaTeX; a FAQ |
| [Manual](https://n4sd4q.github.io/FermiWick/manual/) | every function, option and convention, with examples; also in one file, a [PDF](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) |
| [Functions](https://n4sd4q.github.io/FermiWick/guides/functions.html) | the list of the functions, by task, with a search |
| [Showcase](https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf) | a PDF: the package step by step, from the anticommutation relations to Hubbard clusters solved exactly |
| [Website](https://n4sd4q.github.io/FermiWick/) | the package on one page, with more examples |
| [Changelog](CHANGELOG.md) | what changed in each version |

## What it does

- **Ladder operators.** `c[i, s]` and `cDag[i, s]`, with numbers or symbols for the site and the spin; products, sums, "+ h.c.". An orbital is part of the site, `c[d[i, m], s]` for
  the orbital `m` of the atom `i`, and has then its own density and spin; or, like a momentum or a flavour, it is a label of its own, declared with `DeclareModeLabels`.
- **Normal order.** The local operators (densities, spins, double occupancy) are kept compact, and those on several sites are recognised:
  $\mathbf S_i\cdot\mathbf S_j$, the chirality, user-defined operators.
- **Wick's theorem.** Expectation values of products of any length in a Gaussian state, declared by its symmetries or by rules, with normal and anomalous
  contractions.
- **Mean field.** The quadratic operator that has the same average and the same first variation as a given one in a Gaussian state (Hartree–Fock–Bogoliubov), for products
  of any number of operators; its self-consistent state; the Bogoliubov–de Gennes matrix of a quadratic Hamiltonian; Gutzwiller projectors in the Gutzwiller approximation, to first order in
  the contractions between sites.
- **Effective Hamiltonians.** The Schrieffer–Wolff transformation on a degenerate low-energy subspace of the large part of $H$, to the order one asks for: exchange and ring exchange,
  Kondo coupling, *t*–*J* model, multi-orbital superexchange, SU(*N*) flavours. The large part must be diagonal in the occupations: Hund's exchange enters as a perturbation.
- **Exact diagonalisation.** The same expressions as sparse matrices on a Fock space, or on its states with given $N$, $S^z$, momentum or parity: spectra, correlations,
  Green's functions, structure factors and entanglement. In the largest sectors, up to the 4×4 Hubbard model at half filling, the ground state alone, found without the matrix of $H$, with its
  correlations and Green's functions.
- **Thermodynamics and response.** On small clusters, diagonalised in full, entropy, specific heat, compressibility and averages at any temperature; the linear response of density, spin, current or any other operator; Drude weight, optical and
  Hall conductivity; the self-energy.
- **Open systems and qubits.** The steady state of the Lindblad equation, with symbols; the Jordan–Wigner transformation into Pauli strings.
- **LaTeX.** Any result, and Wick's theorem written out with its contractions drawn.

**Scope.** Spin-½ fermions, with any number of orbitals, and modes with labels of any kind. There are no bosons. The clusters are small, up to sixteen sites for
the Hubbard model at half filling: for larger ones or time evolution there are [QuSpin](https://quspin.github.io/QuSpin/) (Python) and
[XDiag](https://awietek.github.io/xdiag/) (C++ and Julia). Green's functions and response functions are for a Hamiltonian that conserves the number of electrons; at a temperature they need all the levels, that is up to about seven sites.

## A first example

One session, from the ladder operators to the effective Hamiltonian and the spectrum of a model:

```mathematica
Needs["FermiWick`"]
```

**Ladder operators.** `c[i, s]` annihilates and `cDag[i, s]` creates a fermion on site `i` with spin `s`; `**` multiplies in the order written, and
`NormalOrder` brings the creators to the left:

```mathematica
NormalOrder[c[1, SpinUp] ** cDag[1, SpinUp]]
```

$$1-c^\dagger_{1\uparrow}c_{1\uparrow}$$

**Spins.** Products of ladder operators are read back as spins and densities, for any two sites. This is the exchange of two electrons:

```mathematica
ToSpinChargeBasis[1/2 Sum[cDag[i, s] ** c[i, r] ** cDag[j, r] ** c[j, s], {s, $Spins}, {r, $Spins}]]
```

$$\mathbf S_{i}\cdot\mathbf S_{j}+\frac{1}{4} n_{i}n_{j}$$

**Schrieffer–Wolff transformation.** The Hubbard dimer, with the interaction in the form symmetric about half filling, $\frac U2\sum_i(n_i-1)^2$. On the subspace with one
electron per site, at second order in the hopping, the effective Hamiltonian is a Heisenberg exchange with $J=4t^2/U$:

```mathematica
H = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
SchriefferWolff[H, U, 2]
```

$$\frac{4 t^2 \mathbf S_{1}\cdot\mathbf S_{2}}{U}-\frac{t^2}{U}$$

The order is the last argument: on the website [the Hubbard chain](https://n4sd4q.github.io/FermiWick/#the-hubbard-chain-at-sixth-order) goes to the sixth.

**Exact diagonalisation.** The same Hamiltonian is a matrix on the sector of two electrons with $S^z=0$. Its spectrum:

```mathematica
Eigenvalues[Normal[FockMatrix[H, FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0]]]]
```

$$\left\\{0,U,\frac{1}{2} \left(U-\sqrt{16 t^2+U^2}\right),\frac{1}{2} \left(\sqrt{16 t^2+U^2}+U\right)\right\\}$$

**Expectation values.** By Wick's theorem, in a Gaussian state, fixed by its contractions. In a spin-singlet state with hopping $\chi$ and pairing $\Delta$ the
energy of a bond is

```mathematica
WickVEV[J SdotS[i, j], SpinSingletState["Pairing" -> Δ]]
```

$$-\frac{3}{2} J \Delta_{ij} \Delta_{ij}^{\ast}-\frac{3}{2} J \chi_{ij} \chi_{ij}^{\ast}$$

**Mean field.** The Hubbard interaction of a site, in a state with magnetisation $m$ along $z$:

```mathematica
magnetic = GaussianState[{"SpinRotationZ", "Charge"}, "Filling" -> 1/2, "Magnetization" -> m];
ToSpinChargeBasis[MeanField[U/2 (nTotOp[1] - 1)^2, magnetic]]
```

$$m^2 U-2 m S^z_{1} U+\frac{U}{4}$$

**LaTeX.** `ToTeX` writes any result in LaTeX: the formulas of this page are its output. `WickTeX` writes Wick's theorem out, with the contractions drawn:

```mathematica
WickTeX[cDag[1, SpinUp] ** cDag[2, SpinDown] ** c[3, SpinDown] ** c[4, SpinUp],
  SpinSingletState["Pairing" -> Δ]]
```

<img src="Documentation/readme_wick.svg" width="760" alt="Wick's theorem for c-dagger 1 up, c-dagger 2 down, c 3 down, c 4 up
in a pairing state: two pairings drawn as contractions, equal to Delta 34 Delta 12 star plus chi 14 chi 23">

**More examples**, with their complete inputs, are on the website: [ring exchange on a plaquette](https://n4sd4q.github.io/FermiWick/#ring-exchange-on-a-plaquette), [the Hubbard chain at sixth order](https://n4sd4q.github.io/FermiWick/#the-hubbard-chain-at-sixth-order), [stripes in the doped Hubbard model](https://n4sd4q.github.io/FermiWick/#stripes-in-the-doped-hubbard-model), [the *t*–*J* model, with its three-site term](https://n4sd4q.github.io/FermiWick/#the-t-j-model-with-its-three-site-term), [parton mean field](https://n4sd4q.github.io/FermiWick/#parton-mean-field), [ferromagnetism on a plaquette](https://n4sd4q.github.io/FermiWick/#ferromagnetism-on-a-plaquette), [Kitaev exchange from spin–orbit coupling](https://n4sd4q.github.io/FermiWick/#kitaev-exchange-from-spin-orbit-coupling) and [current through a double quantum dot](https://n4sd4q.github.io/FermiWick/#current-through-a-double-quantum-dot).

<details>
<summary>Conventions in brief</summary>

All of them are in the guide [Conventions](https://n4sd4q.github.io/FermiWick/guides/conventions.html).

* `c[i, s]` annihilates a fermion on site `i` with spin `s` (`SpinUp`, `SpinDown` or a symbol). Different symbolic sites
  are different sites.
* `a ** b` is the product in the given order; `a · b` (`\[CenterDot]`) is the same operator written in normal order, with every
  `cDag` to the left of every `c` and the contractions kept (it is not `:ab:`).
* A Gaussian state has one amplitude for each contraction, the hopping $\chi_{ij}^{\sigma\sigma'}=\langle c_{i\sigma}^\dagger c_{j\sigma'}\rangle$
  and the pairing $\Delta_{ij}^{\sigma\sigma'}=\langle c_{i\sigma}c_{j\sigma'}\rangle$; a symmetry removes indices: with $S^z$ conserved
  $\chi^\sigma_{ij}$ and $\Delta_{ij}^{\uparrow\downarrow}$, $\Delta_{ij}^{\downarrow\uparrow}$, with SU(2) $\chi_{ij}$ and the singlet
  $\Delta_{ij}=\langle c_{i\uparrow}c_{j\downarrow}\rangle$. The other order of the modes is the conjugate, $\chi_{ji}=\chi_{ij}^{\ast}$, or the
  opposite, $\langle c_bc_a\rangle=-\langle c_ac_b\rangle$.

</details>

## Checks

The symbolic results are compared with exact matrices on small clusters: `WickVEV` and `MeanField` in random Gibbs states of quadratic Hamiltonians with
pairing, `SchriefferWolff`, order by order, with the canonical transformation computed from the exact eigenstates, `GaussianState` with the exact ground states.
The matrices agree with the Jordan–Wigner construction and with exact solutions of Hubbard clusters. The tests are in `Tests/`
(`math -script Tests/RunTests.wls`), and `sh Development/check_docs.sh` runs the code of the documents again and compares it with what they print.

## Related software

[SNEG](https://github.com/rokzitko/sneg) (Žitko, Comput. Phys. Commun. **182**, 2259 (2011)) is the closest relative: second quantisation in Mathematica,
with bosons, Majorana fermions, arbitrary spin and exact diagonalisation, and Wick contractions in the vacuum or in the Fermi sea.
[DiracQ](https://arxiv.org/abs/1301.4494) does commutators of many-body operators. [Q3](https://github.com/quantum-mob/Q3) treats qubits, spins, bosons and
fermions, with Gaussian states of fermions given by their covariance matrix. With respect to them FermiWick adds symbolic expectation values and mean-field
Hamiltonians in a Gaussian state declared by its symmetries, and strong-coupling expansions written with spin operators. In Python,
[Pymablock](https://pymablock.readthedocs.io/) does the Schrieffer–Wolff transformation of matrices and of second-quantised operators, [QuTiP](https://qutip.org/) the dynamics of open systems,
[OpenFermion](https://github.com/quantumlib/OpenFermion) the mapping of molecules on qubits. [QuantumAlgebra.jl](https://github.com/jfeist/QuantumAlgebra.jl)
(Julia) handles equations of motion and cumulant expansions; [wick&d](https://github.com/fevangelista/wickd), [SeQuant](https://github.com/ValeevGroup/SeQuant),
[pdaggerq](https://github.com/edeprince3/pdaggerq) and SymPy's [secondquant](https://docs.sympy.org/latest/modules/physics/secondquant.html) are built for the
equations of quantum chemistry.

## Questions and problems

Start with the [FAQ](https://n4sd4q.github.io/FermiWick/guides/faq.html). Problems, questions and suggestions are welcome as
[issues](https://github.com/n4sd4q/FermiWick/issues), with `$FermiWickVersion`, `$Version` and a short input that shows the problem.

## Citing

If you use FermiWick in published work, please cite it as described in [`CITATION.cff`](CITATION.cff). The BibTeX entry is on the [website](https://n4sd4q.github.io/FermiWick/#how-to-cite).

## License

Released under the [GNU General Public License, version 3 or later](LICENSE), with two additional terms
([`NOTICE`](NOTICE)): the attribution to the author must be kept, and modified versions must say that they are modified,
by whom and when. Author: Nazzareno Africani (SISSA).