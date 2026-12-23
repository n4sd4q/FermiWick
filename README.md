<img src="Logo/FermiWick_logo.svg" align="right" width="88" alt="FermiWick logo: two Wick contractions of c c-dagger c c-dagger, drawn as brackets with arrows from the creator (open circle) to the annihilator (filled circle)">

# FermiWick

Fermion operators, as symbols and as matrices: Wick's theorem, mean field, Gutzwiller projectors and exact
diagonalisation, in the Wolfram Language.

```mathematica
WickTeX[cDag[1, SpinUp] ** cDag[2, SpinDown] ** c[3, SpinDown] ** c[4, SpinUp],
  SpinSingletState["Pairing" -> Δ]]
```

<img src="Documentation/readme_wick.svg" width="760" alt="Wick's theorem for c-dagger 1 up, c-dagger 2 down, c 3 down, c 4 up
in a pairing state: two pairings drawn as contractions, equal to Delta 34 Delta 12 star plus chi 14 chi 23">

In a spin-singlet state with pairing, the normal contractions $\chi$ and the anomalous ones $\Delta$ survive. `WickTeX`
writes the theorem out in LaTeX, with its contractions drawn.

You write fermion operators as on paper: ladder operators, a Hamiltonian, a product of any length, with sites and spins as
symbols. FermiWick does the algebra. It brings products to normal order and recognizes the spin operators in the result; it
takes expectation values by Wick's theorem in the state you assume; it gives mean-field Hamiltonians, and the exact matrix
of the same expression, to solve a small cluster.

The [website](https://n4sd4q.github.io/FermiWick/) shows the package on one page. The
[showcase](https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf) goes through the physics and the
[manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) describes every function (both PDF); the
[guided tour](Examples.wl) is a notebook, the [wiki](https://github.com/n4sd4q/FermiWick/wiki) has the recipes, and one line
[installs it](#installation).

<a href="https://n4sd4q.github.io/FermiWick/Media/demo.mp4"><img src="Media/demo_preview.webp" width="760" alt="Preview of the
demo video: Wick's theorem, normal order, superexchange, a flux through a triangle, the Hubbard dimer, the mean field, and a
ring of six sites from free electrons to the Mott insulator"></a>

## What it does

- Ladder operators: `c[i, s]` and `cDag[i, s]`, with sites and spins as symbols, or modes with any labels (orbitals,
  momenta, labels of your own); products, sums and "+ h.c." as on paper.
- Normal order: the local operators (densities, spins, double occupancy) are kept compact, and those on several sites
  are recognized: $\mathbf S_i\cdot\mathbf S_j$, the chirality, operators of your own.
- Wick's theorem: expectation values of products of any length in a Gaussian state declared by its symmetries (spin
  rotations, charge, time reversal) or by rules, with normal and anomalous contractions.
- Mean field: the Hartree–Fock–Bogoliubov Hamiltonian of an operator of four, six or more fermions, with its constant;
  Gutzwiller projectors, and projected expectation values in the Gutzwiller approximation.
- Strong coupling: effective Hamiltonians at any order by the Schrieffer–Wolff transformation: the exchange and the ring
  exchange of a Hubbard model, the chirality in a flux, the Kondo coupling of an impurity.
- Exact diagonalisation: the same expressions as sparse matrices on a Fock space or a symmetry sector: spectra, ground
  states, correlations, Green's functions and spectral functions, on clusters of up to about a million states.
- LaTeX: any result, and Wick's theorem written out with its contractions drawn.

Sites and spins are symbols, so a result holds on any lattice; with numbers for the sites, the same expression is a
matrix, and every symbolic result can be checked exactly.

<details>
<summary>Everything it does, with the names of the functions</summary>

**Operators**
- `c[i, s]`, `cDag[i, s]`, `SpinUp`, `SpinDown`, `$Spins`; local operators `nOp`, `nTotOp`, `SzOp`, `SpOp`, `SmOp`, `DOp`, `B`, `Bdag`, `SpinOperator`;
  `SdotS`, `SdotScrossS`, `EmptyProjector`, `SingleOccupationProjector`; operators of your own with `DefineOperator`;
  modes with any labels with `DeclareModeLabels`
- products `**` and `·` (normal-ordered), `NormalOrder`, `OperatorCommutator`, `OperatorAnticommutator`,
  `ToSpinChargeBasis`, `ToLadderBasis`, `GroupLocalOperators`, `OperatorCoefficients`, `CleanDeltas`
- `Dagger`, `PlusHC`, `HermitianOperatorQ`

**States, Wick and mean field**
- `GaussianState` (from symmetries `"SpinRotation"`, `"SpinRotationZ"`, `"Charge"`, `"TimeReversal"`, or from rules),
  `ContractionTable`, `SpinSingletState`, `StateSelect` with `LocalPairQ` and `AnomalousPairQ`,
  `Contraction`, `$State`
- `WickVEV` (options `"MaxOrder"`, `"NormalOrder"`), `VerifyNormalOrder`, `MeanField`

**LaTeX**
- `ToTeX`, `WickPairings`, `WickTeX`

**Gutzwiller** (``FermiWick`Gutzwiller` ``)
- `GutzwillerProjector`, `LocalSandwich`, `GutzwillerVEV`, `GutzwillerSimplify`

**Lattices**
- `DefinePeierlsHopping`, `DefineFlux`

**The package**
- `$FermiWickVersion`, `FermiWickUpdateCheck`, `$FermiWickUpdateCheck`

**Matrices** (``FermiWick`Fock` ``)
- `FockSpace`, `FockSector`, `ModeIndex`, `FockMatrix`, `FockExpectation`, `OccupationBasis`, `BasisState`, `StateToKet`
- `LowestStates`, `LehmannGreen`, `GreenMatrix`, `SpectralFunction` (zero or finite temperature, numbers or symbols),
  `PartitionFunction`, `GrandPotential`, `SpinSquared`, `ParticleHoleOperator`, `TimeReversal`, `SectorBlock`
- `SchriefferWolff`
- `ClearFockCache`, `$FockFullLimit`, `$FockDenseLimit`

</details>

FermiWick treats spin-½ fermions, and modes with any labels: exact symbolic expressions, and matrices on clusters of up to
about a million states. Bosons and lattice symmetries (momentum, point group) are outside its scope: for larger clusters or
time evolution there are [QuSpin](https://quspin.github.io/QuSpin/) (Python) and
[XDiag](https://awietek.github.io/xdiag/) (C++ and Julia).

## A first example

One session, from the ladder operators to a solved model:

```mathematica
Needs["FermiWick`"]
```

`c[i, s]` annihilates and `cDag[i, s]` creates a fermion on site `i` with spin `s`; `**`
multiplies in the order written, and `NormalOrder` brings the creators to the left:

```mathematica
NormalOrder[c[1, SpinUp] ** cDag[1, SpinUp]]
```

$$1-c^\dagger_{1\uparrow}c_{1\uparrow}$$

Products of ladder operators are read back as spins and densities, with the sites left as symbols. This one is the exchange
of two electrons:

```mathematica
ToSpinChargeBasis[1/2 Sum[cDag[i, s] ** c[i, r] ** cDag[j, r] ** c[j, s], {s, $Spins}, {r, $Spins}]]
```

$$\mathbf S_{i}\cdot\mathbf S_{j}+\frac{1}{4} n_{i}n_{j}$$

At strong coupling, with one electron per site, only the spins are left. `SchriefferWolff` gives their Hamiltonian from that of
the electrons, to any order in the hopping: here at second order, for four sites on a square, the superexchange $J=4t^2/U$ (at
fourth order the exchange along the diagonals and the ring exchange follow):

```mathematica
square = -t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}] +
    U/2 Sum[(nTotOp[i] - 1)^2, {i, 4}];
SchriefferWolff[square, U, 2]
```

$$\frac{4 t^2 (\mathbf S_{1}\cdot\mathbf S_{2}+\mathbf S_{1}\cdot\mathbf S_{4}+\mathbf S_{2}\cdot\mathbf S_{3}+\mathbf S_{3}\cdot\mathbf S_{4})}{U}-\frac{4 t^2}{U}$$

A flux $\Phi$ through a triangle breaks time reversal; the term of third order is the scalar chirality:

```mathematica
triangle = -t Sum[PlusHC[E^(I Φ/3) cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] +
    U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}];
SchriefferWolff[triangle, U, {3}]
```

$$\frac{24 t^3 \mathbf S_{1}\cdot(\mathbf S_{2}\times\mathbf S_{3}) \sin (\Phi )}{U^2}$$

The Hubbard dimer, written as on paper (the interaction in the form symmetric about half filling,
$\frac U2\sum_i(n_i-1)^2$), is a matrix on the sector of two electrons with $S^z=0$. Its spectrum:

```mathematica
H = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
Eigenvalues[Normal[FockMatrix[H, FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0]]]]
```

$$\left\\{0,U,\frac{1}{2} \left(U-\sqrt{16 t^2+U^2}\right),\frac{1}{2} \left(\sqrt{16 t^2+U^2}+U\right)\right\\}$$

Expectation values are taken by Wick's theorem in a Gaussian state, a state fixed by its contractions. `SpinSingletState[]`
is the one invariant under spin rotations, with hopping amplitudes $\chi_{ij}$; the energy of the dimer in it:

```mathematica
WickVEV[H, SpinSingletState[]]
```

$$-2 t \chi_{12}^{\ast}-2 t \chi_{12}+\frac{U}{2}$$

A state is declared by its symmetries, and they decide what survives. The chirality
$\mathbf S_1\cdot(\mathbf S_2\times\mathbf S_3)$, a product of six fermions, needs a state that breaks time reversal too:

```mathematica
{WickVEV[SdotScrossS[1, 2, 3], GaussianState[{"SpinRotation", "Charge"}]],
 WickVEV[SdotScrossS[1, 2, 3], GaussianState[{"SpinRotation", "Charge", "TimeReversal"}]]}
```

$$\left\\{\frac{3}{2} i \chi_{13} \chi_{12}^{\ast} \chi_{23}^{\ast}-\frac{3}{2} i \chi_{12} \chi_{23} \chi_{13}^{\ast},0\right\\}$$

`MeanField` gives the Hartree–Fock–Bogoliubov Hamiltonian of any operator. Here it is the Hubbard interaction of a site, in
a state with magnetization $m$ along $z$:

```mathematica
magnetic = GaussianState[{"SpinRotationZ", "Charge"}, "Filling" -> 1/2, "Magnetization" -> m];
ToSpinChargeBasis[MeanField[U nOp[1, SpinUp] ** nOp[1, SpinDown], magnetic]]
```

$$m^2 U-2 m S^z_{1} U+\frac{1}{2} n_{1} U-\frac{U}{4}$$

On a larger cluster the matrices give the dynamics. The spectral function of a site of a six-site Hubbard ring at half filling, a
Fock space of 4096 states, from the free electrons to the Mott insulator:

```mathematica
ring[U_] := -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}] +
    U/2 Sum[(nTotOp[i] - 1)^2, {i, 6}];
spectrum[U_] := SpectralFunction[
    LehmannGreen[ring[U], FockSpace[Range[6]], {c[1, SpinUp]}], Range[-8, 8, 0.02], 0.1];
ListLinePlot[Table[spectrum[U] + U/4, {U, {9., 6., 3., 0.}}], DataRange -> {-8, 8}, Axes -> False,
  PlotLabels -> {"U = 9t", "U = 6t", "U = 3t", "U = 0"}, Frame -> {True, False, False, False},
  FrameLabel -> {"ω/t", None}]
```

<img src="Documentation/readme_spectral.svg" width="760" alt="The spectral function of a six-site Hubbard ring for U = 0, 3, 6 and 9 t, one
curve above the other: the four peaks of the free electrons move apart into two Hubbard bands, with a gap that grows with U">

`ToTeX` writes any of these results in LaTeX: the formulas of this page are its output.

The [guided tour](Examples.wl) builds all this up step by step; the
[wiki](https://github.com/n4sd4q/FermiWick/wiki) has the recipes (writing operators, declaring a state, mean field,
exact diagonalisation, effective Hamiltonians, LaTeX); the [showcase](https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf) goes
through the physics, and the [manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) describes
every function. ``?FermiWick`*`` lists the functions and `?Name` explains each one.

## Installation

Install the paclet of the latest [release](https://github.com/n4sd4q/FermiWick/releases) once:

```mathematica
PacletInstall["https://github.com/n4sd4q/FermiWick/releases/download/v0.6.0/FermiWick-0.6.0.paclet"]
```

and load it in every session:

```mathematica
Needs["FermiWick`"]
```

The matrices (``FermiWick`Fock` ``) and the Gutzwiller projectors (``FermiWick`Gutzwiller` ``) are modules, which load by
themselves when one of their functions is first used.

There are no dependencies; the package needs Mathematica 13.0 or later. The guided tour, a notebook to run cell by cell,
comes with the paclet:

```mathematica
NotebookOpen[PacletObject["FermiWick"]["AssetLocation", "Examples"]]
```

In a notebook the package looks for a newer release on GitHub once a day; `$FermiWickUpdateCheck = False` before `Needs`
turns this off ([`SECURITY.md`](SECURITY.md) says more). Other ways to install, and updating: the wiki's
[Installation](https://github.com/n4sd4q/FermiWick/wiki/Installation) page.

## Documentation

| Document | Contents |
|---|---|
| [Website](https://n4sd4q.github.io/FermiWick/) | the package on one page: examples, what it does, installation, the documents |
| [Guided tour](Examples.wl) | a notebook to run cell by cell, from the ladder operators to a solved model (`FermiWick/Examples.nb` in the paclet) |
| [Guides](https://n4sd4q.github.io/FermiWick/guides/) | writing operators, declaring a state, mean field, exact diagonalisation, effective Hamiltonians, LaTeX; a FAQ (also as a [wiki](https://github.com/n4sd4q/FermiWick/wiki)) |
| [Showcase](https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf) (PDF) | the package step by step, from the anticommutation relations to the parton mean field of a chiral spin model, the Brinkman–Rice transition and Hubbard clusters solved exactly |
| [Manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) (PDF) | every function, option and convention, with examples |
| [Functions](https://n4sd4q.github.io/FermiWick/guides/functions.html) | what each function does, by task and in groups, with an example and a search |
| [Changelog](CHANGELOG.md) | what changed in each version |

Every output printed in the documents is computed by the code shown before it.

<details>
<summary>Conventions in brief</summary>

* `c[i, s]` annihilates a fermion on site `i` with spin `s` (`SpinUp`, `SpinDown` or a symbol). Different symbolic sites
  are different sites.
* `a ** b` is the product in the given order; `a · b` (`\[CenterDot]`) is the product in normal order, with every
  `cDag` to the left of every `c`.
* A Gaussian state has one amplitude for each contraction, the hopping $\chi_{ij}^{\sigma\sigma'}=\langle c_{i\sigma}^\dagger c_{j\sigma'}\rangle$
  and the pairing $\Delta_{ij}^{\sigma\sigma'}=\langle c_{i\sigma}c_{j\sigma'}\rangle$; a symmetry removes indices: with $S^z$ conserved
  $\chi^\sigma_{ij}$ and $\Delta_{ij}^{\uparrow\downarrow}$, $\Delta_{ij}^{\downarrow\uparrow}$, with SU(2) $\chi_{ij}$ and the singlet
  $\Delta_{ij}=\langle c_{i\uparrow}c_{j\downarrow}\rangle$. The other order of the modes is the conjugate, $\chi_{ji}=\chi_{ij}^{\ast}$, or the
  opposite, $\langle c_bc_a\rangle=-\langle c_ac_b\rangle$.

</details>

## Checks

The tests (`math -script Tests/RunTests.wls`, 126 tests) check the algebra and the states, and the symbolic engine
against the matrices: `WickVEV` and `MeanField` give the exact values in random Gibbs states of quadratic Hamiltonians
with pairing, `SchriefferWolff` converges order by order to the canonical transformation computed from the exact
eigenstates, and the matrices agree with the Jordan–Wigner construction and with exact solutions of Hubbard clusters.
`sh Development/check_docs.sh` runs the code of the showcase, the manual, the guided tour, the README and the wiki again,
in fresh kernels, and compares it with what they print.

## Related software

[SNEG](https://github.com/rokzitko/sneg) (Žitko, Comput. Phys. Commun. **182**, 2259 (2011)) is the closest relative:
second quantization in Mathematica, with bosons, Majorana fermions, arbitrary spin and exact diagonalization; its Wick
contractions are taken in the vacuum or in the Fermi sea. [QuantumAlgebra.jl](https://github.com/jfeist/QuantumAlgebra.jl)
(Julia) handles equations of motion and cumulant expansions; [wick&d](https://github.com/fevangelista/wickd),
[SeQuant](https://github.com/ValeevGroup/SeQuant), [pdaggerq](https://github.com/edeprince3/pdaggerq),
[drudge](https://github.com/tschijnmo/drudge) and SymPy's
[secondquant](https://docs.sympy.org/latest/modules/physics/secondquant.html) are built for the coupled-cluster equations
of quantum chemistry. FermiWick adds Wick's theorem in a Gaussian state that you declare, with anomalous contractions,
the mean field of any order, Gutzwiller projectors, and the same operators as exact matrices.

## Citing

If you use FermiWick in published work, please cite it as described in [`CITATION.cff`](CITATION.cff).

## License

Released under the [GNU General Public License, version 3 or later](LICENSE), with two additional terms
([`NOTICE`](NOTICE)): the attribution to the author must be kept, and modified versions must say that they are modified,
by whom and when. Author: Nazzareno Africani (SISSA).
