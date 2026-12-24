<img src="Logo/FermiWick_logo.svg" align="right" width="88" alt="FermiWick logo: two Wick contractions of c c-dagger c c-dagger, drawn as brackets with arrows from the creator (open circle) to the annihilator (filled circle)">

# FermiWick

A Mathematica package for calculations with fermion operators: Wick's theorem and mean field in any Gaussian state,
strong-coupling expansions written with spin operators, Lindblad equations, exact diagonalisation of small clusters.

```mathematica
triangle = -t Sum[PlusHC[E^(I Φ/3) cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] +
    U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}];
SchriefferWolff[triangle, U, {3}]
```

$$\frac{24 t^3 \mathbf S_{1}\cdot(\mathbf S_{2}\times\mathbf S_{3}) \sin (\Phi )}{U^2}$$

This is the half-filled Hubbard model on a triangle threaded by a flux $\Phi$, reduced to its spins: at third order in the hopping the
flux couples to the scalar chirality ([Sen and Chitra, 1995](https://doi.org/10.1103/PhysRevB.51.1922)). `c` and `cDag` are the ladder
operators, `**` is their product, `PlusHC` adds the Hermitian conjugate and `nTotOp` is the density of a site.

Operators are sums and products of `c` and `cDag`, with sites and spins as symbols. The package brings them to normal order and
recognises the spin operators in the result, takes expectation values by Wick's theorem in a Gaussian state whose symmetries you choose,
and derives mean-field and strong-coupling Hamiltonians, all with symbolic coefficients. The same expression can be written as a sparse
matrix, to diagonalise a small cluster or to check a symbolic result.

To start, [install the package](#installation) and open the guided tour, a notebook to run cell by cell. The
[website](https://n4sd4q.github.io/FermiWick/) shows the package on one page, the [guides](https://github.com/n4sd4q/FermiWick/wiki)
treat one task each, and the [manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) describes every function.

## What it does

- Normal order: any product in normal order, or written with densities, spins and double occupancies; exchange, chirality and
  user-defined operators are recognised.
- Wick's theorem: expectation values of products of any length in a Gaussian state, with normal and anomalous contractions. The symmetries of
  the state, or explicit rules, say which amplitudes there are.
- Mean field: the Hartree–Fock–Bogoliubov Hamiltonian of an operator with any number of fermions, with its constant; its self-consistent state,
  also at finite temperature; the Bogoliubov–de Gennes matrix and the state of a quadratic Hamiltonian.
- Strong coupling: effective Hamiltonians at any order by the Schrieffer–Wolff transformation: exchange, ring exchange and chirality, the
  Kondo coupling, the *t*–*J* model, orbitals with spin–orbit coupling, SU($N$) flavours, superconducting contacts.
- Gutzwiller projectors of any form, with expectation values in the Gutzwiller approximation.
- Open systems: the equations of motion of the averages with the Lindblad equation, and their steady state in closed form.
- Exact diagonalisation: sparse matrices on the Fock space or at fixed $N$ and $S^z$, of up to about a million states: spectra, correlations,
  thermodynamics, Green's functions, reduced density matrices and entanglement.
- Qubits: the Jordan–Wigner transformation of an operator into Pauli strings, with symbolic coefficients, and back.
- LaTeX: any result, and Wick's theorem written out with its contractions drawn.

<details>
<summary>The functions, by task</summary>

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
- quadratic Hamiltonians: `BdGMatrix`, `GaussianState[h]` (its ground state or thermal state), `SelfConsistentState`

**Open systems**
- `EquationsOfMotion`, `LindbladVEV`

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
- `ReducedDensityMatrix`, `EntanglementEntropy`; `ToPauliStrings`, `FromPauliStrings` (the Jordan–Wigner transformation)
- `SchriefferWolff`
- `ClearFockCache`, `$FockFullLimit`, `$FockDenseLimit`

</details>

FermiWick treats spin-½ fermions, and modes with any labels. There are no bosons, hence no slave bosons or phonons, and no symmetries of a
lattice (momentum, point group): for larger clusters or time evolution there are [QuSpin](https://quspin.github.io/QuSpin/) (Python) and
[XDiag](https://awietek.github.io/xdiag/) (C++ and Julia).

## Examples

The inputs below can be run one after the other in a new notebook.

```mathematica
Needs["FermiWick`"]
```

### From electrons to spins

Products of ladder operators are read back as spins and densities, for any two sites. This one is the exchange of two electrons:

```mathematica
ToSpinChargeBasis[1/2 Sum[cDag[i, s] ** c[i, r] ** cDag[j, r] ** c[j, s], {s, $Spins}, {r, $Spins}]]
```

$$\mathbf S_{i}\cdot\mathbf S_{j}+\frac{1}{4} n_{i}n_{j}$$

The commutator of two exchanges is the energy current of the Heisenberg chain:

```mathematica
ToSpinChargeBasis[I OperatorCommutator[J SdotS[1, 2], J SdotS[2, 3]]]
```

$$J^2 \mathbf S_{1}\cdot(\mathbf S_{2}\times\mathbf S_{3})$$

### Ring exchange on a plaquette

`SchriefferWolff[H, U, n]` eliminates the doubly occupied sites of a half-filled cluster by a canonical transformation, to order $n$ in the
hopping. At fourth order the four spins of a square are coupled together:

```mathematica
square = -t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}] +
    U/2 Sum[(nTotOp[i] - 1)^2, {i, 4}];
SchriefferWolff[square, U, 4]
```

$$\begin{aligned}&-\frac{80 t^4 (\mathbf S_{1}\cdot\mathbf S_{3})(\mathbf S_{2}\cdot\mathbf S_{4})}{U^3}+\frac{80 t^4 ((\mathbf S_{1}\cdot\mathbf S_{2})(\mathbf S_{3}\cdot\mathbf S_{4})+(\mathbf S_{1}\cdot\mathbf S_{4})(\mathbf S_{2}\cdot\mathbf S_{3}))}{U^3}+\frac{4 t^4 (\mathbf S_{1}\cdot\mathbf S_{3}+\mathbf S_{2}\cdot\mathbf S_{4})}{U^3}\\\\&+(\mathbf S_{1}\cdot\mathbf S_{2}+\mathbf S_{1}\cdot\mathbf S_{4}+\mathbf S_{2}\cdot\mathbf S_{3}+\mathbf S_{3}\cdot\mathbf S_{4}) \left(\frac{4 t^2}{U}-\frac{20 t^4}{U^3}\right)+\frac{13 t^4}{U^3}-\frac{4 t^2}{U}\end{aligned}$$

On the square lattice each bond belongs to two plaquettes, and $-20t^4/U^3$ becomes the $-24t^4/U^3$ of
[MacDonald, Girvin and Yoshioka (1988)](https://doi.org/10.1103/PhysRevB.37.9753). With a projector on other states at low energy the same
function gives the Kondo coupling of an impurity, the *t*–*J* model with its three-site term, the Kitaev exchange of spin–orbit coupled
orbitals ([guide](https://github.com/n4sd4q/FermiWick/wiki/Effective-Hamiltonians)).

### Partons of a spin liquid

If `c` is the fermionic parton of a spin, the energy of a bond in a spin-singlet state with hopping $\chi$ and pairing $\Delta$ is

```mathematica
WickVEV[J SdotS[i, j], SpinSingletState["Pairing" -> Δ]]
```

$$-\frac{3}{2} J \Delta_{ij} \Delta_{ij}^{\ast}-\frac{3}{2} J \chi_{ij} \chi_{ij}^{\ast}$$

with the same weight for the two, as the SU(2) gauge symmetry requires. The symmetries of the state decide which contractions vanish: the
scalar chirality, a product of six fermions, is $3\thinspace\mathrm{Im}(\chi_{12}\chi_{23}\chi_{31})$, the flux of the partons through the triangle, and
it is zero in a state invariant under time reversal:

```mathematica
{WickVEV[SdotScrossS[1, 2, 3], GaussianState[{"SpinRotation", "Charge"}]],
 WickVEV[SdotScrossS[1, 2, 3], GaussianState[{"SpinRotation", "Charge", "TimeReversal"}]]}
```

$$\left\\{\frac{3}{2} i \chi_{13} \chi_{12}^{\ast} \chi_{23}^{\ast}-\frac{3}{2} i \chi_{12} \chi_{23} \chi_{13}^{\ast},0\right\\}$$

`MeanField` gives the mean-field Hamiltonian of the same operators in the same states.

### Majorana modes of a wire

A superconducting wire with spin–orbit coupling in a magnetic field $B$. `BdGMatrix` gives the Bogoliubov–de Gennes matrix, whose
eigenvalues are the energies of the quasiparticles:

```mathematica
wire = Sum[PlusHC[-Sum[cDag[i, s] ** c[i + 1, s], {s, $Spins}] +
      1/2 (cDag[i, SpinUp] ** c[i + 1, SpinDown] - cDag[i, SpinDown] ** c[i + 1, SpinUp])], {i, 59}] +
   Sum[1.7 nTotOp[i] + 2 B SzOp[i] + 0.4 PlusHC[Bdag[i]], {i, 60}];
M = BdGMatrix[wire];
levels = Table[Sort[Abs[Eigenvalues[M /. B -> field]]][[;; 28 ;; 2]], {field, 0., 1.2, 0.02}];
ListLinePlot[Transpose[levels], DataRange -> {0, 1.2}, AxesLabel -> {"B/t", "E/t"}]
```

<picture><source media="(prefers-color-scheme: dark)" srcset="Documentation/readme_wire_dark.svg"><img src="Documentation/readme_wire_light.svg" width="520" alt="The lowest energies of the wire against the magnetic field: the gap closes near B = 0.5 t, and beyond it one level stays at zero energy"></picture>

Beyond the field at which the gap closes a level of zero energy is left, a Majorana mode at each end. `GaussianState[h]` gives the ground state
or the thermal state of such a Hamiltonian, for `WickVEV`, and `SelfConsistentState[H, h]` the mean field of an interacting one.

### The current through a chain

The Lindblad equation, solved with symbols: a chain between a source and a drain, with dephasing at the rate $\gamma$ on every site. This is the
resistance for two, three and four sites, in units of the hopping:

```mathematica
n[i_] := cDag[i] ** c[i];
current[L_] := LindbladVEV[Γ n[L], -Sum[PlusHC[cDag[i] ** c[i + 1]], {i, L - 1}],
   Join[{{Γ, cDag[1]}, {Γ, c[L]}}, Table[{γ, n[i]}, {i, L}]]];
Table[Expand[1/current[L]], {L, 2, 4}]
```

$$\left\\{\frac{\gamma }{2}+\frac{\Gamma }{2}+\frac{2}{\Gamma },\gamma +\frac{\Gamma }{2}+\frac{2}{\Gamma },\frac{3 \gamma }{2}+\frac{\Gamma }{2}+\frac{2}{\Gamma }\right\\}$$

The part due to the dephasing grows with the length: Ohm's law.

### The Hubbard dimer and larger clusters

On the sector of two electrons with $S^z=0$ the Hubbard dimer is a matrix of four states:

```mathematica
dimer = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
Eigenvalues[Normal[FockMatrix[dimer, FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0]]]]
```

$$\left\\{0,U,\frac{1}{2} \left(U-\sqrt{16 t^2+U^2}\right),\frac{1}{2} \left(\sqrt{16 t^2+U^2}+U\right)\right\\}$$

With numbers, `LehmannGreen` and `SpectralFunction` use the Lanczos recursion on clusters of up to ten sites or so: this is the spectral function of the
Hubbard model on the square lattice at half filling, $U=8t$, from the tilted cluster of ten sites with twisted boundary conditions, and its density of states
(the input is on the [website](https://n4sd4q.github.io/FermiWick/)).

<picture><source media="(prefers-color-scheme: dark)" srcset="Documentation/readme_bands_dark.svg"><img src="Documentation/readme_bands_light.svg" width="560" alt="Spectral function of the Hubbard model along Gamma, X, M, Gamma, with two bands and a gap, and beside it the density of states on the same energy axis"></picture>

### LaTeX

`ToTeX` writes any of these results in LaTeX: the formulas of this page are its output. `WickTeX` writes Wick's theorem out, with its
contractions drawn:

```mathematica
WickTeX[cDag[1, SpinUp] ** cDag[2, SpinDown] ** c[3, SpinDown] ** c[4, SpinUp],
  SpinSingletState["Pairing" -> Δ]]
```

<img src="Documentation/readme_wick.svg" width="760" alt="Wick's theorem for c-dagger 1 up, c-dagger 2 down, c 3 down, c 4 up
in a pairing state: two pairings drawn as contractions, equal to Delta 34 Delta 12 star plus chi 14 chi 23">

## Installation

Install the paclet of the latest [release](https://github.com/n4sd4q/FermiWick/releases) once:

```mathematica
PacletInstall["https://github.com/n4sd4q/FermiWick/releases/download/v0.7.0/FermiWick-0.7.0.paclet"]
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
| [Guided tour](Examples.wl) | a notebook to run cell by cell (`FermiWick/Examples.nb` in the paclet) |
| [Website](https://n4sd4q.github.io/FermiWick/) | the package on one page: examples, what it does, installation, the documents |
| [Guides](https://n4sd4q.github.io/FermiWick/guides/) | writing operators, declaring a state, mean field, superconductors, effective Hamiltonians, exact diagonalisation, open systems, LaTeX; a FAQ (also as a [wiki](https://github.com/n4sd4q/FermiWick/wiki)) |
| [Showcase](https://n4sd4q.github.io/FermiWick/Showcase/FermiWick_Showcase.pdf) (PDF) | worked examples: Wick's theorem, mean field, Gutzwiller projectors, strong-coupling expansions, small clusters |
| [Manual](https://n4sd4q.github.io/FermiWick/Documentation/FermiWick_Manual.pdf) (PDF) | every function, option and convention, with examples |
| [Functions](https://n4sd4q.github.io/FermiWick/guides/functions.html) | what each function does, by task and in groups, with an example and a search |
| [Changelog](CHANGELOG.md) | what changed in each version |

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

The symbolic results are compared with exact matrices on small clusters: `WickVEV` and `MeanField` in random Gibbs states of quadratic Hamiltonians with
pairing, `SchriefferWolff`, order by order, with the canonical transformation computed from the exact eigenstates, `GaussianState` with the exact ground states.
The matrices agree with the Jordan–Wigner construction and with exact solutions of Hubbard clusters. The tests are in `Tests/`
(`math -script Tests/RunTests.wls`), and `sh Development/check_docs.sh` runs the code of the documents again and compares it with what they print.

## Related software

[SNEG](https://github.com/rokzitko/sneg) (Žitko, Comput. Phys. Commun. **182**, 2259 (2011)) is the closest relative: second quantisation in Mathematica,
with bosons, Majorana fermions, arbitrary spin and exact diagonalisation, and Wick contractions in the vacuum or in the Fermi sea.
[DiracQ](https://arxiv.org/abs/1301.4494) does commutators of many-body operators. With respect to them FermiWick adds expectation values and mean field in any
Gaussian state, with anomalous contractions, and strong-coupling expansions written with spin operators. In Python,
[Pymablock](https://pymablock.readthedocs.io/) does the Schrieffer–Wolff transformation of matrices, [QuTiP](https://qutip.org/) the dynamics of open systems,
[OpenFermion](https://github.com/quantumlib/OpenFermion) the mapping of molecules on qubits. [QuantumAlgebra.jl](https://github.com/jfeist/QuantumAlgebra.jl)
(Julia) handles equations of motion and cumulant expansions; [wick&d](https://github.com/fevangelista/wickd), [SeQuant](https://github.com/ValeevGroup/SeQuant),
[pdaggerq](https://github.com/edeprince3/pdaggerq) and SymPy's [secondquant](https://docs.sympy.org/latest/modules/physics/secondquant.html) are built for the
equations of quantum chemistry.

## Citing

If you use FermiWick in published work, please cite it as described in [`CITATION.cff`](CITATION.cff).

## License

Released under the [GNU General Public License, version 3 or later](LICENSE), with two additional terms
([`NOTICE`](NOTICE)): the attribution to the author must be kept, and modified versions must say that they are modified,
by whom and when. Author: Nazzareno Africani (SISSA).