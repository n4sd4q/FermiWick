``FermiWick`Fock` `` writes any expression of the package as a sparse matrix, on the Fock space of a few sites or on a
sector with fixed quantum numbers: a model is solved exactly, in closed form when it is small, and a
symbolic result can be checked. Every block on this page runs after

```mathematica
Needs["FermiWick`"]
```

## Spaces and sectors

`FockSpace[sites]` has the modes `c[i, s]` of the sites, numbered site by site with the spin fastest;
`FockSector[space, "N" -> n, "Sz" -> sz]` is the part with `n` particles and spin `sz`:

```mathematica
space = FockSpace[Range[4]];
{space["Dimension"], FockSector[space, "N" -> 4, "Sz" -> 0]["Dimension"]}
```

```text
{256, 36}
```

With an odd number of electrons $S^z$ is half-integer, `"N" -> 3, "Sz" -> 1/2`; a sector without states has dimension 0.
`"Counts" -> {{modes, n}, ...}` fixes the number of particles in any set of modes. `FockSpace[sites, "Orbitals" -> {...}]`
has the modes `c[i, o, s]`, and `"Spins" -> None` gives spinless modes `c[i]`.

### Several orbitals

An orbital can also be a site of its own, with a name such as `d[i, m]` for the orbital `m` of the atom `i`. Densities,
spins and pairs are then those of an orbital, and the interaction of an atom with Hund's coupling is

$$H=U\sum_mD_m+\sum_{m\lt l}\left[\left(U-\frac{5J}{2}\right)n_mn_l-2J\thinspace \mathbf S_m\cdot\mathbf S_l+J\thinspace (B^\dagger_mB_l+B^\dagger_lB_m)\right]$$

```mathematica
atom[i_] := U Sum[DOp[d[i, m]], {m, 3}] + Sum[(U - 5 J/2) nTotOp[d[i, m]] ** nTotOp[d[i, l]] -
     2 J SdotS[d[i, m], d[i, l]] + J PlusHC[Bdag[d[i, m]] ** B[d[i, l]]], {m, 3}, {l, m + 1, 3}];
two = FockSector[FockSpace[Table[d[1, m], {m, 3}]], "N" -> 2];
Tally[Simplify[Eigenvalues[Normal[FockMatrix[atom[1], two]]]]]
```

$$\left(
\begin{array}{cc}
 U-3 J & 9 \\
 U-J & 5 \\
 2 J+U & 1 \\
\end{array}
\right)$$

With two electrons in three orbitals the lowest level has nine states, three for the spin and three for the orbitals: the
largest spin, as in Hund's first rule.

## The Hubbard dimer, analytically

`FockMatrix[expr, sector]` is the matrix of an expression, symbolic coefficients included. The dimer, with the
interaction in the form symmetric about half filling, $\frac U2\sum_i(n_i-1)^2$:

```mathematica
dimer = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
sector = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0];
Eigenvalues[Normal[FockMatrix[dimer, sector]]]
```

$$\left\\{0,U,\frac{1}{2} \left(U-\sqrt{16 t^2+U^2}\right),\frac{1}{2} \left(\sqrt{16 t^2+U^2}+U\right)\right\\}$$

The eigenvectors are exact too, and `StateToKet` writes a state with the occupations of the sites. The ground state is
the lowest of the four energies for every $t, U \gt 0$; their values at one point, with `N`, only rank them (`Ordering`
of the exact values would sort them in the canonical order of expressions, not by size):

```mathematica
{vals, vecs} = Eigensystem[Normal[FockMatrix[dimer, sector]]];
ground = Normalize[vecs[[First[Ordering[N[vals /. {t -> 1, U -> 1}], 1]]]]];
FullSimplify[StateToKet[sector, ground], t > 0 && U > 0]
```

```math
\frac{4 t (|\{0\},\{\uparrow\downarrow\}\rangle +|\{\uparrow\downarrow\},\{0\}\rangle )-\left(\sqrt{16 t^2+U^2}+U\right) (|\{\downarrow\},\{\uparrow\}\rangle -|\{\uparrow\},\{\downarrow\}\rangle )}{2 \sqrt{U \left(\sqrt{16 t^2+U^2}+U\right)+16 t^2}}
```

A singlet, whose weight on the doubly occupied sites falls as $U$ grows.

### Thermodynamics

Everything at a finite temperature follows from the grand-canonical partition function,
$Z(T,\mu)=\mathrm{Tr}\thinspace e^{-(H-\mu N)/T}$, the trace over the whole Fock space (here sixteen states), with the
temperature $T$ and the chemical potential $\mu$ as variables. `PartitionFunction[H, space, T, μ]` gives it exactly, as a
sum over the levels of every sector:

```mathematica
space = FockSpace[{1, 2}];
Z = PartitionFunction[dimer, space, T, μ]
```

$$e^{\frac{2 \mu +\frac{1}{2} \left(-\sqrt{16 t^2+U^2}-U\right)}{T}}+e^{\frac{2 \mu +\frac{1}{2} \left(\sqrt{16 t^2+U^2}-U\right)}{T}}+2 e^{\frac{\mu +\frac{1}{2} (2 t-U)}{T}}+2 e^{\frac{\mu -t-\frac{U}{2}}{T}}+2 e^{\frac{3 \mu +\frac{1}{2} (2 t-U)}{T}}+2 e^{\frac{3 \mu -t-\frac{U}{2}}{T}}+3 e^{\frac{2 \mu }{T}}+e^{\frac{2 \mu -U}{T}}+e^{\frac{4 \mu -U}{T}}+e^{-\frac{U}{T}}$$

Its logarithm is the grand potential $\Omega(T,\mu)=-T\log Z$, and the physical quantities are its derivatives, taken before
any value is given to $\mu$. The particle number $N=-\partial\Omega/\partial\mu$ is two at $\mu=0$: with the interaction
written as $\frac U2(n_i-1)^2$, $\mu=0$ is half filling, by particle–hole symmetry. Its derivative $\partial N/\partial\mu$
is the compressibility:

```mathematica
Ω = -T Log[Z];
FullSimplify[{-D[Ω, μ], -D[Ω, {μ, 2}]} /. μ -> 0, T > 0]
```

$$\left\\{2,\frac{4 \left(\cosh \left(\frac{t}{T}\right)+e^{-\frac{U}{2 T}}\right)}{T \left(\cosh \left(\frac{\sqrt{16 t^2+U^2}}{2 T}\right)+4 \cosh \left(\frac{t}{T}\right)+3 \cosh \left(\frac{U}{2 T}\right)\right)}\right\\}$$

The entropy $S = -\partial\Omega/\partial T$ at half filling goes from zero (the ground state is a singlet; the limit at
$U = 4t$) to $\log 16$, the sixteen states equally likely:

```mathematica
S = -D[Ω, T];
{Limit[S /. {μ -> 0, U -> 4 t}, T -> 0, Assumptions -> t > 0], Limit[S /. μ -> 0, T -> Infinity]}
```

$$\\{0,\log (16)\\}$$

With numbers, `GrandPotential[H, space, T, μ]` is $-T\log Z$ computed from the lowest level, without overflow at a low
temperature.

### The Green's function

`LehmannGreen[H, space, modes]` is the single-particle Green's function as a sum over the same levels, the Lehmann
representation, $G_{ab}(z)=\sum_{nm}(w_n+w_m)\thinspace \langle n|c_a|m\rangle\langle m|c^\dagger_b|n\rangle/(z-E_m+E_n)$, with $w_n$
the weight of a state and the energies those of $H-\mu N$ (`"ChemicalPotential" -> μ`); `"Temperature" -> T` sets the
temperature. It works in the grand-canonical ensemble on the whole Fock space: no sector is chosen by hand. At zero
temperature only the ground state of $H-\mu N$ has weight; it depends on $\mu$, and `"Assumptions"` say where $\mu$ is,
here inside the gap, where the ground state is the singlet with two electrons and $S^z=0$ (the sector $\\{N,S^z\\}$):

```mathematica
g = LehmannGreen[dimer, space, {c[1, SpinUp], c[2, SpinUp]}, "ChemicalPotential" -> μ,
  "Assumptions" -> t > 0 && U > 0 && Abs[μ] < Sqrt[16 t^2 + U^2]/2 - t];
First[g["GroundSectors"]]
```

$$\\{2,0\\}$$

`GreenMatrix[g, z]` is the matrix $G_{ab}(z)$ between the modes, here those of spin up (spin down gives the same block). In
the basis of the bonding and antibonding orbitals, $(c_1\pm c_2)/\sqrt2$, it is diagonal:

```mathematica
P = {{1, 1}, {1, -1}}/Sqrt[2];
MatrixForm[Simplify[P . GreenMatrix[g, z] . P, t > 0 && U > 0]]
```

```math
\left(
\begin{array}{cc}
 \frac{12 t-4 (\mu +z)}{12 t^2+8 t (\mu +z)+U^2-4 (\mu +z)^2} & 0 \\
 0 & -\frac{4 (\mu +3 t+z)}{12 t^2-8 t (\mu +z)+U^2-4 (\mu +z)^2} \\
\end{array}
\right)
```

The frequency enters as $z+\mu$: the poles, at $\pm(\frac{1}{2}\sqrt{16t^2+U^2} \pm t)-\mu$, are the energies of adding and
of removing an electron, measured from $\mu$. At a temperature every state of the Fock space has the weight
$e^{-(E_n-\mu N_n)/T}/Z$, and the transitions between excited states add poles. The matrix is still diagonal, each orbital
with $G(z)=\frac1Z\sum_p B_p/(z-\varepsilon_p)$, $B_p$ a sum of Boltzmann factors. The four poles of the bonding orbital,
with their $B_p$:

```mathematica
gT = LehmannGreen[dimer, space, {c[1, SpinUp], c[2, SpinUp]}, "Temperature" -> T, "ChemicalPotential" -> μ];
bonding = Select[Transpose[{gT["Poles"], Z (P . # . P)[[1, 1]] & /@ gT["Residues"]}], ! PossibleZeroQ[Last[#]] &];
MatrixForm[FullSimplify[bonding, T > 0 && t > 0 && U > 0]]
```

```math
\left(
\begin{array}{cc}
 -\mu -t-\frac{U}{2} & \frac{1}{2} e^{-\frac{t+U}{T}} \left(e^{\frac{2 \mu +t}{T}}+2 e^{t/T}+3 e^{\frac{2 \mu +U}{2 T}}\right) \left(e^{\frac{2 \mu +2 t+U}{2 T}}+1\right) \\
 -\mu -\frac{1}{2} \sqrt{16 t^2+U^2}+t & \frac{\left(\sqrt{16 t^2+U^2}+4 t\right) e^{-\frac{U-4 \mu }{2 T}} \left(\cosh \left(\frac{\sqrt{16 t^2+U^2}}{2 T}\right)+\cosh \left(\frac{t-\mu }{T}\right)\right)}{\sqrt{16 t^2+U^2}} \\
 -\mu +\frac{1}{2} \sqrt{16 t^2+U^2}+t & \frac{\left(\sqrt{16 t^2+U^2}-4 t\right) e^{-\frac{U-4 \mu }{2 T}} \left(\cosh \left(\frac{\sqrt{16 t^2+U^2}}{2 T}\right)+\cosh \left(\frac{t-\mu }{T}\right)\right)}{\sqrt{16 t^2+U^2}} \\
 \frac{1}{2} (-2 \mu -2 t+U) & \frac{1}{2} e^{-\frac{-\mu +t+U}{T}} \left(e^{\frac{\mu +t}{T}}+e^{\frac{U}{2 T}}\right) \left(3 e^{\frac{2 \mu +2 t+U}{2 T}}+2 e^{\frac{2 \mu }{T}}+1\right) \\
\end{array}
\right)
```

The antibonding orbital has the other four, those of the bonding orbital with $t\to-t$ (changing the sign of $c_2$ maps one
orbital onto the other).

The self-energy is simpler. A mode can be an orbital, and with $\Sigma_\pm=z\pm t-G_\pm^{-1}$, for the bonding and for the antibonding one at half filling:

```mathematica
orbitals = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2];
G = GreenMatrix[LehmannGreen[dimer, space, orbitals, "Assumptions" -> t > 0 && U > 0], z];
Factor[Simplify[{z + t, z - t} - 1/Diagonal[G]]]
```

$$\left\\{-\frac{U^2}{4 (3 t-z)},\frac{U^2}{4 (3 t+z)}\right\\}$$

A single pole each, at $3t$ for the bonding orbital, whose energy is $-t$, and at $-3t$ for the other. There the Green's function vanishes, between the two Hubbard bands, and the zeros disperse against the band: in a
Mott insulator they take the place of the Fermi surface ([Dzyaloshinskii, 2003](https://doi.org/10.1103/PhysRevB.68.085113)).

## With numbers

`LowestStates[H, k]` gives the `k` lowest energies and states of a matrix with numbers, dense or (on large sectors) by
the Lanczos and Arnoldi methods, and `StateToKet` writes them:

```mathematica
{energies, states} = LowestStates[FockMatrix[dimer /. {t -> 1, U -> 4}, sector], 1];
Chop[StateToKet[sector, First[states]]]
```

```text
-0.270598 Ket[{{0}, {↑↓}}] + 0.653281 Ket[{{↓}, {↑}}] - 0.653281 Ket[{{↑}, {↓}}] - 0.270598 Ket[{{↑↓}, {0}}]
```

## A Hubbard ring

Ten sites at half filling, a sector of 63 504 states. `LowestStates[H, sector, k]` takes the expression of the Hamiltonian; the spin correlations from site 1
alternate in sign:

```mathematica
ring[L_] := -Sum[PlusHC[cDag[i, s] ** c[Mod[i, L] + 1, s]], {i, L}, {s, $Spins}] + 4 Sum[DOp[i], {i, L}];
ringSector = FockSector[FockSpace[Range[10]], "N" -> 10, "Sz" -> 0];
{energies, states} = LowestStates[ring[10], ringSector, 1];
Table[FockExpectation[SdotS[1, 1 + d], First[states], ringSector], {d, 5}]
```

```text
{-0.322566, 0.103488, -0.107313, 0.0724331, -0.0859561}
```

Above `$FockDenseLimit` the ground state is found by the Lanczos recursion, and several states by Arnoldi, with degenerate multiplets complete. When $H$ conserves the number of
electrons of each spin, as here, the ground state does not need the matrix of $H$: a state is itself a matrix, with the configurations of the spins down on the rows and those of the
spins up on the columns, and each hopping acts on one side of it.

### Momentum

The translation $T$ by one site leaves the ring as it is, and its eigenstates have a momentum, $T\thinspace|\psi\rangle=e^{-ik}\thinspace|\psi\rangle$. With
`"Symmetries" -> {T -> λ}` a sector contains only the states that $T$ multiplies by $\lambda$; $T$ is given as a function from site to site. The number of states becomes ten times
smaller. The lowest energy at each momentum $k=2\pi n/10$, measured from the ground state:

```mathematica
next = Mod[#, 10] + 1 &;
momentum[n_] := FockSector[FockSpace[Range[10]], "N" -> 10, "Sz" -> 0, "Symmetries" -> {next -> E^(-2 Pi I n/10)}];
lowest = Table[First[First[LowestStates[ring[10], momentum[n], 1]]], {n, 0, 5}];
{momentum[0]["Dimension"], lowest - First[lowest]}
```

```text
{6352, {0., 0.766258, 1.3001, 1.41236, 1.05873, 0.399468}}
```

The energies rise from $k=0$ and fall again towards $k=\pi$: it is the arch of the spin excitations of a chain
([des Cloizeaux and Pearson, 1962](https://doi.org/10.1103/PhysRev.128.2131)). Other symmetries can be given together with the translation, such as a reflection, as long as a state
can have all the eigenvalues: a reflection reverses the momentum, and goes with $k=0$ and $k=\pi$ only. `FockExpectation`, `StateToKet`, `EntanglementEntropy` and the other
functions take a sector with symmetries as any other.

## The spectral function of a larger cluster

With a sector in place of the space, `LehmannGreen[H, sector, modes]` is the Green's function in the ground state of that sector.
It is found by the Lanczos recursion, from matrices on the sector and on its neighbours only, so that it reaches the clusters
where a ground state can be found. A mode may be a linear combination of the operators `c`: here the one with momentum $k$ on
a ring of eight sites, whose half-filled sector has 4900 states. `SpectralFunction[g, ω, η]` is $-\mathrm{Im}\thinspace\mathrm{Tr}\thinspace G(\omega+i\eta)/\pi$:

```mathematica
eight = FockSector[FockSpace[Range[8]], "N" -> 8, "Sz" -> 0];
mode[k_] := Sum[E^(-I k j) c[j, SpinUp], {j, 8}]/Sqrt[8];
bands = Table[LehmannGreen[N[ring[8] - 2 Sum[nTotOp[i], {i, 8}]], eight, {mode[k]}], {k, {0, Pi/2, Pi}}];
SpectralFunction[#, {-3., 0., 3.}, 0.2] & /@ bands
```

```text
{{0.171824, 0.0100051, 0.0071566}, {0.0213441, 0.0511804, 0.0213441}, {0.0071566, 0.0100051, 0.171824}}
```

At $k=0$ the weight is below the gap, at $k=\pi$ above it, at $k=\pi/2$ half and half. The number of steps of the recursion is
`"Steps"` (200): more of them for a smaller broadening. In a sector with a momentum $K$ the recursion runs among the states of momentum $K-k$ and $K+k$ alone.

### Momenta between those of the cluster

A ring of $L$ sites has only $L$ momenta. Any other is reached by twisted boundary conditions
([D. Poilblanc, Phys. Rev. B 44, 9562 (1991)](https://doi.org/10.1103/PhysRevB.44.9562)): with the phase $e^{ik}$ on every bond the mode with
zero momentum on the cluster has momentum $k$. The pole nearest to $\omega=0$ on each side, at $k=\pi/3$:

```mathematica
twisted[k_] := -Sum[PlusHC[E^(I k) cDag[i, s] ** c[Mod[i, 8] + 1, s]], {i, 8}, {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 8}];
g = LehmannGreen[N[twisted[Pi/3]], eight, {mode[0]}];
{Max[Select[g["Poles"], # < 0 &]], Min[Select[g["Poles"], # > 0 &]]}
```

```text
{-1.27879, 2.24635}
```

### The dynamical structure factor

`LehmannCorrelation[H, sector, {A}]` is the same for any operator $A$: its poles are the energies $E_n-E_0$ of the states that $A$ excites, and `SpectralFunction` gives
$\sum_n|\langle n|A|0\rangle|^2\thinspace\delta(\omega-E_n+E_0)$. For $A=S^z_q=\sum_je^{-iqj}S^z_j/\sqrt L$ it is the dynamical structure factor, which neutrons measure; `nTotOp` in place of `SzOp` gives the
response of the charge. On the ring of ten sites, at $q=2\pi n/10$, the lowest excitation of the spins and its share of the weight:

```mathematica
spin[n_] := Sum[E^(-2 Pi I n j/10) SzOp[j], {j, 10}]/Sqrt[10];
neutrons = Table[LehmannCorrelation[ring[10], momentum[0], {spin[n]}], {n, 5}];
Table[With[{i = First[Ordering[s["Poles"], 1]]}, {s["Poles"][[i]], s["Residues"][[i, 1, 1]]/Total[s["Residues"]][[1, 1]]}], {s, neutrons}]
```

```text
{{0.766258, 0.981108}, {1.3001, 0.956469}, {1.41236, 0.844232}, {1.05873, 0.752786}, {0.399468, 0.801575}}
```

The energies are those of the arch found above, and these states carry most of the weight at every momentum.

### In two dimensions: which clusters?

A periodic cluster of the square lattice is a square whose sides are two vectors of the lattice, $(a,b)$ and $(-b,a)$: it has $a^2+b^2$
sites and may be tilted with respect to the bonds. Not all are good at half filling:

| Sites | Sides | |
|---|---|---|
| 4 | (2, 0) | every bond is counted twice: the neighbours on the two sides are the same site |
| 8 | (2, 2) | |
| 9 | (3, 0) | an odd number of electrons, and a period of three sites: no antiferromagnetic order |
| 10 | (3, 1) | |
| 16 | (4, 0) | 1.7×10⁸ states, or 1.3×10⁶ with the symmetries of the square |

One begins with eight or ten sites. Ten are the easier ones to write: numbering the sites along a row, the
neighbours of the site $i$ are $i\pm1$ on its row and $i\pm3$ on its column, all modulo 10:

```mathematica
ten[{kx_, ky_}] := -Sum[PlusHC[E^(I kx) cDag[i, s] ** c[Mod[i + 1, 10], s] + E^(I ky) cDag[i, s] ** c[Mod[i + 3, 10], s]],
     {i, 0, 9}, {s, $Spins}] + 4 Sum[(nTotOp[i] - 1)^2, {i, 0, 9}];
half = FockSector[FockSpace[Range[0, 9]], "N" -> 10, "Sz" -> 0];
{half["Dimension"], First[First[LowestStates[ten[{0, 0}], half, 1]]]}
```

```text
{63504, -5.10409}
```

### Sixteen sites

The square of $4\times4$ sites has the 128 symmetries of the square lattice, sixteen translations with the eight rotations and reflections, and at half filling its ground state is even under all of
them. The sites are pairs of coordinates, and `Reverse` exchanges the two axes:

```mathematica
sites = Tuples[Range[0, 3], 2];
square = -Sum[PlusHC[cDag[Mod[r + d, 4], s] ** c[r, s]], {r, sites}, {d, {{1, 0}, {0, 1}}}, {s, $Spins}] +
   4 Sum[(nTotOp[r] - 1)^2, {r, sites}];
even = {(Mod[# + {1, 0}, 4] &) -> 1, (Mod[# + {0, 1}, 4] &) -> 1, ({#[[1]], Mod[-#[[2]], 4]} &) -> 1, Reverse -> 1};
sixteen = FockSector[FockSpace[sites], "N" -> 16, "Sz" -> 0, "Symmetries" -> even];
{{energy}, {state}} = LowestStates[square, sixteen, 1];
{sixteen["Dimension"], energy, Table[FockExpectation[SdotS[{0, 0}, r], state], {r, {{1, 0}, {1, 1}, {2, 1}, {2, 2}}}]}
```

```text
{1297076, -8.46888, {-0.285258, 0.175827, -0.186643, 0.162877}}
```

The spins are ordered as on a chessboard, up to the farthest site. A sector with more than `$FockMatrixLimit` states, before its symmetries, is not listed, and its ground state is a `FockState`: a matrix,
as above, with one column for each set of equivalent configurations. `LehmannGreen[H, sector, modes]` works in the same way, for modes with one spin: the spectral function at the opening of the
[website](https://n4sd4q.github.io/FermiWick/) is that of this cluster, with a hopping along the diagonals and twisted boundary conditions.

With coordinates as sites, `DOp[{1, 2}]` and the projectors of [Gutzwiller projectors](Gutzwiller-Projectors.md) read the list as the two sites 1 and 2; `nTotOp`, `SzOp`, `SdotS` and `c` read it as one site.

## A spin model, in its own space

With one fermion on every site (`"Counts"`), the sector is the space of the spins, and `SdotS` is the Heisenberg
exchange. The ring of ten spins, whose energy per site tends to $\frac14-\ln 2$ for long rings:

```mathematica
spins = FockSector[FockSpace[Range[10]], "Sz" -> 0, "Counts" -> Table[{{c[i, SpinUp], c[i, SpinDown]}, 1}, {i, 10}]];
{spins["Dimension"], First[First[LowestStates[FockMatrix[Sum[SdotS[i, Mod[i, 10] + 1], {i, 10}], spins], 1]]]}
```

```text
{252, -4.51545}
```

## Ferromagnetism on a plaquette

Three electrons on a square of four sites: one hole in a half-filled band. At infinite repulsion the ground state has the largest spin, by the theorem of
[Nagaoka (1966)](https://doi.org/10.1103/PhysRev.147.392); at finite $U$ there is a critical value, and four quantum dots have shown it
([Dehollain et al., 2020](https://doi.org/10.1038/s41586-020-2051-0)). In the state of spin 3/2 the electrons do not interact, and the energy is $-2t$. The states of spin 1/2 reach that energy where the determinant of
$H+2t$ on them vanishes; adding $\mathbf S^2-\frac34$ leaves these states as they are and moves the others away.

```mathematica
plaquette = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}] + U Sum[DOp[i], {i, 4}];
three = FockSector[FockSpace[Range[4]], "N" -> 3, "Sz" -> 1/2];
Factor[Det[Normal[FockMatrix[plaquette + 2, three] + SpinSquared[three] - 3/4 IdentityMatrix[three["Dimension"]]]]]
```

$$4725 U^5 (U+2)^2 (U+4) \left(U^2-16 U-48\right)^2$$

The only positive root is $U_c=(8+4\sqrt7)\thinspace t\simeq18.6\thinspace t$. The spin of the ground state on the two sides of it, as $S(S+1)$:

```mathematica
spin[u_] := With[{v = LowestStates[N[FockMatrix[plaquette /. U -> u, three]], 1][[2, 1]]}, v . SpinSquared[three] . v];
Round[{spin[18], spin[19]}, 0.0001]
```

```text
{0.75, 3.75}
```

## Entanglement

`EntanglementEntropy[v, sector, sites]` is the von Neumann entropy of some sites in the state `v`, from their `ReducedDensityMatrix`, with the signs that come from the fermions of the other sites. As $U$ grows, the entropy of one site of the
Hubbard ring at half filling goes from $\log4$, four equally likely states, to $\log2$, the two states of a spin:

```mathematica
hubbardRing[U_] := -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 6}];
six = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0];
entropy[U_] := EntanglementEntropy[LowestStates[FockMatrix[N[hubbardRing[U]], six], 1][[2, 1]], six, {1}];
Round[{entropy[0], entropy[4], entropy[100], Log[4.], Log[2.]}, 0.0001]
```

```text
{1.3863, 1.2227, 0.698, 1.3863, 0.6931}
```

## Pauli strings

`ToPauliStrings` writes an operator with the Pauli matrices of the Jordan–Wigner transformation, one for each mode of the space, as one does to put it on a quantum computer; `FromPauliStrings` is the inverse, and turns a spin chain into
fermions. The hopping and the repulsion of a Hubbard dimer:

```mathematica
ToPauliStrings[-t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U DOp[1], FockSpace[{1, 2}]] // InputForm
```

```text
<|"IIII" -> U/4, "IXZX" -> -1/2*t, "IYZY" -> -1/2*t, "IZII" -> -1/4*U, "XZXI" -> -1/2*t, "YZYI" -> -1/2*t, "ZIII" -> -1/4*U, "ZZII" -> U/4|>
```

A molecule is written in the same way from its integrals. This is hydrogen near its equilibrium distance, in the two orbitals of the minimal basis STO-3G, bonding and antibonding, with the integrals of
[Seeley, Richard and Love (2012)](https://doi.org/10.1063/1.4768229) in hartree. The energy of Hartree–Fock is an expectation value by Wick's theorem, in the state with two electrons in the first orbital; the exact one is the lowest eigenvalue.

```mathematica
energy = {-1.252477, -0.475934}; coulomb = {{0.674493, 0.663472}, {0.663472, 0.697397}}; exchange = 0.181287; nuclei = 0.713776;
molecule = nuclei + Sum[energy[[a]] nTotOp[a] + coulomb[[a, a]] DOp[a], {a, 2}] +
   (coulomb[[1, 2]] - exchange/2) nTotOp[1] ** nTotOp[2] - 2 exchange SdotS[1, 2] + exchange PlusHC[Bdag[1] ** B[2]];
hartreeFock = GaussianState[{{cDag[i_, s_], c[j_, r_]} :> If[i === j === 1, KroneckerDelta[s, r], 0]}];
electrons = FockSector[FockSpace[{1, 2}], "N" -> 2];
Round[{WickVEV[molecule, hartreeFock], First[First[LowestStates[FockMatrix[molecule, electrons], 1]]], Length[ToPauliStrings[molecule, FockSpace[{1, 2}]]]}, 0.0001]
```

```text
{-1.1167, -1.1373, 15.}
```

The last number is that of the Pauli strings of the Hamiltonian, on four qubits.

## Thermodynamics and the Green's function, with numbers

With numbers the same functions work on larger clusters; at a temperature every sector is diagonalised in full. The
ring of four sites above (256 states) at $T = t/2$, with the chemical potential $U/2 = 2$ of half filling for its form
of the interaction: the grand potential, and the number of poles of the local Green's function:

```mathematica
g4 = LehmannGreen[ring[4], FockSpace[Range[4]], {c[1, SpinUp]}, "Temperature" -> 1/2, "ChemicalPotential" -> 2];
{g4["GrandPotential"], GrandPotential[ring[4], FockSpace[Range[4]], 1/2, 2], Length[g4["Poles"]]}
```

```text
{-10.8025, -10.8025, 165}
```

At zero temperature only the ground multiplet has weight, and the poles are the excitation energies:

```mathematica
Sort[LehmannGreen[dimer /. {t -> 1, U -> 4}, FockSpace[{1, 2}], {c[1, SpinUp]}]["Poles"]]
```

```text
{-3.82843, -1.82843, 1.82843, 3.82843}
```

## Checking a symbolic result

The ground state of free fermions is Gaussian, so Wick's theorem must be exact there: the hopping amplitude of the free
ring of six sites, read from its exact ground state, and the exchange of a bond by Wick's theorem with it, against the
exact value.

```mathematica
freeSector = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0];
free = First[Last[LowestStates[FockMatrix[ring[6] /. DOp[_] -> 0, freeSector], 1]]];
chi = FockExpectation[cDag[1, SpinUp] ** c[2, SpinUp], free, freeSector];
{WickVEV[SdotS[1, 2], SpinSingletState[]] /. χ[1, 2] -> chi, FockExpectation[SdotS[1, 2], free, freeSector]}
```

```text
{-0.166667, -0.166667}
```