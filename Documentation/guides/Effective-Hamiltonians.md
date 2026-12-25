The Schrieffer–Wolff transformation decouples a low-energy subspace, whose states have the same energy in the large part of the Hamiltonian, from the states at higher energy, order by order in the rest of it. In a Mott insulator the subspace
has one electron per site, and the effective Hamiltonian acts on the spins: `SchriefferWolff[H, U, n]` gives it from that of the electrons, to order $n$ in the hopping. Other subspaces,
for an impurity, a doped system or several orbitals, are given by a projector or by a sector of the Fock space. Every block on this page runs after

```mathematica
Needs["FermiWick`"]
```

## From Hubbard to Heisenberg

The Hubbard model on two sites, with the interaction in the form symmetric about half filling, to second order in $t$:

```mathematica
hopping[bonds_] := -t Sum[PlusHC[cDag[b[[1]], s] ** c[b[[2]], s]], {b, bonds}, {s, $Spins}];
repulsion[L_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, L}];
SchriefferWolff[hopping[{{1, 2}}] + repulsion[2], U, 2]
```

$$\frac{4 t^2 \mathbf S_{1}\cdot\mathbf S_{2}}{U}-\frac{t^2}{U}$$

This is the superexchange, $J=4t^2/U$. The higher orders correct it, and with `{n}` one gets the term of order $n$ alone:

```mathematica
Table[SchriefferWolff[hopping[{{1, 2}}] + repulsion[2], U, {n}], {n, {4, 6}}]
```

$$\left\\{\frac{4 t^4}{U^3}-\frac{16 t^4 \mathbf S_{1}\cdot\mathbf S_{2}}{U^3},\frac{128 t^6 \mathbf S_{1}\cdot\mathbf S_{2}}{U^5}-\frac{32 t^6}{U^5}\right\\}$$

They are the terms of the series of $J=\frac12\left(\sqrt{U^2+16t^2}-U\right)$, the difference between the energies of the triplet and
of the singlet.

## The ring exchange on a square

On four sites around a square the fourth order also couples the spins along the diagonals, and all the four spins together, by
the electrons that go around the square:

```mathematica
square = hopping[{{1, 2}, {2, 3}, {3, 4}, {4, 1}}] + repulsion[4];
SchriefferWolff[square, U, 4]
```

```math
-\frac{80 t^4 (\mathbf S_{1}\cdot\mathbf S_{3})(\mathbf S_{2}\cdot\mathbf S_{4})}{U^3}+\frac{80 t^4 ((\mathbf S_{1}\cdot\mathbf S_{2})(\mathbf S_{3}\cdot\mathbf S_{4})+(\mathbf S_{1}\cdot\mathbf S_{4})(\mathbf S_{2}\cdot\mathbf S_{3}))}{U^3}+\frac{4 t^4 (\mathbf S_{1}\cdot\mathbf S_{3}+\mathbf S_{2}\cdot\mathbf S_{4})}{U^3}+(\mathbf S_{1}\cdot\mathbf S_{2}+\mathbf S_{1}\cdot\mathbf S_{4}+\mathbf S_{2}\cdot\mathbf S_{3}+\mathbf S_{3}\cdot\mathbf S_{4}) \left(\frac{4 t^2}{U}-\frac{20 t^4}{U^3}\right)+\frac{13 t^4}{U^3}-\frac{4 t^2}{U}
```

The function works on a finite cluster, but the couplings of a lattice can be read from it: at order $n$ the coupling between
some spins comes from the clusters of at most $n$ bonds that join them. On the square lattice every bond belongs to two squares.
In a ladder of six sites this is true of the rung in the middle, and its exchange is that of the lattice:

```mathematica
ladder = hopping[{{1, 2}, {2, 3}, {4, 5}, {5, 6}, {1, 4}, {2, 5}, {3, 6}}] + repulsion[6];
Coefficient[Expand[SchriefferWolff[ladder, U, 4]], SdotS[2, 5]]
```

$$\frac{4 t^2}{U}-\frac{24 t^4}{U^3}$$

## A magnetic flux

A flux $\Phi$ through a triangle breaks time reversal, and at third order the scalar chirality of the three spins appears
([Sen and Chitra, 1995](https://doi.org/10.1103/PhysRevB.51.1922)):

```mathematica
triangle = -t Sum[PlusHC[E^(I Φ/3) cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] + repulsion[3];
SchriefferWolff[triangle, U, {3}]
```

$$\frac{24 t^3 \mathbf S_{1}\cdot(\mathbf S_{2}\times\mathbf S_{3}) \sin (\Phi )}{U^2}$$

On the kagome lattice this coupling turns the Mott insulator into a chiral spin liquid ([Bauer et al., 2014](https://doi.org/10.1038/ncomms6137)).

## Without the symmetry under spin rotations

When the hopping depends on the spin, or there is a field, the result is written with the components of the spins. Two different
hopping amplitudes give an anisotropic exchange:

```mathematica
SchriefferWolff[-Sum[PlusHC[If[s === SpinUp, t1, t2] cDag[1, s] ** c[2, s]], {s, $Spins}] + repulsion[2], U, 2]
```

$$\frac{2 \text{t1} \text{t2} (S^-_{1}S^+_{2}+S^+_{1}S^-_{2})}{U}+S^z_{1}S^z_{2} \left(\frac{2 \text{t1}^2}{U}+\frac{2 \text{t2}^2}{U}\right)-\frac{\text{t1}^2}{2 U}-\frac{\text{t2}^2}{2 U}$$

## From Anderson to Kondo

The transformation was introduced for a magnetic impurity (J. R. Schrieffer and P. A. Wolff, Phys. Rev. 149, 491 (1966)).
In general there are a large part $H_0$, a perturbation $V$, and the states at low energy, which one chooses with a projector:
`SchriefferWolff[{H0, V}, P, n]`. In the Anderson model $H_0$ is the level $\epsilon$ of the impurity `d` with its repulsion
$U$, $V$ the hybridisation $w$ with the site `0` of the metal, and $P$ keeps one electron on the impurity:

```mathematica
H0 = ε nTotOp["d"] + U DOp["d"];
V = w Sum[PlusHC[cDag["d", s] ** c[0, s]], {s, $Spins}];
kondo = SchriefferWolff[{H0, V}, SingleOccupationProjector["d"], 2]
```

$$\mathbf S_{0}\cdot\mathbf S_{\text{d}} \left(\frac{2 w^2}{\varepsilon +U}-\frac{2 w^2}{\varepsilon }\right)+\varepsilon +n_{0} \left(-\frac{w^2}{2 (\varepsilon +U)}-\frac{w^2}{2 \varepsilon }\right)+\frac{w^2}{\varepsilon }$$

The spin of the impurity and that of the electrons on the site `0` are coupled by
$J=2w^2\left(\frac{1}{U+\epsilon}-\frac{1}{\epsilon}\right)$, antiferromagnetic for $-U \lt \epsilon \lt 0$, and the electrons feel
a potential, which vanishes at the symmetric point $\epsilon=-U/2$.

## The exchange through an oxygen

Two copper ions with a hole each, and between them an oxygen whose level lies higher by the charge-transfer energy $\Delta$. The states at low energy have one hole on every copper and none on the
oxygen; the exchange comes at fourth order in the hopping ([Zaanen and Sawatzky, 1987](https://doi.org/10.1139/p87-201)):

```mathematica
ions = Ud (DOp[1] + DOp[2]) + Δ nTotOp["p"] + Up DOp["p"];
bonds = t Sum[PlusHC[cDag[i, s] ** c["p", s]], {i, 2}, {s, $Spins}];
copper = SingleOccupationProjector[1, 2] ** EmptyProjector["p"];
Coefficient[SchriefferWolff[{ions, bonds}, copper, 4], SdotS[1, 2]]
```

$$\frac{4 t^4}{\Delta ^2 \text{Ud}}+\frac{8 t^4}{\Delta ^2 (2 \Delta +\text{Up})}$$

In the first term a hole reaches the other copper, as in the Hubbard model with the hopping $t^2/\Delta$; in the second the two holes meet on the oxygen. The second prevails for $\Delta+U_p/2\lt U_d$, in the
charge-transfer insulators.

## Two sites with different energies

In the first form every term without $U$ is a perturbation, the energies of the sites too: at second order they do not
appear in the exchange. When their difference $\Delta$ is not small with respect to $U$ it belongs to the large part
(here $|\Delta| \lt U$):

```mathematica
levels = Δ/2 (nTotOp[1] - nTotOp[2]) + U (DOp[1] + DOp[2]);
single = SingleOccupationProjector[1] ** SingleOccupationProjector[2];
exchange = SchriefferWolff[{levels, hopping[{{1, 2}}]}, single, 2];
Together[Coefficient[Expand[exchange], SdotS[1, 2]]]
```

$$\frac{4 t^2 U}{(U-\Delta ) (\Delta +U)}$$

## Away from half filling: the t–J model

With a projector on the states without doubly occupied sites the electrons can move. For two sites:

```mathematica
P = (1 - DOp[1]) ** (1 - DOp[2]);
SchriefferWolff[{U (DOp[1] + DOp[2]), hopping[{{1, 2}}]}, P, 2]
```

$$-t (c^\dagger_{1\downarrow}c_{2\downarrow}+c^\dagger_{2\downarrow}c_{1\downarrow}+c^\dagger_{1\uparrow}c_{2\uparrow}+c^\dagger_{2\uparrow}c_{1\uparrow})+\frac{4 t^2 \mathbf S_{1}\cdot\mathbf S_{2}}{U}-\frac{t^2 n_{1}n_{2}}{U}$$

This is the $t$–$J$ model, with $J=4t^2/U$, on the states that $P$ selects. On three sites the second order also moves an
electron over two sites, past the one in the middle, with or without a flip of its spin.

`"Matrix" -> True` gives, in place of the operators, the matrix between the states chosen and their occupations. In the Kondo
problem above the states are eight, with the occupations $(n_{0\uparrow},n_{0\downarrow},n_{d\uparrow},n_{d\downarrow})$:

```mathematica
Last[SchriefferWolff[{H0, V}, SingleOccupationProjector["d"], 2, "Matrix" -> True]]
```

```text
{{0, 0, 0, 1}, {0, 0, 1, 0}, {0, 1, 0, 1}, {0, 1, 1, 0}, {1, 0, 0, 1}, {1, 0, 1, 0}, {1, 1, 0, 1}, {1, 1, 1, 0}}
```

## Orbitals and flavours

The states at low energy can be given as a sector of a Fock space in place of a projector. The operators may have no spin, any number of flavours, or orbitals. Two atoms with three flavours, one on each site, are coupled by the
exchange of the flavours, $\frac{2t^2}U(P_{12}-1)$, whose matrix has the eigenvalue $-4t^2/U$ for the three antisymmetric states and zero for the six symmetric ones:

```mathematica
number[i_] := Sum[cDag[i, f] ** c[i, f], {f, 3}];
atoms = {U/2 Sum[number[i] ** (number[i] - 1), {i, 2}], -t Sum[PlusHC[cDag[1, f] ** c[2, f]], {f, 3}]};
one = FockSector[FockSpace[{1, 2}, "Spins" -> {1, 2, 3}], "Counts" -> Table[{Table[c[i, f], {f, 3}], 1}, {i, 2}]];
Eigenvalues[First[SchriefferWolff[atoms, one, 2, "Matrix" -> True]]]
```

$$\left\\{-\frac{4 t^2}{U},-\frac{4 t^2}{U},-\frac{4 t^2}{U},0,0,0,0,0,0\right\\}$$

Without `"Matrix" -> True` the result is written with the operators $c^\dagger_{if}c_{ig}$. The front page of the [website](https://n4sd4q.github.io/FermiWick/#kitaev-exchange-from-spin-orbit-coupling) has the exchange between two
ions with spin–orbit coupling, from the $t_{2g}$ orbitals to the couplings $J$, $K$ and $\Gamma$ of the honeycomb iridates.

## What is computed

$H=H_0+V$, where $H_0$ is diagonal in the occupations. $P$ projects on the states chosen, which have the same energy in $H_0$: by default those of the lowest level of the
terms proportional to $U$, with one electron per site (`"N" -> n` for another number). The canonical transformation $e^{S}$, with $S$ anti-Hermitian and without elements inside $P$ or inside its complement,
decouples the two spaces, and

```math
H_{\rm eff}=P\,e^{S}\,H\,e^{-S}\,P .
```

The package does not build $S$. It solves the equation of Bloch for the wave operator order by order in $V$, in exact arithmetic,
and takes the Hermitian form of the result, which is the same operator (S. Bravyi, D. P. DiVincenzo and D. Loss,
[Ann. Phys. 326, 2793 (2011)](https://arxiv.org/abs/1105.0675)). The matrix that comes out is then written with products of
$\mathbf S_i\cdot\mathbf S_j$, or of the local operators of each site. In the tests it is compared with the transformation computed from the exact eigenstates: the difference is of
the order that follows the last one kept. The expansion in $t/U$ of the Hubbard model is that of A. H. MacDonald, S. M. Girvin and
D. Yoshioka, Phys. Rev. B 37, 9753 (1988).

- The coefficients are exact, numbers or real symbols, and in the first form $H$ is of first degree in $U$. Give their values to the symbols afterwards.
- The large part must be diagonal in the occupations: the energy of a level, the repulsion on a site or between sites. An exchange
  between orbitals (Hund's coupling) is not: it goes in the perturbation.
- The cost grows with the number of states of the cluster: with the symmetry under spin rotations six sites have 20 states at low energy
  and 380 above them, eight have 70 and 4830.