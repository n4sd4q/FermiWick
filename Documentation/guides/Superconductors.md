Pairing, Bogoliubov–de Gennes matrices, Majorana modes, self-consistent states. Every block on this page runs after

```mathematica
Needs["FermiWick`"]
```

## The state of a quadratic Hamiltonian

A quadratic Hamiltonian, with or without pairing, is typed with its operators. Two dots without spin, joined by a hopping $t$ and by a pairing $\Delta$, are the shortest
Kitaev chain:

```mathematica
dots = ε (cDag[1] ** c[1] + cDag[2] ** c[2]) + PlusHC[t cDag[1] ** c[2] + Δ cDag[1] ** cDag[2]];
BdGMatrix[dots]
```

```math
\left(
\begin{array}{cccc}
 \varepsilon  & t & 0 & \Delta  \\
 t & \varepsilon  & -\Delta  & 0 \\
 0 & -\Delta  & -\varepsilon  & -t \\
 \Delta  & 0 & -t & -\varepsilon  \\
\end{array}
\right)
```

This is the matrix $M$ of $h=\frac12\Psi^\dagger M\Psi+$ constant, with $\Psi=(c_1,c_2,c_1^\dagger,c_2^\dagger)$; the modes can be given in any order as a second argument. Its
eigenvalues are the energies of the quasiparticles, in pairs of opposite sign:

```mathematica
Simplify[Eigenvalues[BdGMatrix[dots] /. {ε -> 0, Δ -> t}]]
```

$$\\{-2 t,2 t,0,0\\}$$

At $\varepsilon=0$ and $\Delta=t$ two of them vanish: the operators $c_1+c_1^\dagger$ and $c_2-c_2^\dagger$, one on each dot, commute with the Hamiltonian
([Leijnse and Flensberg, 2012](https://doi.org/10.1103/PhysRevB.86.134528)):

```mathematica
OperatorCommutator[dots /. {ε -> 0, Δ -> t}, #] & /@ {c[1] + cDag[1], c[2] - cDag[2]}
```

$$\\{0,0\\}$$

With numbers in place of the symbols, `GaussianState[h]` is the ground state, or the thermal state at `"Temperature" -> T`. It is a state like those of
[Declaring a state](Declaring-a-State.md): `WickVEV` and `MeanField` accept it, with operators of any length. A mode of zero energy is half filled, which is the average over the two ground
states.

```mathematica
state = GaussianState[dots /. {ε -> 1., t -> 1., Δ -> 1/2}];
Round[{WickVEV[cDag[1] ** c[1], state], WickVEV[c[1] ** c[2], state], WickVEV[cDag[1] ** c[1] ** cDag[2] ** c[2], state]}, 0.0001]
```

```text
{0.0528, 0.2236, 0.0528}
```

## A wire with Majorana modes

A superconducting wire with spin–orbit coupling, in a field $B$ along the wire. The matrix is built once, with
the field as a symbol.

```mathematica
wire = Sum[PlusHC[-Sum[cDag[i, s] ** c[i + 1, s], {s, $Spins}] +
      1/2 (cDag[i, SpinUp] ** c[i + 1, SpinDown] - cDag[i, SpinDown] ** c[i + 1, SpinUp])], {i, 59}] +
   Sum[1.7 nTotOp[i] + 2 B SzOp[i] + 0.4 PlusHC[Bdag[i]], {i, 60}];
M = BdGMatrix[wire];
lowest[field_] := Round[Sort[Abs[Eigenvalues[M /. B -> field]]][[{1, 3}]], 0.001];
lowest /@ {0.2, 0.8}
```

```text
{{0.294, 0.294}, {0., 0.305}}
```

At the smaller field the lowest energy is the gap; at the larger one there is a level at zero, with the gap above it. The transition is at $B^2=\mu^2+\Delta^2$, with $\Delta=0.4$ the pairing and $\mu=2-1.7=0.3$ the
chemical potential measured from the energy at $k=0$, where the gap closes: here $B=0.5$.

## An interacting chain

A Hamiltonian with pairing and with an interaction is a matrix like any other, on the whole Fock space. For the Kitaev chain with hopping $t$, pairing $\Delta$, the interaction
$W(2n_j-1)(2n_{j+1}-1)$ between neighbours and the term $-\frac{\mu}{2}(2n_j-1)$ on every site, [Katsura, Schuricht and Takahashi (2015)](https://doi.org/10.1103/PhysRevB.92.115137) found a chemical potential, $\mu=4\sqrt{W^2+tW+(t^2-\Delta^2)/4}$ (half of it on the two ends), at which a finite chain has two ground states of exactly the same
energy, $-(L-1)(t+W)$, with an even and an odd number of electrons:

```mathematica
h[j_] := 2 cDag[j] ** c[j] - 1;
kitaev[L_, μ_] := Sum[PlusHC[-cDag[j] ** c[j + 1] + c[j] ** c[j + 1]/2] + h[j] ** h[j + 1]/2, {j, L - 1}] - μ/2 (Sum[h[j], {j, L}] - (h[1] + h[L])/2);
special = 4 Sqrt[1/4 + 1/2 + (1 - 1/4)/4];                        (* t = 1, Δ = 1/2, W = 1/2 *)
levels[μ_] := Round[Take[Sort[Re[Eigenvalues[N[Normal[FockMatrix[kitaev[6, μ], FockSpace[Range[6], "Spins" -> None]]]]]]], 3], 0.0001];
levels /@ {special, special + 1/2}
```

```text
{{-7.5, -7.5, -7.149}, {-8.6636, -8.3082, -8.0434}}
```

Away from that point the two energies are split. In the topological phase the splitting vanishes with the length of the chain; at the larger $\mu$ of the example the chain has already left this phase, and the two
energies stay apart at any length.

## The self-consistent mean field

`SelfConsistentState[H, h]` solves the Hartree–Fock–Bogoliubov equations of an interacting Hamiltonian on a finite cluster. The quadratic Hamiltonian $h$ gives the first guess, and with it the symmetry that is
broken: here a staggered field, for the antiferromagnet of the Hubbard dimer. The magnetisation is $\sqrt{1/4-t^2/U^2}$.

```mathematica
dimer = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 4/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
antiferromagnet = SelfConsistentState[dimer, SzOp[1] - SzOp[2]];
Round[{WickVEV[SzOp[2], antiferromagnet], Sqrt[1/4 - 1/16.]}, 0.0001]
```

```text
{0.433, 0.433}
```

With an attractive interaction and a pairing for $h$ the same call gives the superconductor. The chemical potential is a term of the Hamiltonian, $-\mu\sum_in_i$; at half filling, with the interaction written
$\frac U2\sum_i(n_i-1)^2$, it is zero.

## A junction through a quantum dot

The perturbation of `SchriefferWolff` need not conserve the number of electrons. Two superconductors are coupled through a quantum dot with a strong repulsion, each reduced to one quasiparticle level at the gap $\Delta$. At
fourth order in the tunnelling $w$ the energy depends on the phase difference $\varphi$. The coefficient of $\cos\varphi$, with a spin on the dot (level $\epsilon\lt0$) and with an empty dot ($\epsilon\gt0$), for a
large repulsion:

```mathematica
s[i_, SpinUp] := (c[i, SpinUp] + cDag[i, SpinDown])/Sqrt[2];
s[i_, SpinDown] := (c[i, SpinDown] - cDag[i, SpinUp])/Sqrt[2];
H0 = Δ (nTotOp[1] + nTotOp[2]) + ϵ nTotOp["d"] + U DOp["d"];
V = w Sum[PlusHC[E^(I φ/4 If[i == 1, 1, -1]) cDag["d", r] ** s[i, r]], {i, 2}, {r, $Spins}];
spin = SingleOccupationProjector["d"] ** EmptyProjector[1, 2]; empty = EmptyProjector["d", 1, 2];
coupling[P_] := Coefficient[Expand[TrigReduce[ExpToTrig[SchriefferWolff[{H0, V}, P, {4}]]]], Cos[φ]];
Factor[Limit[{coupling[spin], coupling[empty]}, U -> Infinity]]
```

$$\left\\{\frac{w^4}{4 \Delta  (\Delta -\epsilon )^2},-\frac{w^4}{2 \Delta  (\Delta +\epsilon )^2}\right\\}$$

If the dot holds a spin, the electrons of a pair cross it in the opposite order: the coupling is reversed, and half as large ([Spivak and Kivelson, 1991](https://doi.org/10.1103/PhysRevB.43.3740)). The ground state
then has $\varphi=\pi$, as observed with quantum dots in nanowires ([van Dam et al., 2006](https://doi.org/10.1038/nature05018)).

## Green's functions

`LehmannGreen` needs a Hamiltonian that conserves the number of electrons. With a pairing term one can diagonalise `FockMatrix[H, space]` on the whole Fock space; and when $S^z$ is conserved, the particle–hole
transformation of the down spins turns the pairing into a hopping, for which `LehmannGreen` works.