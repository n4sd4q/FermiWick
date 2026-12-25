On a small cluster everything follows from the levels and from the matrix elements between them, without approximations: the quantities that a thermometer, a magnet or a voltage measure are sums over the
states. This page has the functions that do these sums, for any Hamiltonian that conserves the number of electrons. How to build the spaces and the matrices is in
[Exact diagonalisation](Exact-Diagonalisation.md).

```mathematica
hubbard[L_, U_] := -Sum[PlusHC[cDag[Mod[i, L] + 1, s] ** c[i, s]], {i, L}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, L}];
six = FockSpace[Range[6]];
```

## Specific heat, entropy, compressibility

`Thermodynamics[H, space, T, μ]` gives the grand potential, the number of particles, the energy, the entropy, the heat capacity at a constant number of particles, the compressibility $\partial N/\partial\mu$ and
the spin susceptibility. They come from the levels and from their fluctuations, for instance $\partial N/\partial\mu=\langle(N-\langle N\rangle)^2\rangle/T$, so that nothing is differentiated numerically. The temperature can be a list, and
$\mu$ is zero if it is left out, which is half filling when the interaction is written as above.

At strong coupling the spins and the charges of the Hubbard model freeze at two different scales, the exchange $J\simeq4t^2/U$ and the repulsion $U$, and the specific heat has two maxima
([Shiba and Pincus, 1972](https://doi.org/10.1103/PhysRevB.5.1966)). For a ring of six sites with $U=8t$, per site:

```mathematica
temperatures = {0.05, 0.1, 0.2, 0.3, 0.6, 1, 1.6, 3, 6};
levels = Thermodynamics[hubbard[6, 8], six, temperatures];
Transpose[{temperatures, Round[levels["HeatCapacity"]/6, 0.001], Round[levels["Entropy"]/6, 0.001]}]
```

```text
{{0.05, 0.023, 0.004}, {0.1, 0.213, 0.073}, {0.2, 0.422, 0.31}, {0.3, 0.35, 0.47}, {0.6, 0.226, 0.656}, {1, 0.306, 0.788}, {1.6, 0.388, 0.954}, {3, 0.3, 1.182}, {6, 0.117, 1.323}}
```

Between the two maxima the entropy is close to $\log2=0.693$ per site: the charges are frozen, and the spins are free. At high temperature it tends to $\log4$.

With symbols the results are in closed form. The Hubbard atom has two doublets and no exchange, and its spin susceptibility follows Curie's law $1/4T$ when $U\gg T$:

```mathematica
FullSimplify[Thermodynamics[U/2 (nTotOp[1] - 1)^2, FockSpace[{1}], T]["SpinSusceptibility"]]
```

$$\frac{1}{4 T e^{-\frac{U}{2 T}}+4 T}$$

A plateau in $N(\mu)$ is a gap for the charge. At $T=0.05t$, on the ring of six sites, the compressibility vanishes at half filling, and the number of electrons changes only when $\mu$ reaches the edge of the Hubbard band:

```mathematica
Table[With[{q = Thermodynamics[hubbard[6, 8], six, 0.05, μ]}, {μ, Round[q["ParticleNumber"], 0.001], Round[q["Compressibility"], 0.001]}], {μ, 0, 4, 1}]
```

```text
{{0, 6., 0.}, {1, 6., 0.}, {2, 6., 0.}, {3, 7.029, 0.573}, {4, 8.083, 1.517}}
```

`ThermalExpectation[operators, H, space, T, μ]` is the average of any operator. The double occupancy of a site and the correlation of two neighbouring spins, at low and at high temperature:

```mathematica
Round[ThermalExpectation[{DOp[1], SdotS[1, 2]}, hubbard[6, 8], six, {0.05, 1}], 0.0001]
```

```text
{{0.0391, -0.4183}, {0.0326, -0.0747}}
```

## Linear response

Add to $H$ a small field coupled to an operator $B$: the average of $A^\dagger$ changes by the response function

$$\chi_{AB}(i\omega)=-\int_0^{1/T}d\tau\thinspace e^{i\omega\tau}\thinspace\langle T_\tau\thinspace A^\dagger(\tau)\thinspace B(0)\rangle_c=\sum_{nm}\frac{w_n-w_m}{i\omega-(E_m-E_n)}\thinspace\langle m|A|n\rangle^{\ast}\langle m|B|n\rangle\thinspace,$$

with $w_n$ the thermal weights. `LehmannResponse[H, space, {A, B, ...}, "Temperature" -> T]` finds the poles and the residues, in the form of `LehmannGreen`: `GreenMatrix` evaluates it at a frequency, and `SpectralFunction` gives its
imaginary part, $-\mathrm{Im}\thinspace\chi/\pi$, what is absorbed at the frequency $\omega$. The entry `"Static"` is the response to a constant field, in thermal equilibrium. For a conserved quantity it is all that there is, and it is minus the
compressibility, or minus the spin susceptibility.

The operators choose the experiment: with $A=\sum_ie^{-iqr_i}n_i/\sqrt L$ the response is that of the density, the Lindhard function when there is no interaction; with $S^z_i$ in place of $n_i$ it is the spin susceptibility. The static
spin susceptibility of the ring at $q=\pi$ grows on cooling, and the one at $q=0$ goes to zero below the gap of the spins:

```mathematica
spin[q_] := Sum[E^(-I q i) SzOp[i], {i, 6}]/Sqrt[6];
Table[{T, Round[-Re[Diagonal[LehmannResponse[hubbard[6, 8], six, {spin[Pi], spin[0]}, "Temperature" -> T]["Static"]]], 0.001]}, {T, {2, 0.5, 0.1, 0.05}}]
```

```text
{{2, {0.11, 0.098}}, {0.5, {0.661, 0.281}}, {0.1, {3.424, 0.099}}, {0.05, {3.774, 0.006}}}
```

At zero temperature a sector can take the place of the space, and the recursion reaches larger clusters, as for the Green's function: `LehmannResponse[H, sector, {A}]`.

## Structure factors

`StructureFactor[O, state, sector, q]` is the static structure factor

$$S(q)=\frac1L\sum_{rr'}e^{iq\cdot(r-r')}\thinspace\langle O_r^\dagger\thinspace O_{r'}\rangle\thinspace,$$

and the operator of a site, $O$, chooses the channel: `SzOp` the spin, `nTotOp` the charge, `B` the pairs $c_{r\downarrow}c_{r\uparrow}$, or any function of the site. The antiferromagnetic correlations are those of the spin at $q=\pi$, or $(\pi,\pi)$ in the
plane, where the sites are pairs $(x,y)$ and $q$ is a vector. In the ground state of the ring of ten sites at half filling, with $U=8t$, for the spin, the charge and the pairs (`"Connected"` takes away the product of the averages,
which for the charge is a peak at $q=0$):

```mathematica
half = FockSector[FockSpace[Range[10]], "N" -> 10, "Sz" -> 0]; ground = First[Last[LowestStates[hubbard[10, 8], half, 1]]];
momenta = 2 Pi Range[0, 5]/10;
Round[Table[StructureFactor[O, ground, half, momenta, "Connected" -> True], {O, {SzOp, nTotOp, B}}], 0.001]
```

```text
{{0., 0.058, 0.125, 0.21, 0.351, 0.828}, {0., 0.016, 0.055, 0.098, 0.13, 0.142}, {0.071, 0.065, 0.049, 0.028, 0.008, 0.}}
```

The spins are correlated at $q=\pi$. The charge hardly fluctuates, and its structure factor vanishes for $q\to0$ as $q^2$, as in an insulator; in a metal it is linear in $q$, for free electrons $2|q|/2\pi$. At a temperature `StructureFactor[O, H, space, T, q]` is
an average over the ensemble, and `StructureFactor[O, state, sites, q]` is that of a Gaussian state, for instance of a mean field. The static response is another quantity: only at high temperature is it $S(q)/T$. The dynamical structure factor, which
has the energies of the excitations too, is given by [`LehmannCorrelation`](Exact-Diagonalisation.md#the-dynamical-structure-factor).

## Current and conductivity

`CurrentOperator[H, x]` is the current along a direction, the derivative of $H$ with respect to a uniform vector potential, which adds a phase to every hopping. `x` is the coordinate of a site: `Identity` when the sites are numbered along a
chain, `First` and `Last` when they are pairs $(x,y)$. On an open cluster the current is $i[H,X]$, with $X=\sum_ix_in_i$; on a periodic one `"Period"` is the length of the cluster:

```mathematica
CurrentOperator[-t PlusHC[cDag[2, SpinUp] ** c[1, SpinUp]], Identity]
```

$$i t c^\dagger_{2\uparrow}c_{1\uparrow}-i t c^\dagger_{1\uparrow}c_{2\uparrow}$$

`Conductivity[H, sector, x]` has the Drude weight $D$ and the poles of $\sigma(\omega)$, for the ground state of a sector or, with a space and a temperature, for an ensemble:

$$\sigma(\omega)=\frac{ie^2}{\hbar L}\frac{\chi_{JJ}(\omega)+\langle\partial J/\partial A\rangle}{\omega+i0^+}\thinspace,\qquad\mathrm{Re}\thinspace\sigma(\omega)=\frac{\pi e^2}\hbar\Bigl[D\thinspace\delta(\omega)+\sum_pr_p\thinspace\delta(\omega-\omega_p)\Bigr].$$

An insulator has $D=0$, and its electrons absorb only above the gap ([Kohn, 1964](https://doi.org/10.1103/PhysRev.133.A171)); on a cluster $D$ is not exactly zero, but it decreases exponentially with the length. In the ring of ten sites with $U=8t$, half filled and
with two holes, the Drude weight, and the weight of the rest:

```mathematica
translation = (Mod[#, 10] + 1 &) -> 1; ten[n_] := FockSector[FockSpace[Range[10]], "N" -> n, "Sz" -> 0, "Symmetries" -> {translation}];
Table[σ[n] = Conductivity[hubbard[10, 8], ten[n], Identity, "Period" -> 10]; {n, Round[σ[n]["DrudeWeight"], 0.001], Round[Total[Rest[σ[n]["Residues"]]][[1, 1]], 0.001]}, {n, {10, 8}}]
```

```text
{{10, 0.007, 0.622}, {8, 0.655, 0.148}}
```

`SpectralFunction[σ[10], ω, η]` is the curve, $\mathrm{Re}\thinspace\sigma/\pi$ with every pole broadened by $\eta$. The electrons of the insulator begin to absorb at the frequency

```mathematica
Min[Select[σ[10]["Poles"], # > 0.1 &]]
```

```text
5.93051
```

## Hall conductance

With two coordinates `Conductivity` gives the tensor, and `"HallConductivity"` is $\sigma_{xy}$ at zero frequency, in units of $e^2/h$, the area of a site being one. Its mean over the twists of the boundary conditions is an integer when the ground
state is separated by a gap, with interaction too ([Niu, Thouless and Wu, 1985](https://doi.org/10.1103/PhysRevB.31.3372)). Spinless electrons on $3\times3$ sites, in a magnetic field with a third of a flux quantum through every plaquette, fill the lowest of the three bands of
[Hofstadter (1976)](https://doi.org/10.1103/PhysRevB.14.2239) when they are three; $V$ is the repulsion between neighbours:

```mathematica
sites = Tuples[Range[0, 2], 2]; lowest = FockSector[FockSpace[sites, "Spins" -> None], "N" -> 3];
field[V_, {θx_, θy_}] := N[Sum[-PlusHC[E^(-I θx) cDag[Mod[r + {1, 0}, 3]] ** c[r] + E^(-I θy - 2 Pi I First[r]/3) cDag[Mod[r + {0, 1}, 3]] ** c[r]] +
      V Sum[cDag[r] ** c[r] ** cDag[Mod[r + d, 3]] ** c[Mod[r + d, 3]], {d, {{1, 0}, {0, 1}}}], {r, sites}]];
hall[V_] := Mean[Flatten[Table[Conductivity[field[V, 2 Pi/3 {a, b}/8], lowest, {First, Last}, "Period" -> 3]["HallConductivity"], {a, 0, 7}, {b, 0, 7}]]];
Round[{hall[0], hall[1/2]}, 0.001]
```

```text
{-1., -1.013}
```

With more twists both tend to $-1$, exponentially; a stronger repulsion, which makes the gap smaller, asks for more of them. The sign is that of electrons, whose charge is $-e$, in a positive field.

## Self-energy, and the zeros of the Green's function

`LehmannSelfEnergy[g, H0, z]` is $\Sigma(z)=z-h-G(z)^{-1}$, with $h$ the matrix of the quadratic Hamiltonian from which the self-energy is measured, for instance the hopping. For the Hubbard dimer at half filling, in the bonding and in the
antibonding orbital:

```mathematica
hopping = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}];
orbitals = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2];
g = LehmannGreen[hopping + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], FockSpace[{1, 2}], orbitals, "Assumptions" -> t > 0 && U > 0];
Diagonal[LehmannSelfEnergy[g, hopping, z]]
```

$$\left\\{-\frac{U^2}{12 t-4 z},\frac{U^2}{12 t+4 z}\right\\}$$

It has one pole for each orbital, at $z=\pm3t$ for every $U$, where the Green's function vanishes. When $U\gt4\sqrt3\thinspace t$ these zeros are inside the gap of the charge, and with the chemical potential between a zero and the edge of the gap
the number of positive eigenvalues of $G(0)$, Luttinger's count of the electrons, is not the number of electrons ([Rosch, 2007](https://doi.org/10.1140/epjb/e2007-00312-3)). For $U=10t$ there are two electrons for every $\mu$ below $4.38t$, but:

```mathematica
Table[{μ, 2 Count[Eigenvalues[GreenMatrix[g /. {t -> 1., U -> 10.}, μ]], _?Positive]}, {μ, {0, 2, 4}}]
```

```text
{{0, 2}, {2, 2}, {4, 0}}
```