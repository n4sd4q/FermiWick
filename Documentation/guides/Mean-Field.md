`MeanField[expr, state]` is the mean field of an operator in a Gaussian state: for a Hamiltonian, that of Hartree, Fock and Bogoliubov. Every block on this page runs after

```mathematica
Needs["FermiWick`"]
```

## What the mean field is

In a Gaussian state the average of any operator follows from Wick's theorem. The mean field of an operator $O$ in that state is the quadratic operator $O_{\rm MF}$ which has the same average, and whose average changes as
that of $O$ when the state changes a little, among the Gaussian ones:

$$\langle O_{\rm MF}\rangle=\langle O\rangle,\qquad \delta\langle O_{\rm MF}\rangle=\delta\langle O\rangle.$$

The second condition fixes it but for a constant, and the first fixes the constant. For a product of four operators this is the usual decoupling,

$$ABCD\longrightarrow AB\langle CD\rangle+\langle AB\rangle CD-AC\langle BD\rangle-\langle AC\rangle BD+AD\langle BC\rangle+\langle AD\rangle BC-\langle ABCD\rangle,$$

with the Hartree, Fock and Bogoliubov terms: every pair of operators is kept in turn, and the rest is replaced by its average. Together the pairs have twice the average of the product, and the last term takes the excess away.
For $2n$ operators the rule is the same, with the constant $-(n-1)\langle O_1\cdots O_{2n}\rangle$ ([Conventions](Conventions.md#wicks-theorem-and-the-mean-field)).

## The mean field of an interaction

The Hubbard interaction of a site, in a state with magnetisation $m$ along z (see
[Declaring a state](Declaring-a-State.md)):

```mathematica
magnetic = GaussianState[{"SpinRotationZ", "Charge"}, "Filling" -> 1/2, "Magnetization" -> m];
ToSpinChargeBasis[MeanField[U DOp[1], magnetic]]
```

$$m^2 U-2 m S^z_{1} U+\frac{1}{2} n_{1} U-\frac{U}{4}$$

and in a state with on-site pairing η, the Hartree term and the pairing fields:

```mathematica
pairing = GaussianState["SpinRotation", "Filling" -> ν, "OnSitePairing" -> η];
Collect[ToSpinChargeBasis[MeanField[U DOp[1], pairing]], U]
```

$$U \left(-B_{1} \eta ^{\ast}-B^\dagger_{1} \eta -\eta  \eta ^{\ast}-\nu ^2+\nu  n_{1}\right)$$

## The fields

The fields are the coefficients of the result (`OperatorCoefficients`). The exchange of a bond, in the state invariant
under spin rotations, gives a hopping field proportional to the bond's own amplitude:

```mathematica
fields = OperatorCoefficients[MeanField[J SdotS[i, j], SpinSingletState[]]];
fields[cDag[i, SpinUp] ** c[j, SpinUp]]
```

$$-\frac{3}{4} J \chi_{ij}^{\ast}$$

## Any order

An operator of six fermions is treated in the same way. The hopping field that the chirality $J\thinspace \mathbf S_i\cdot(\mathbf S_j\times\mathbf S_k)$
produces on the bond $i\to j$ is the product of the amplitudes along the other two sides of the triangle:

```mathematica
fields = OperatorCoefficients[MeanField[J SdotScrossS[i, j, k], SpinSingletState[]]];
fields[cDag[i, SpinUp] ** c[j, SpinUp]]
```

$$-\frac{3}{4} i J \chi_{jk} \chi_{ik}^{\ast}$$

## The variational property

The mean field has the average of the operator, in the same state:

```mathematica
Simplify[WickVEV[MeanField[SdotS[1, 2], SpinSingletState[]], SpinSingletState[]] - WickVEV[SdotS[1, 2], SpinSingletState[]]]
```

$$0$$

The first variation is the same too, and this is why one looks for a self-consistent solution. If a Gaussian state is the ground state of its own mean field $H_{\rm MF}$, a small change of the state does not change
$\langle H_{\rm MF}\rangle$ to first order, and hence not $\langle H\rangle$ either: the energy of the interacting Hamiltonian is stationary among the Gaussian states.

## A self-consistent loop

The antiferromagnet of the Hubbard model on a ring of six sites, at half filling, with $U=4t$: a state with the
magnetisation $\pm m$ alternating from site to site (declared by a rule), its mean-field Hamiltonian, and the
single-particle matrix of each spin, read from the coefficients.

```mathematica
L = 6;
neel = GaussianState[{{cDag[i_, s_], c[j_, r_]} /; i === j :> KroneckerDelta[s, r] (1/2 + (-1)^i If[s === SpinUp, m, -m])}];
hMF = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, L] + 1, s]], {i, L}, {s, $Spins}] + 4 MeanField[Sum[DOp[i], {i, L}], neel];
h[s_] := h[s] = Table[OperatorCoefficients[hMF, cDag[a, s] ** c[b, s]], {a, L}, {b, L}];
h[SpinUp] // MatrixForm
```

```math
\left(
\begin{array}{cccccc}
 4 m+2 & -1 & 0 & 0 & 0 & -1 \\
 -1 & 2-4 m & -1 & 0 & 0 & 0 \\
 0 & -1 & 4 m+2 & -1 & 0 & 0 \\
 0 & 0 & -1 & 2-4 m & -1 & 0 \\
 0 & 0 & 0 & -1 & 4 m+2 & -1 \\
 -1 & 0 & 0 & 0 & -1 & 2-4 m \\
\end{array}
\right)
```

Each step fills the three lowest levels of each spin and reads the new $m$ from the density of site 2:

```mathematica
step[m0_] := Module[{e, v}, {e, v} = Eigensystem[N[h[SpinUp] /. m -> m0]];
   Total[Abs[v[[Ordering[e, 3]]]]^2][[2]] - 1/2];
FixedPoint[step, 0.3, 500, SameTest -> (Abs[#1 - #2] < 10^-12 &)]
```

```text
0.378884
```