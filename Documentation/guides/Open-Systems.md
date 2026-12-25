The equations of motion of the averages, with the dissipation of the Lindblad equation, and their steady state. Every block on this page runs after

```mathematica
Needs["FermiWick`"]
n[i_] := cDag[i] ** c[i]
```

## Equations of motion

For an operator $O$ the Lindblad equation with the Hamiltonian $H$, the jump operators $L_a$ and the rates $\Gamma_a$ gives

$$\frac{d}{dt}\langle O\rangle=i\langle[H,O]\rangle+\sum_a\Gamma_a\Big\langle L_a^\dagger OL_a-\frac12\big(L_a^\dagger L_aO+OL_a^\dagger L_a\big)\Big\rangle .$$

`EquationsOfMotion[H, O, {{Γ1, L1}, ...}]` writes it for the operators given and for those that appear in their equations, until the system closes. This is the density of a level that exchanges electrons with another one
and loses them at the rate $\Gamma$:

```mathematica
equations = EquationsOfMotion[t PlusHC[cDag[1] ** c[2]], n[1], {{Γ, c[2]}}];
Normal[equations["Matrix"]]
```

```math
\left(
\begin{array}{cccc}
 0 & -i t & i t & 0 \\
 -i t & -\frac{\Gamma }{2} & 0 & i t \\
 i t & 0 & -\frac{\Gamma }{2} & -i t \\
 0 & i t & -i t & -\Gamma  \\
\end{array}
\right)
```

`"Matrix"` and `"Constant"` are $M$ and $b$ in $\dot x=Mx+b$, with $x$ the averages of the operators of `"Operators"`, here $n_1$, $c_1^\dagger c_2$, $c_2^\dagger c_1$ and $n_2$. The eigenvalues of $M$ are the rates at which
the averages relax, and `MatrixExp` gives their evolution.

## The steady state

`LindbladVEV[O, H, jumps]` is the average of an operator in the steady state, with numbers or symbols. A level between a source, with the rate $\alpha$, and a drain, with the rate $\beta$:

```mathematica
LindbladVEV[n[1], ε n[1], {{α, cDag[1]}, {β, c[1]}}]
```

$$\frac{\alpha }{\alpha +\beta }$$

A message says when the steady state is not unique, because something is conserved.

## The current through a double quantum dot

In the Coulomb blockade an electron enters only if both dots are empty: the interaction is in the jump operator. The current is the rate of the drain times the occupation of the second dot:

```mathematica
H = δ/2 (n[1] - n[2]) + t PlusHC[cDag[1] ** c[2]];
jumps = {{α, (1 - n[2]) ** cDag[1]}, {β, c[2]}};
LindbladVEV[β n[2], H, jumps]
```

$$\frac{4 \alpha  \beta  t^2}{\alpha  \beta ^2+4 \alpha  \delta ^2+8 \alpha  t^2+4 \beta  t^2}$$

It is the formula of [Stoof and Nazarov (1996)](https://doi.org/10.1103/PhysRevB.53.1050), a Lorentzian in the detuning $\delta$ with the width set by the hopping and by the rates.

## Dephasing, and Ohm's law

A jump operator $n_i$ destroys the coherence between the sites. The current through a chain with dephasing on every site, for a source and a drain of rate 1 and a hopping 1:

```mathematica
current[L_] := LindbladVEV[n[L], -Sum[PlusHC[cDag[i] ** c[i + 1]], {i, L - 1}],
   Join[{{1, cDag[1]}, {1, c[L]}}, Table[{γ, n[i]}, {i, L}]]];
Table[current[L], {L, 2, 4}]
```

$$\left\\{\frac{2}{\gamma +5},\frac{2}{2 \gamma +5},\frac{2}{3 \gamma +5}\right\\}$$

The inverse grows linearly with the length ([Žnidarič, 2010](https://doi.org/10.1088/1742-5468/2010/05/L05002)). With numbers for the parameters the equations of the two-point functions of a chain of some tens of sites are solved in the same way.