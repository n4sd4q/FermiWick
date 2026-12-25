hopping = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}];
orbitals = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2];
g = LehmannGreen[hopping + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], FockSpace[{1, 2}], orbitals,
   "Assumptions" -> t > 0 && U > 0];
Diagonal[LehmannSelfEnergy[g, hopping, z]]