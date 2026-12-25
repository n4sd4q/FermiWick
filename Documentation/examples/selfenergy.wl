hopping = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}];
bonding = LehmannGreen[hopping + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], space,
   {(c[1, "↑"] + c[2, "↑"])/Sqrt[2]}, "Assumptions" -> t > 0 && U > 0];
LehmannSelfEnergy[bonding, hopping, z]