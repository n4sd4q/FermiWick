square = U/2 Sum[(nTotOp[i] - 1)^2, {i, 4}] -
   t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}];
SchriefferWolff[square, U, 4]