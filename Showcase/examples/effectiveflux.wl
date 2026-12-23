triangle = -t Sum[PlusHC[E^(I Φ/3) cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}];
SchriefferWolff[triangle, U, {3}]