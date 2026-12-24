dimerU4 = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
Round[WickVEV[#, SelfConsistentState[dimerU4, SzOp[1] - SzOp[2]]] & /@ {SzOp[1], SzOp[2]}, 0.0001]