dimerU4 = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 4/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
antiferromagnet = SelfConsistentState[dimerU4, SzOp[1] - SzOp[2]];
Round[{WickVEV[SzOp[2], antiferromagnet], Sqrt[1/4 - 1/4.^2]}, 0.0001]