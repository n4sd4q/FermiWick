chain = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}] +
   2 Sum[(nTotOp[i] - 1)^2, {i, 6}];
zero = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0,
   "Symmetries" -> {(Mod[#, 6] + 1 &) -> 1}];
{zero["Dimension"], First[LowestStates[chain, zero, 2]]}