ring[L_, U_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, L}] -
   Sum[PlusHC[cDag[Mod[i, L] + 1, s] ** c[i, s]], {i, L}, {s, $Spins}];
temperatures = 10^Range[-1.5, 1., 0.05];
Table[Lookup[Thermodynamics[ring[6, U], FockSpace[Range[6]], temperatures],
    {"HeatCapacity", "Entropy"}]/6, {U, {8, 12, 16}}]