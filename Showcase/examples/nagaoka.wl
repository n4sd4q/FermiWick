plaquette = U Sum[DOp[i], {i, 4}] -
   t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}];
three = FockSector[FockSpace[Range[4]], "N" -> 3, "Sz" -> 1/2];
levels = Simplify[Union[Eigenvalues[Normal[FockMatrix[plaquette, three]]]],
   t > 0 && U > 0];
lowest[u_] := First[MinimalBy[levels, N[# /. {t -> 1, U -> u}] &]];
{lowest[8], lowest[40],
 U /. First[Simplify[Solve[lowest[8] == lowest[40] && t > 0 && U > 0, U], t > 0]]}