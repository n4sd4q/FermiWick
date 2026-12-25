energy[n_, u_?NumericQ] := With[
   {sector = FockSector[FockSpace[Range[4]], "N" -> n, "Sz" -> Mod[n, 2]/2]},
   LowestStates[plaquette /. {t -> 1., U -> u}, sector, 1][[1, 1]]];
FindRoot[energy[4, u] + energy[2, u] == 2 energy[3, u], {u, 4, 5}]