ring[φ_] := 4 Sum[(nTotOp[i] - 1)^2, {i, 10}] -
   Sum[PlusHC[E^(-I φ) cDag[Mod[i, 10] + 1, s] ** c[i, s]], {i, 10}, {s, $Spins}];
sector[n_] := FockSector[FockSpace[Range[10]], "N" -> n, "Sz" -> 0];
insulator = Conductivity[ring[0], sector[10], Identity, "Period" -> 10];
doped = Conductivity[ring[Pi/10], sector[8], Identity, "Period" -> 10];
Pi SpectralFunction[#, Range[0, 12, 0.05], 0.15] & /@ {insulator, doped}