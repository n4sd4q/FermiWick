translation = (Mod[#, 10] + 1 &) -> 1;
sector[n_] := FockSector[FockSpace[Range[10]], "N" -> n, "Sz" -> 0, "Symmetries" -> {translation}];
light[n_] := Conductivity[ring[10, 8], sector[n], Identity, "Period" -> 10];
Table[Pi SpectralFunction[light[n], Range[0, 12, 0.05], 0.15], {n, {10, 8}}]