sites = Tuples[Range[0, 3], 2]; steps = {{1, 0}, {0, 1}, {1, 1}, {1, -1}};
t[d_] := If[Norm[d] == 1, 1, -0.3]; U = 8;
H[θ_] := U/2 Sum[(nTotOp[r] - 1)^2, {r, sites}] -
   Sum[t[d] PlusHC[E^(-I θ . d) cDag[Mod[r + d, 4], s] ** c[r, s]],
     {r, sites}, {d, steps}, {s, $Spins}];
translations = {(Mod[# + {1, 0}, 4] &) -> 1, (Mod[# + {0, 1}, 4] &) -> 1};
half = FockSector[FockSpace[sites], "N" -> 16, "Sz" -> 0, "Symmetries" -> translations];
spectrum[k_, ω_] := With[{θ = Mod[k, Pi/2, -Pi/4]},
   SpectralFunction[LehmannGreen[H[N[θ]], half,
      {Sum[E^(-I (k - θ) . r) c[r, SpinUp], {r, sites}]/4}], ω, 0.15]];