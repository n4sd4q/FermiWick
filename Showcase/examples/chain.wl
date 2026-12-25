chain[L_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, L}] -
   t Sum[PlusHC[cDag[i, s] ** c[i + 1, s]], {i, L - 1}, {s, $Spins}];
Heff[L_] := SchriefferWolff[chain[L], U, 6];
bulk = Expand[Heff[4] - Heff[3]];
Total[Coefficient[bulk, #]] & /@ {{SdotS[1, 2], SdotS[2, 3], SdotS[3, 4]},
   {SdotS[1, 3], SdotS[2, 4]}, {SdotS[1, 4]}, {SdotS[1, 4] ** SdotS[2, 3]},
   {SdotS[1, 3] ** SdotS[2, 4]}}