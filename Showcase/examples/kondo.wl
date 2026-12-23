impurity = ϵ nTotOp["d"] + U DOp["d"];
mixing = w Sum[PlusHC[cDag["d", s] ** c[0, s]], {s, $Spins}];
SchriefferWolff[{impurity, mixing}, SingleOccupationProjector["d"], 2]