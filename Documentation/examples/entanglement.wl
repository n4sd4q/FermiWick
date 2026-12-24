twoSites = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0];
singlet = (BasisState[twoSites, {1, 0, 0, 1}] - BasisState[twoSites, {0, 1, 1, 0}])/Sqrt[2];
EntanglementEntropy[singlet, twoSites, {1}]