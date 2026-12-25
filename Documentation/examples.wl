(* ::Example:: load *)
Needs["FermiWick`"]; Needs["FermiWick`Gutzwiller`"];

(* ::Example:: symbolicspin *)
NormalOrder[c[i, \[Sigma]] ** cDag[j, \[Sigma]]]

(* ::Example:: samesite *)
NormalOrder[c[i, \[Sigma]] ** cDag[i, \[Sigma]]]

(* ::Example:: pauli *)
NormalOrder[cDag[1, "\[UpArrow]"] ** cDag[1, "\[UpArrow]"]]

(* ::Example:: labels *)
DeclareModeLabels[{"Site", "Orbital", "Spin"}];
NormalOrder[c[1, x, SpinUp] ** cDag[1, y, SpinUp] ** c[2, x, SpinDown]]

(* ::Example:: spins *)
NormalOrder[Sum[cDag[1, s] ** c[2, s], {s, $Spins}] ** c[3, SpinUp]]

(* ::Example:: composite *)
ToLadderBasis[SzOp[1]]

(* ::Example:: spincomponents *)
NormalOrder[Sum[SpinOperator[1, a] \[CenterDot] SpinOperator[2, a], {a, 3}] - SdotS[1, 2]]

(* ::Example:: projectors *)
ToSpinChargeBasis[EmptyProjector[1] + SingleOccupationProjector[1] + DOp[1]]

(* ::Example:: define *)
DefineOperator[Hop, 2, (cDag[#1, "\[UpArrow]"] ** c[#2, "\[UpArrow]"] + cDag[#1, "\[DownArrow]"] ** c[#2, "\[DownArrow]"]) &,
  Subscript["T", Row[{#1, #2}]] &];
ToSpinChargeBasis[NormalOrder[2 Hop[1, 2] ** nTotOp[3]]]

(* ::Example:: adjoint *)
DefineOperator[Pair, 2,
  (c[#1, "\[UpArrow]"] ** c[#2, "\[DownArrow]"] - c[#1, "\[DownArrow]"] ** c[#2, "\[UpArrow]"])/Sqrt[2] &,
  Subscript["b", Row[{#1, #2}]] &];
{Dagger[Hop[1, 2]], Dagger[Pair[1, 2]],
  ToSpinChargeBasis[Dagger[Pair[1, 2]] ** Pair[1, 2]]}

(* ::Example:: centerdot *)
ToSpinChargeBasis[SzOp[1] \[CenterDot] SzOp[1]]

(* ::Example:: anticommutator *)
OperatorAnticommutator[c[1, "\[UpArrow]"], cDag[1, "\[UpArrow]"]]

(* ::Example:: tospincharge *)
ToSpinChargeBasis[cDag[1, "\[UpArrow]"] ** c[1, "\[DownArrow]"] ** cDag[2, "\[DownArrow]"] ** c[2, "\[UpArrow]"]]

(* ::Example:: norecognize *)
ToSpinChargeBasis[SdotS[1, 2], "Recognize" -> False]

(* ::Example:: group *)
GroupLocalOperators[cDag[1, "\[UpArrow]"] ** cDag[2, "\[UpArrow]"] ** c[2, "\[UpArrow]"] ** c[1, "\[UpArrow]"]]

(* ::Example:: dagger *)
Dagger[t E^(I \[Alpha]) cDag[1, SpinUp] ** c[2, SpinUp] + \[Chi][1, 2] SpOp[1]]

(* ::Example:: plushc *)
PlusHC[g c[1, SpinUp] ** c[2, SpinDown], "Complex" -> {g}]

(* ::Example:: coefficients text *)
OperatorCoefficients[2 x cDag[1, "\[UpArrow]"] ** c[2, "\[UpArrow]"] + y + c[2, "\[UpArrow]"] ** cDag[1, "\[UpArrow]"]]

(* ::Example:: coefficient *)
OperatorCoefficients[2 x cDag[1, SpinUp] ** c[2, SpinUp], c[2, SpinUp] ** cDag[1, SpinUp]]

(* ::Example:: general *)
MatrixForm[ContractionTable[GaussianState[], {1, 2}, "Normal"]]

(* ::Example:: generalpair *)
MatrixForm[ContractionTable[GaussianState[], {1, 2}, "Anomalous"]]

(* ::Example:: charge *)
MatrixForm[ContractionTable[GaussianState["Charge"], {1, 2}, "Anomalous"]]

(* ::Example:: szhop *)
MatrixForm[ContractionTable[GaussianState["SpinRotationZ"], {1, 2}, "Normal"]]

(* ::Example:: szpair *)
MatrixForm[ContractionTable[GaussianState["SpinRotationZ"], {1, 2}, "Anomalous"]]

(* ::Example:: su2hop *)
MatrixForm[ContractionTable[GaussianState["SpinRotation"], {1, 2}, "Normal"]]

(* ::Example:: su2pair *)
MatrixForm[ContractionTable[GaussianState["SpinRotation"], {1, 2}, "Anomalous"]]

(* ::Example:: timereversal *)
MatrixForm[ContractionTable[GaussianState[{"SpinRotation", "TimeReversal"}], {1, 2}, "Normal"]]

(* ::Example:: magnetic *)
magnetic = GaussianState[{"SpinRotationZ", "Charge"}, "Filling" -> 1/2, "Magnetization" -> m];
MatrixForm[ContractionTable[magnetic, {1}, "Normal"]]

(* ::Example:: rulesstate *)
dimer = GaussianState[{{cDag[i_, s_], c[j_, t_]} :> KroneckerDelta[s, t] If[i === j, 1/2, g]}];
WickVEV[nOp[1, "\[UpArrow]"] ** nOp[2, "\[UpArrow]"], dimer]

(* ::Example:: symmetries *)
MatrixForm[ContractionTable[GaussianState[{"SpinRotation", "Charge"}, "Filling" -> \[Nu]], {1, 2}, "Normal"]]

(* ::Example:: contraction *)
{Contraction[dimer, cDag[1, "\[UpArrow]"], c[2, "\[UpArrow]"]], Contraction[dimer, c[1, "\[UpArrow]"], cDag[2, "\[UpArrow]"]]}

(* ::Example:: singletoptions *)
WickVEV[DOp[1], SpinSingletState["Filling" -> \[Nu], "Pairing" -> \[CapitalDelta], "OnSitePairing" -> \[Eta]]]

(* ::Example:: stateselect *)
WickVEV[nTotOp[1] ** nTotOp[2], StateSelect[SpinSingletState[], LocalPairQ]]

(* ::Example:: maxorder *)
WickVEV[SdotS[1, 2] ** SdotS[2, 3], "MaxOrder" -> 2]

(* ::Example:: verify *)
VerifyNormalOrder[c[1, "\[UpArrow]"] ** cDag[2, "\[UpArrow]"] ** c[2, "\[UpArrow]"] ** cDag[1, "\[UpArrow]"]]

(* ::Example:: meanfield *)
MeanField[nTotOp[1] ** nTotOp[2]]

(* ::Example:: meanfieldquadratic *)
MeanField[cDag[1, "\[UpArrow]"] ** c[2, "\[UpArrow]"]]

(* ::Example:: gutzwillerprojector *)
ToSpinChargeBasis[GutzwillerProjector[1]] /. \[Theta] -> 0

(* ::Example:: localsandwich *)
ToSpinChargeBasis[LocalSandwich[GutzwillerProjector, {1}, DOp[1]]]

(* ::Example:: gutzwillervev *)
GutzwillerVEV[LocalSandwich[GutzwillerProjector, {1}, nTotOp[1]]]

(* ::Example:: currentoperator *)
CurrentOperator[-t PlusHC[cDag[2, "\[UpArrow]"] ** c[1, "\[UpArrow]"]], Identity]

(* ::Example:: peierls *)
DefinePeierlsHopping[t, \[CurlyPhi]];
DefineFlux[\[CurlyPhi], {1, 2, 3}, \[CapitalPhi]];
Simplify[Subscript[t, 1, 2] Subscript[t, 2, 3] Subscript[t, 3, 1]]

(* ::Example:: totex text *)
ToTeX[SdotS[1, 2] - 2 DOp[1] + \[Chi][1, 2] cDag[1, SpinUp] ** c[2, SpinUp]]

(* ::Example:: wickpairings text *)
WickPairings[cDag[1, SpinUp] ** c[2, SpinUp] ** cDag[2, SpinUp] ** c[1, SpinUp]]

(* ::Example:: wicktex tex *)
WickTeX[cDag[1, SpinUp] ** c[2, SpinUp] ** cDag[2, SpinUp] ** c[1, SpinUp], "Values" -> False]

(* ::Example:: fockload *)
Needs["FermiWick`Fock`"]

(* ::Example:: fockspace text *)
FockSpace[{1, 2}, "Orbitals" -> {"s", "p"}]["Modes"]

(* ::Example:: modeindex text *)
{ModeIndex[FockSpace[{1, 2}], c[2, "\[UpArrow]"]], FockSpace[Range[3], "Spins" -> None]["Modes"]}

(* ::Example:: focksector text *)
{FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0]["Dimension"],
 FockSector[FockSpace[{1, 2}], "Counts" -> {{{c[1, "\[UpArrow]"], c[1, "\[DownArrow]"]}, 2}}]["Dimension"]}

(* ::Example:: fockmatrix *)
Normal[FockMatrix[cDag[1, "\[UpArrow]"] ** c[2, "\[UpArrow]"], FockSector[FockSpace[{1, 2}], "N" -> 1]]]

(* ::Example:: fockmatrixsymbolic *)
Normal[FockMatrix[J SdotS[1, 2], FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0]]]

(* ::Example:: fockexpectation *)
sec = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0];
singlet = {0, 1, -1, 0}/Sqrt[2];
{FockExpectation[SdotS[1, 2], singlet, sec], FockExpectation[DOp[1], singlet, sec]}

(* ::Example:: statetoket text *)
StateToKet[sec, singlet]

(* ::Example:: basisstate text *)
{OccupationBasis[sec], Normal[BasisState[sec, {1, 0, 0, 1}]]}

(* ::Example:: spinsquared text *)
Eigenvalues[Normal[SpinSquared[sec]]]

(* ::Example:: lowest text *)
dimer = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
First[LowestStates[FockMatrix[dimer, sec], 2]]

(* ::Example:: lehmann text *)
space = FockSpace[{1, 2}];
g = LehmannGreen[dimer, space, {c[1, "\[UpArrow]"]}, "ChemicalPotential" -> 0];
{g["GroundEnergy"], g["Degeneracy"], g["Poles"], Total[g["Residues"]]}

(* ::Example:: greenmatrix text *)
GreenMatrix[g, 0.5 I]

(* ::Example:: lehmannthermal text *)
gT = LehmannGreen[dimer, space, {c[1, "\[UpArrow]"]}, "Temperature" -> 1/2, "ChemicalPotential" -> 0];
{gT["GrandPotential"], Length[gT["Poles"]], Total[gT["Residues"]]}

(* ::Example:: focksymmetries text *)
chain = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}] +
   2 Sum[(nTotOp[i] - 1)^2, {i, 6}];
zero = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0,
   "Symmetries" -> {(Mod[#, 6] + 1 &) -> 1}];
{zero["Dimension"], First[LowestStates[chain, zero, 2]]}

(* ::Example:: lehmannatom *)
atom = U/2 (nTotOp[1] - 1)^2;
FullSimplify[GreenMatrix[LehmannGreen[atom, FockSpace[{1}], {c[1, "\[UpArrow]"]}, "Temperature" -> T,
   "ChemicalPotential" -> \[Mu]], z][[1, 1]] /. \[Mu] -> 0]

(* ::Example:: lehmannsector text *)
free = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}];
half = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0];
gk = LehmannGreen[free, half, {Sum[E^(-I Pi/3 j) c[j, "\[UpArrow]"], {j, 6}]/Sqrt[6]}];
{gk["Poles"], gk["Residues"]}

(* ::Example:: lehmanncorrelation text *)
staggered = LehmannCorrelation[chain, zero, {Sum[(-1)^j SzOp[j], {j, 6}]/Sqrt[6]}];
{Min[staggered["Poles"]], Total[Flatten[staggered["Residues"]]]}

(* ::Example:: spectralfunction text *)
SpectralFunction[g, {0, 1, 2}, 0.5]

(* ::Example:: partition *)
Z = PartitionFunction[atom, FockSpace[{1}], T, \[Mu]]

(* ::Example:: partitionnumber *)
FullSimplify[T D[Log[Z], \[Mu]] /. \[Mu] -> 0]

(* ::Example:: grandpotential text *)
{GrandPotential[dimer, space, 1/2, 0], GrandPotential[dimer, space, 1/100, 0], GrandPotential[dimer, space, 0, 0]}

(* ::Example:: schriefferwolff *)
hop = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
SchriefferWolff[hop, U, 4]

(* ::Example:: kondo *)
impurity = \[Epsilon] nTotOp["d"] + U DOp["d"];
mixing = w Sum[PlusHC[cDag["d", s] ** c[0, s]], {s, $Spins}];
SchriefferWolff[{impurity, mixing}, SingleOccupationProjector["d"], 2]

(* ::Example:: schriefferwolffmatrix *)
MatrixForm[First[SchriefferWolff[hop, U, 2, "N" -> 1, "Matrix" -> True]]]

(* ::Example:: thermodynamics *)
Simplify[Lookup[Thermodynamics[atom, FockSpace[{1}], T], {"HeatCapacity", "SpinSusceptibility"}]]

(* ::Example:: thermodynamicslist text *)
Thermodynamics[dimer, space, {0.1, 1, 10}]["Entropy"]

(* ::Example:: thermalexpectation text *)
ThermalExpectation[{DOp[1], SdotS[1, 2]}, dimer, space, {0, 1}]

(* ::Example:: structurefactor text *)
ground = First[Last[LowestStates[chain, zero, 1]]];
{StructureFactor[SzOp, ground, zero, {0, Pi}], StructureFactor[nTotOp, ground, zero, {0, Pi}, "Connected" -> True]}

(* ::Example:: lehmannresponse text *)
staggeredSpin = LehmannResponse[dimer, space, {SzOp[1] - SzOp[2]}, "Temperature" -> 1];
{staggeredSpin["Poles"], staggeredSpin["Static"]}

(* ::Example:: conductivity text *)
light = Conductivity[chain, zero, Identity, "Period" -> 6];
{light["DrudeWeight"], Min[Select[light["Poles"], # > 0.1 &]]}

(* ::Example:: selfenergy *)
hopping = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}];
bonding = LehmannGreen[hopping + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], space,
   {(c[1, "\[UpArrow]"] + c[2, "\[UpArrow]"])/Sqrt[2]}, "Assumptions" -> t > 0 && U > 0];
LehmannSelfEnergy[bonding, hopping, z]

(* ::Example:: particlehole text *)
With[{ph = ParticleHoleOperator[space]}, Max[Abs[ph . FockMatrix[c[1, "\[UpArrow]"], space] . Transpose[ph] - FockMatrix[cDag[1, "\[UpArrow]"], space]]]]

(* ::Example:: sectorblock text *)
SectorBlock[FockMatrix[DOp[1] + DOp[2], space], sec] == FockMatrix[DOp[1] + DOp[2], sec]

(* ::Example:: bdg *)
dots = e (cDag[1] ** c[1] + cDag[2] ** c[2]) + PlusHC[t cDag[1] ** c[2] + d cDag[1] ** cDag[2]];
BdGMatrix[dots]

(* ::Example:: quadraticstate *)
WickVEV[c[1] ** c[2], GaussianState[dots /. {e -> 0., t -> 1., d -> 1/2}, "Temperature" -> 1]]

(* ::Example:: selfconsistent *)
dimerU4 = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 2}];
Round[WickVEV[#, SelfConsistentState[dimerU4, SzOp[1] - SzOp[2]]] & /@ {SzOp[1], SzOp[2]}, 0.0001]

(* ::Example:: lindblad *)
level = e cDag[1] ** c[1];
LindbladVEV[cDag[1] ** c[1], level, {{a, cDag[1]}, {b, c[1]}}]

(* ::Example:: entanglement *)
twoSites = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0];
singlet = (BasisState[twoSites, {1, 0, 0, 1}] - BasisState[twoSites, {0, 1, 1, 0}])/Sqrt[2];
EntanglementEntropy[singlet, twoSites, {1}]

(* ::Example:: paulistrings text *)
ToPauliStrings[U DOp[1], FockSpace[{1}]] // InputForm

(* ::Example:: frompauli text *)
FromPauliStrings[<|"XX" -> J|>, FockSpace[{1, 2}, "Spins" -> None]] // InputForm
