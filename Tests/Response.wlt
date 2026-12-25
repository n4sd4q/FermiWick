(* Tests of the thermodynamics and of the linear response (FermiWick`Fock`), and of CurrentOperator. Every one compares with an independent result: derivatives of the grand potential,
   free electrons, a formula of the literature. *)
root = ParentDirectory[DirectoryName[$TestFileName]];
PacletDirectoryLoad[FileNameJoin[{root, "FermiWick"}]];
Needs["FermiWick`"]; Needs["FermiWick`Fock`"];

bond[i_, j_] := Sum[PlusHC[cDag[j, s] ** c[i, s]], {s, $Spins}];
onsite[l_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, l}];
dimer = -t bond[1, 2] + onsite[2]; two = FockSpace[{1, 2}]; values = {t -> 1., U -> 3.3, h -> 0.17, T -> 0.61, m -> 0.72};
positive = t > 0 && U > 0;

(* ---------- thermodynamics ---------- *)
VerificationTest[Module[{omega = GrandPotential[dimer - h Sum[SzOp[i], {i, 2}], two, T, m], n, s, r},
   n = -D[omega, m]; s = -D[omega, T]; r = Thermodynamics[(dimer /. {t -> 1., U -> 3.3}) - 0.17 Sum[SzOp[i], {i, 2}], two, 0.61, 0.72];
   {Keys[r], Max[Abs[Values[r] - ({omega, n, omega + T s + m n, s, T (D[s, T] - D[s, m] D[n, T]/D[n, m]), D[n, m], -D[omega, {h, 2}]} /. values)]] < 10^-12}],
  {{"GrandPotential", "ParticleNumber", "Energy", "Entropy", "HeatCapacity", "Compressibility", "SpinSusceptibility"}, True}, TestID -> "Thermodynamics: the derivatives of the grand potential"]
VerificationTest[Module[{r = Thermodynamics[dimer, two, T], number = Thermodynamics[dimer /. values, two, {0.4, 0.61}, "N" -> 2], omega = GrandPotential[dimer, two, T, "N" -> 2]},
   {Simplify[r["ParticleNumber"]], Limit[r["Entropy"], T -> Infinity, Assumptions -> positive], Max[Abs[number["Compressibility"]]] == 0, Abs[number["HeatCapacity"][[2]] - (-T D[omega, {T, 2}] /. values)] < 10^-12, Max[Abs[Flatten[{Lookup[number, "HeatCapacity"]}] -
       (Thermodynamics[dimer /. values, two, #, "N" -> 2]["HeatCapacity"] & /@ {0.4, 0.61})]] < 10^-14}],
  {2, Log[16], True, True, True}, TestID -> "Thermodynamics: symbols, canonical ensemble, list of temperatures"]
(* free electrons: Fermi functions, and the heat capacity at a constant number *)
VerificationTest[Module[{e = -2 Cos[2. Pi Range[5]/5], f, r, x, g, mean}, r = Thermodynamics[-Sum[PlusHC[cDag[Mod[i, 5] + 1] ** c[i]], {i, 5}] // N, FockSpace[Range[5], "Spins" -> None], 0.4, 0.3];
   x = (e - 0.3)/0.4; f = 1/(Exp[x] + 1); g = f (1 - f); mean = (g . x)/Total[g];
   Max[Abs[Lookup[r, {"ParticleNumber", "Energy", "Entropy", "HeatCapacity", "Compressibility"}] - {Total[f], f . e, -Total[f Log[f] + (1 - f) Log[1 - f]], g . (x - mean)^2, Total[g]/0.4}]] < 10^-12],
  True, TestID -> "Thermodynamics: free electrons"]
VerificationTest[Module[{omega = GrandPotential[dimer, two, T, m]},
   {Abs[(ThermalExpectation[DOp[1] + DOp[2] - (nTotOp[1] + nTotOp[2])/2 + 1, dimer /. values, two, 0.61, 0.72] - D[omega, U]) /. values] < 10^-12,
    Simplify[ThermalExpectation[DOp[1], dimer, two, 0, "Assumptions" -> positive] - (1 - U/Sqrt[16 t^2 + U^2])/4, positive], Dimensions[ThermalExpectation[{DOp[1], nTotOp[1]}, dimer /. values, two, {0, 1, 2}]]}],
  {True, 0, {3, 2}}, TestID -> "ThermalExpectation: derivative with respect to U, symbols, lists"]
VerificationTest[Thermodynamics[dimer /. values, two, 0], $Failed, {Thermodynamics::temp}, TestID -> "Thermodynamics at zero temperature"]

(* ---------- linear response ---------- *)
VerificationTest[Module[{h0 = dimer /. values, total = {nTotOp[1] + nTotOp[2], SzOp[1] + SzOp[2]}, r, th, f},
   r = LehmannResponse[h0, two, total, "Temperature" -> 0.61, "ChemicalPotential" -> 0.72]; th = Thermodynamics[h0, two, 0.61, 0.72];
   f[e_] := ThermalExpectation[nTotOp[1], h0 + e nTotOp[1], two, 0.61, 0.72];
   {r["Poles"], Max[Abs[r["Static"] + DiagonalMatrix[Lookup[th, {"Compressibility", "SpinSusceptibility"}]]]] < 10^-12,
    Abs[LehmannResponse[h0, two, {nTotOp[1]}, "Temperature" -> 0.61, "ChemicalPotential" -> 0.72]["Static"][[1, 1]] - (f[10.^-3] - f[-10.^-3])/(2 10.^-3)] < 10^-6}],
  {{}, True, True}, TestID -> "LehmannResponse: a constant field, conserved quantities"]
VerificationTest[Module[{q = 2 Pi/5., chi, f, k = 2 Pi Range[5]/5., lindhard}, f[x_] := 1/(E^((-2 Cos[x] - 0.2)/0.3) + 1);
   chi = LehmannResponse[-Sum[PlusHC[cDag[Mod[i, 5] + 1] ** c[i]], {i, 5}] // N, FockSpace[Range[5], "Spins" -> None], {Sum[E^(-I q i) cDag[i] ** c[i], {i, 5}]/Sqrt[5]}, "Temperature" -> 0.3, "ChemicalPotential" -> 0.2];
   lindhard[z_] := Mean[(f[k] - f[k + q])/(z - 2 Cos[k] + 2 Cos[k + q])]; Max[Abs[(GreenMatrix[chi, #][[1, 1]] - lindhard[#]) & /@ {0.3 + 0.2 I, 2. I}]] < 10^-12],
  True, TestID -> "LehmannResponse: the Lindhard function"]
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + (onsite[4] /. U -> 6)], four = FockSpace[Range[4]], ops = {Sum[(-1)^i SzOp[i], {i, 4}]/2, Sum[(-1)^i SpOp[i], {i, 4}]/2}, w, s},
   w = LehmannResponse[h0, four, ops]; s = LehmannResponse[h0, FockSector[four, "N" -> 4, "Sz" -> 0], ops];
   {Max[Abs[GreenMatrix[w, .5 + .2 I] - GreenMatrix[s, .5 + .2 I]]] < 10^-10, Abs[w["Static"][[2, 2]] - 2 w["Static"][[1, 1]]] < 10^-10, Abs[LehmannResponse[h0, four, ops[[;; 1]], "Temperature" -> 0.01]["Static"][[1, 1]] - w["Static"][[1, 1]]] < 10^-8}],
  {True, True, True}, TestID -> "LehmannResponse: the space and a sector, spin rotations, T to 0"]
VerificationTest[Module[{r = LehmannResponse[dimer, two, {(SzOp[1] - SzOp[2])/Sqrt[2]}, "Assumptions" -> positive], x = LehmannResponse[dimer, two, {SzOp[1]}, "Temperature" -> T, "Assumptions" -> positive && T > 0], y},
   y = LehmannResponse[dimer /. values, two, {SzOp[1]}, "Temperature" -> 0.61];
   {FullSimplify[Max[r["Poles"]] - (Sqrt[U^2 + 16 t^2] - U)/2, positive], Max[Abs[(GreenMatrix[x, 0.3 + 0.1 I] /. values) - GreenMatrix[y, 0.3 + 0.1 I]], Abs[(x["Static"] /. values) - y["Static"]]] < 10^-12}],
  {0, True}, TestID -> "LehmannResponse: symbols"]
VerificationTest[LehmannResponse[dimer /. values, two, {c[1, SpinUp] + SzOp[1]}], $Failed, {LehmannResponse::mixed}, TestID -> "LehmannResponse of an operator that leads to two sectors"]

(* ---------- static structure factor ---------- *)
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 6] + 1], {i, 6}] + (onsite[6] /. U -> 8)], six = FockSpace[Range[6]], half, v, free, w, q = 2 Pi Range[0, 3]/6, a}, half = FockSector[six, "N" -> 6, "Sz" -> 0];
   v = LowestStates[h0, half, 1][[2, 1]]; free = N[-Sum[bond[i, Mod[i, 6] + 1], {i, 6}]]; w = LowestStates[free, half, 1][[2, 1]]; a[o_, k_] := N[Sum[E^(-I k r) o[r], {r, 6}]/Sqrt[6]];
   {Max[Abs[StructureFactor[SzOp, v, half, q] - Table[FockExpectation[Dagger[a[SzOp, k]] ** a[SzOp, k], v, half], {k, q}]]] < 10^-10, Abs[StructureFactor[B, v, half, Pi/3] - FockExpectation[Dagger[a[B, Pi/3]] ** a[B, Pi/3], v, half]] < 10^-10,
    (* free electrons at half filling, in a vector and in a Gaussian state: 2 |q|/2 Pi *)
    Max[Abs[StructureFactor[nTotOp, w, half, q, "Connected" -> True] - q/Pi]] < 10^-10, Max[Abs[StructureFactor[nTotOp, GaussianState[free], Range[6], q, "Connected" -> True] - q/Pi]] < 10^-10}],
  {True, True, True, True}, TestID -> "StructureFactor: spin, pairs, charge; free electrons"]
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + (onsite[4] /. U -> 8)], four = FockSpace[Range[4]], s, plane = Tuples[{0, 1}, 2], hop, square, half, odd},
   s = StructureFactor[SzOp, h0, four, {0.3, 1}, {0, Pi}]; hop[d_] := Sum[PlusHC[cDag[Mod[r + d, 2], x] ** c[r, x]], {r, plane}, {x, $Spins}]/2; square = N[-hop[{1, 0}] - hop[{0, 1}] + 4 Sum[(nTotOp[r] - 1)^2, {r, plane}]];
   half = FockSector[FockSpace[plane], "N" -> 4, "Sz" -> 0]; odd = FockSector[FockSpace[plane], "N" -> 4, "Sz" -> 0, "Symmetries" -> {Reverse -> -1}];
   (* T chi = S(0); the plaquette as a ring and in the plane, also with a symmetry *)
   {Max[Abs[s[[All, 1]] - {0.3, 1} (Thermodynamics[h0, four, #]["SpinSusceptibility"] & /@ {0.3, 1})/4]] < 10^-10,
    Max[Abs[Differences[{StructureFactor[SzOp, h0, four, 0, Pi], StructureFactor[SzOp, LowestStates[square, half, 1][[2, 1]], half, {Pi, Pi}], StructureFactor[SzOp, LowestStates[square, odd, 1][[2, 1]], odd, {{Pi, Pi}}][[1]]}]]] < 10^-9}],
  {True, True}, TestID -> "StructureFactor: temperature, sites in the plane, a symmetry"]

(* ---------- current and conductivity ---------- *)
VerificationTest[Module[{h0 = -t bond[1, 2] - w PlusHC[E^(I f) cDag[3, SpinUp] ** c[2, SpinUp]] + U Sum[DOp[i], {i, 3}] + V nTotOp[1] ** nTotOp[2] + k PlusHC[cDag[1, SpinUp] ** cDag[1, SpinDown] ** c[3, SpinDown] ** c[3, SpinUp]], x = Sum[i nTotOp[i], {i, 3}], j},
   j = CurrentOperator[h0, Identity]; {NormalOrder[I OperatorCommutator[h0, x] - j], NormalOrder[CurrentOperator[h0, {Identity, Identity}] - I OperatorCommutator[j, x]], HermitianOperatorQ[j]}],
  {0, 0, True}, TestID -> "CurrentOperator: the commutator with the position"]
VerificationTest[CurrentOperator[bond[1, 2], Identity, "Period" -> 2], $Failed, {CurrentOperator::half}, TestID -> "CurrentOperator: a hopping by half of the period"]
VerificationTest[CurrentOperator[PlusHC[c[1, SpinUp] ** c[2, SpinDown]], Identity], $Failed, {CurrentOperator::charge}, TestID -> "CurrentOperator: pairing"]
(* W. Kohn, Phys. Rev. 133, A171 (1964): the Drude weight is the second derivative of the ground-state energy with respect to a twist; the integral of the conductivity is the average of dJ/dA *)
VerificationTest[Module[{h0, sectors, e, d = 0.01, s, v, momentum}, h0[f_] := N[-Sum[PlusHC[E^(-I f) cDag[Mod[i, 6] + 1, s] ** c[i, s]], {i, 6}, {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 6}] - 0.4 Sum[nTotOp[i] ** nTotOp[Mod[i, 6] + 1], {i, 6}]];
   sectors = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0]; e[f_] := LowestStates[h0[f], sectors, 1][[1, 1]]; s = Conductivity[h0[0.1], sectors, Identity, "Period" -> 6]; v = LowestStates[h0[0.1], sectors, 1][[2, 1]];
   momentum = Conductivity[h0[0.1], FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0, "Symmetries" -> {(Mod[#, 6] + 1 &) -> 1}], Identity, "Period" -> 6];
   {Abs[s["DrudeWeight"] - (-e[0.1 + 2 d] + 16 e[0.1 + d] - 30 e[0.1] + 16 e[0.1 - d] - e[0.1 - 2 d])/(12 d^2)/6] < 10^-6, Abs[Total[s["Residues"]][[1, 1]] - FockExpectation[CurrentOperator[h0[0.1], {Identity, Identity}, "Period" -> 6], v, sectors]/6] < 10^-10,
    Abs[s["DrudeWeight"] - momentum["DrudeWeight"]] < 10^-10}], {True, True, True}, TestID -> "Conductivity: Kohn's formula, the sum rule, a sector with a momentum"]
(* electrons in the bands of a Chern insulator, 3 x 3 cells, against the Kubo formula of the bands *)
VerificationTest[Module[{o = {"A", "B"}, sites = Tuples[{Range[0, 2], Range[0, 2]}], hop, h0, bands, r, p = PauliMatrix, twist = {0.1, 0.2}},
   DeclareModeLabels[{"Site", "Orbital"}]; hop[a_, x_, y_] := Sum[a[[i, j]] cDag[x, o[[i]]] ** c[y, o[[j]]], {i, 2}, {j, 2}];
   h0 = N[Sum[PlusHC[E^(-I twist[[1]]) hop[(p[3] + I p[1])/2, Mod[x + {1, 0}, 3], x] + E^(-I twist[[2]]) hop[(p[3] + I p[2])/2, Mod[x + {0, 1}, 3], x]] - hop[p[3], x, x], {x, sites}]];
   (* three electrons, in the three lowest states of the lower band *)
   bands = 2 Pi/9 Total[Last /@ TakeSmallestBy[Flatten[Table[Module[{k = 2 Pi {a, b}/3 + twist, e, v, x, y}, {e, v} = Eigensystem[N[Sin[k[[1]]] p[1] + Sin[k[[2]]] p[2] + (Cos[k[[1]]] + Cos[k[[2]]] - 1) p[3]]]; v = v[[Ordering[Re[e]]]]; e = Sort[Re[e]];
       {x, y} = Conjugate[v] . # . Transpose[v] & /@ {Cos[k[[1]]] p[1] - Sin[k[[1]]] p[3], Cos[k[[2]]] p[2] - Sin[k[[2]]] p[3]}; {e[[1]], Re[-I (x[[1, 2]] y[[2, 1]] - y[[1, 2]] x[[2, 1]])]/(e[[1]] - e[[2]])^2}], {a, 0, 2}, {b, 0, 2}], 1], First, 3]];
   r = Conductivity[h0, FockSector[FockSpace[sites, "Orbitals" -> o, "Spins" -> None], "N" -> 3], {First, Last}, "Period" -> 3]["HallConductivity"]; DeclareModeLabels[{"Site", "Spin"}];
   Abs[bands] > 0.1 && Abs[r - bands] < 10^-8], True, TestID -> "Conductivity: the Hall conductivity of a Chern insulator"]

(* ---------- the self-energy ---------- *)
VerificationTest[Module[{modes = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2], g}, g = LehmannGreen[dimer, two, modes, "Assumptions" -> positive];
   {Simplify[LehmannSelfEnergy[g, -t bond[1, 2], z] - DiagonalMatrix[U^2/4/{z - 3 t, z + 3 t}]], LehmannSelfEnergy[LehmannGreen[dimer /. values, two, {1}], -t bond[1, 2], z]}],
  {{{0, 0}, {0, 0}}, $Failed}, {LehmannSelfEnergy::modes}, TestID -> "LehmannSelfEnergy of the Hubbard dimer"]
