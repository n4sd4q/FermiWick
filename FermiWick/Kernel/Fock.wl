(* ::Package:: *)

(* FermiWick`Fock`: the operators of FermiWick as matrices on a fermionic Fock space, symmetry sectors, exact
   diagonalisation and Lehmann Green's functions.

   Conventions
   -----------
   The modes of a space are the ladder operators c[l1, l2, ...] of FermiWick: FockSpace[sites] has the modes c[i, s]
   (s = SpinUp, SpinDown), FockSpace[sites, "Orbitals" -> orbs] the modes c[i, o, s], and with "Spins" -> None the modes
   c[i] or c[i, o]. They are numbered site by site, then orbital by orbital, spin fastest:
       alpha = (site - 1) no nsp + (orbital - 1) nsp + spin ,
   the order of Tuples[{sites, orbitals, spins}] (and of ContractionTable).
   A basis state is a string of occupations (n_1, ..., n_M); its index in the full space is
       k = sum_alpha n_alpha 2^(M - alpha)          (0-based; mode 1 is the most significant bit)
   which is the order of Tuples[{0, 1}, M] and of KroneckerProduct of 2x2 blocks in the basis {|0>, |1>}.
   Jordan-Wigner sign: c_alpha |n> = (-1)^(sum_{beta < alpha} n_beta) |n - e_alpha>.

   FockMatrix reads an expression of FermiWick term by term: its composite and defined operators are written with c and
   cDag (ToLadderBasis), and every product, in the order written (no normal ordering), is a string of ladder operators
   applied to the basis states. All operators are SparseArray objects. A FockSector (fixed particle number, fixed S^z,
   or any set of occupation constraints) carries the list of its basis states, in increasing order of k, and every
   operator is built directly between two sectors, without ever forming the 2^M x 2^M matrix. Sectors with fixed N are
   enumerated bit by bit and indexed through the combinatorial number system, so that time and memory scale with the
   dimension of the sector, not with 2^M. All bit manipulations are vectorised (shifts, masks and table look-ups on
   packed arrays). *)

BeginPackage["FermiWick`Fock`", {"FermiWick`"}];

(* --------------------------------------------------- Fock spaces and sectors *)
FockSpace::usage = "FockSpace[sites] is the Fock space of spin-1/2 fermions on the sites, with the modes c[i, s]; \
FockSpace[sites, \"Orbitals\" -> {o1, ...}] has the modes c[i, o, s], and \"Spins\" -> None gives spinless modes c[i] (or \
c[i, o]); \"Spins\" -> {s1, s2} names the two spins (s1 is up). The modes are numbered site by site, then orbital, spin \
fastest. space[\"Modes\"] is the list of the modes, space[\"Dimension\"] the dimension 2^M.";
FockSpaceQ::usage = "FockSpaceQ[expr] is True for a FockSpace object.";
FockSector::usage = "FockSector[space, \"N\" -> n, \"Sz\" -> sz, \"Counts\" -> {{modes, n}, ...}] is the subspace of the basis states that \
satisfy all the given constraints: the particle number, the z component of the spin, the number of particles in a set of modes \
(given as ladder operators c[...] or as mode indices). FockSector[space] is the whole space. sector[\"Dimension\"] is its dimension. \
FockSector[space, ..., \"Symmetries\" -> {T1 -> \[Lambda]1, ...}] contains only the states that every permutation T of the sites multiplies by its eigenvalue \[Lambda]. T is a function \
site -> site, a list with the images of the sites or a list of rules, with T c^dagger_i T^-1 = c^dagger_T(i): the translation by one site multiplies a state of momentum k by E^(-I k).";
FockSectorQ::usage = "FockSectorQ[expr] is True for a FockSector object.";
ModeIndex::usage = "ModeIndex[space, c[l1, l2, ...]] is the index of a mode of the space (cDag[...] gives the same index); \
ModeIndex[space, l1, l2, ...] is the same with the labels. It gives $Failed with a message for a mode that is not in the space.";
OccupationBasis::usage = "OccupationBasis[space or sector] gives the occupation vectors of the basis states, in order.";
BasisState::usage = "BasisState[space or sector, occupations] gives the basis vector with the given occupation vector.";
StateToKet::usage = "StateToKet[space or sector, vector] writes a state as a combination of kets labelled by the local occupations \
(0, \[UpArrow], \[DownArrow], \[UpArrow]\[DownArrow] for spin 1/2).";

(* ----------------------------------------------------- operators as matrices *)
FockMatrix::usage = "FockMatrix[expr, target] is the matrix of an operator of FermiWick: ladder operators c, cDag, composite operators \
(nOp, SzOp, SpOp, DOp, Bdag, ...), operators defined with DefineOperator, products with ** in the order written, and commuting \
coefficients (numbers or symbols). target is a space, a sector (the image sector is found from the change of N, Sz and of every \
\"Counts\" constraint) or a pair {fromSector, toSector}. The labels of every operator must be those of modes of the space.";
FockExpectation::usage = "FockExpectation[expr, v, sector] is the expectation value <v| expr |v> of an operator of FermiWick in the \
normalised state v of the sector (or space).";
ReducedDensityMatrix::usage = "ReducedDensityMatrix[v, target, sites] is the reduced density matrix \[Rho] of some sites in the normalised state v of a space or a sector, on the Fock space of those \
sites in the order given: Tr[\[Rho].FockMatrix[O, FockSpace[sites]]] is the expectation value of every operator O on them. The third argument can also be a list of modes c[...]. The sign that comes \
from the fermions of the other sites is taken into account.";
EntanglementEntropy::usage = "EntanglementEntropy[v, target, sites] is the von Neumann entropy -Tr[\[Rho] Log[\[Rho]]] of the ReducedDensityMatrix of some sites (or modes c[...]).";
ToPauliStrings::usage = "ToPauliStrings[expr, space] writes an operator with the Pauli matrices of the Jordan\[Dash]Wigner transformation, one for each mode of the space, in the order of \
space[\"Modes\"]: the association string -> coefficient, where \"XZYI\" has X on the first mode, Z on the second and Y on the third. The state of a mode is |0> when it is empty and |1> when it is occupied, so that \
c_a = Z_1 ... Z_(a-1) (X_a + I Y_a)/2. The coefficients can be symbols.";
FromPauliStrings::usage = "FromPauliStrings[<|\"XXI\" -> J, ...|>, space] writes a sum of Pauli strings, such as the Hamiltonian of a spin chain, with the fermions of the space by the Jordan\[Dash]Wigner \
transformation, in normal order. It is the inverse of ToPauliStrings.";
ToPauliStrings::string = "`1` is not a string of `2` characters among I, X, Y and Z.";
SpinSquared::usage = "SpinSquared[target] is S^2 (on the full space or on a sector with fixed N and/or Sz; two spins).";
ParticleHoleOperator::usage = "ParticleHoleOperator[space, first, last] is the unitary P of the particle-hole transformation of the modes \
first..last (all by default): P c_alpha P^-1 = c^dagger_alpha for those modes, with P = (sigma^x on each of them) times \
exp(-I Pi Sum_alpha (alpha - 1) n_alpha) on the image.";
TimeReversal::usage = "TimeReversal[space] gives <|\"U\" -> U, \"Apply\" -> f, \"Inverse\" -> finv|>: the antiunitary T = U K for spin-1/2 \
fermions, with f[v] = U.Conjugate[v].";
(* --------------------------------------------- spectra and Green's functions *)
SectorBlock::usage = "SectorBlock[H, sector] extracts from a full-space matrix H the block of the sector.";
LowestStates::usage = "LowestStates[H, sector, k] gives {energies, vectors} of the k lowest eigenstates of an operator of FermiWick in a sector. When H conserves the number of electrons of \
each spin the ground state (k = 1) of a large sector with fixed \"N\" and \"Sz\" is found without the matrix of H; if the sector is larger than $FockMatrixLimit its vector is a FockState. \
LowestStates[H, k] is the same for a Hermitian matrix H (dense below \
$FockDenseLimit; above, the ground state alone, k = 1, by the Lanczos recursion, and more states by Arnoldi, run from several \
starting vectors, with H diagonalised in their span, so that degenerate multiplets are complete).";
FockState::usage = "FockState[...] is a state of a sector with more than $FockMatrixLimit states, as LowestStates gives it: a matrix, whose rows are the configurations of the electrons with spin down and whose \
columns are those of spin up. FockExpectation[expr, state] is an expectation value in it.";
LehmannGreen::usage = "LehmannGreen[H, space, modes] computes the single-particle Green's function of the number-conserving Hamiltonian H on the whole \
Fock space, in the Lehmann representation: G_ab(z) = Sum_{n, m} (w_n + w_m) <n|c_a|m> <m|c_b^dagger|n> / (z - (E_m - E_n)), for the modes a, b in modes \
(ladder operators c[...], linear combinations of them, or mode indices). H is an expression of FermiWick, a matrix on the whole space or a function sector -> matrix, with numbers or \
with symbols (small clusters: every sector is diagonalised exactly). \"Temperature\" -> T weights the states with e^(-(E - \[Mu] N)/T)/Z, T a number or a \
symbol; at T = 0 (the default) G_ab(z) = <c_a (z - H + E0)^-1 c_b^dagger> + <c_b^dagger (z + H - E0)^-1 c_a>, averaged over the degenerate ground \
multiplet (with symbols, the lowest level for every value allowed by \"Assumptions\"). \"ChemicalPotential\" -> \[Mu] uses H - \[Mu] N. The result is an \
association with \"Temperature\", \"Poles\", \"Residues\", \"Modes\" and, when they are defined, \"GroundEnergy\", \"GroundSectors\", \"Degeneracy\" and \
\"GrandPotential\" (-T Log[Z]). Other options: \"N\" (the particle numbers that carry weight, default All), \"UseSz\" (work in (N, Sz) sectors; Automatic \
checks that H conserves Sz), \"Tolerance\" (energies closer than this, in units of the smallest coefficient of H, are one level, 10^-9), \"ResidueCutoff\" (smaller residues are dropped, 10^-12). \
LehmannGreen[H, sector, modes] is the Green's function at zero temperature in the ground state of a sector: by the \
Lanczos recursion, with matrices on the sector and on its neighbours only, or without matrices when H conserves the number of electrons of each spin, so that it reaches much larger clusters; \
\"Steps\" (200) is the number of steps, more of them for a smaller broadening. In a sector with \"Symmetries\" a mode leads to the states with the symmetries that it has: c_k has the translations, c_i \
has not.";
LehmannCorrelation::usage = "LehmannCorrelation[H, sector, {A1, ...}] is the dynamical correlation function of some operators at zero temperature, C_ab(z) = <A_a^\[Dagger] (z - H + E0)^-1 A_b> in the ground state of a sector, in \
the form of LehmannGreen: the poles are the energies E_n - E0 of the states that the operators excite. With SpectralFunction it is \[CapitalSigma]_n |<n|A|0>|^2 \[Delta](\[Omega] - E_n + E0): the dynamical structure factor for \
A = \[CapitalSigma]_i e^(-I q.r_i) SzOp[i], the charge response for nTotOp in its place, the optical conductivity for the current. Each A must lead to one sector; it need not conserve the number of electrons. Option \"Steps\" (200), as in LehmannGreen.";
SpectralFunction::usage = "SpectralFunction[g, \[Omega], \[Eta]] = -Im Tr G(\[Omega] + I \[Eta])/Pi, the spectral function of the Green's function g given by LehmannGreen, summed over its \
modes, with the broadening \[Eta]; \[Omega] is a number or a list of numbers.";
(* ------------------------------------------- thermodynamics, linear response *)
Thermodynamics::usage = "Thermodynamics[H, space, T, \[Mu]] gives the thermodynamic quantities of the number-conserving Hamiltonian H in the grand-canonical ensemble, exact on a finite cluster, as an association: \"GrandPotential\", \
\"ParticleNumber\", \"Energy\" (the average of H), \"Entropy\", \"HeatCapacity\" (T dS/dT at a constant number of particles), \"Compressibility\" (dN/d\[Mu]) and \"SpinSusceptibility\" (the derivative of the average of Sz with respect to a \
field that couples to it). They are those of the whole cluster, from the levels and their fluctuations, without numerical derivatives. T and \[Mu] are numbers, lists of numbers (every quantity is then a list) or symbols, H can have symbols; \[Mu] is 0 if it is not given. \
Options as PartitionFunction: \"N\" -> n is the canonical ensemble. With a FockSector in place of the space the ensemble has the states of the sector.";
ThermalExpectation::usage = "ThermalExpectation[expr, H, space, T, \[Mu]] is the average Tr e^(-(H - \[Mu] N)/T) expr/Z of an operator, or of a list of operators, at the temperature T (a number, a list of numbers or a symbol); at T = 0 it is the mean over \
the ground states. \[Mu] is a number, a list of numbers or a symbol. Options as PartitionFunction, and a FockSector can take the place of the space.";
StructureFactor::usage = "StructureFactor[O, v, sector, q] is the static structure factor of the operators O[r] of the sites, S(q) = \[CapitalSigma]_rr' e^(I q.(r - r')) <O[r]^\[Dagger] O[r']>/L, in the state v of a sector (or of a space). O chooses the channel: \
SzOp for the spin (antiferromagnetic at q = \[Pi], or {\[Pi], \[Pi]}), nTotOp for the charge, B for the pairs of a site, or any function of a site. StructureFactor[O, state, q] takes a FockState, StructureFactor[O, H, space, T, \[Mu], q] is at the temperature T (\[Mu] = 0 if it is left out), and \
StructureFactor[O, state, sites, q] is in a GaussianState. q is a number for sites on a line, a vector for sites {x, y}, or a list of them. Options: \"Positions\" (the position of a site, by default its label), \"Connected\" -> True (without the product of the averages, that is \
without the Bragg peaks), \"ChemicalPotential\".";
LehmannResponse::usage = "LehmannResponse[H, space, {A1, ...}] is the linear response of some operators, \[Chi]_ab(z) = -\[Integral]d\[Tau] e^(z \[Tau]) <T A_a^\[Dagger](\[Tau]) A_b(0)>_c, exact on a finite cluster: \[Chi]_ab(\[Omega] + I 0) is the change of the average of A_a^\[Dagger] \
when A_b is added to H with a small amplitude at the frequency \[Omega]. The result has the form of LehmannGreen, for GreenMatrix and SpectralFunction, and the key \"Static\", the response to a constant field in thermal equilibrium, which contains the \
Curie term, 1/T times the fluctuations inside the levels (infinite at T = 0 if the ground level is degenerate; in a sector there is only its ground state). With A = \[CapitalSigma]_i e^(I q.r_i) nTotOp[i]/Sqrt[L] it is the density response at q (the Lindhard function without interaction), with SzOp the spin susceptibility, with CurrentOperator that of the \
current. Options \"Temperature\" -> T, \"ChemicalPotential\" -> \[Mu] (T can be a list) and the others as LehmannGreen; LehmannResponse[H, sector, {A1, ...}] is the response of the ground state of a sector, on larger clusters.";
Conductivity::usage = "Conductivity[H, space, x] is the optical conductivity of a finite cluster along a direction, x the coordinate of a site as in CurrentOperator: an association with \"DrudeWeight\" (D), and with the poles and the residues of \
D/z + \[CapitalSigma]_p r_p/(z - p), so that \[Sigma](z) is I GreenMatrix[s, z] and its real part \[Pi] SpectralFunction[s, \[Omega], \[Eta]], in units of e^2/\[HBar] and per unit volume. Conductivity[H, space, {x, y}] is the tensor, and \"HallConductivity\" its \
antisymmetric part at zero frequency, in units of e^2/h. H is an expression of FermiWick. Options: \"Period\" as in CurrentOperator, \"Volume\" (the number of sites by default), and those of LehmannResponse; a sector in place of the space gives \
the conductivity of its ground state.";
PartitionFunction::usage = "PartitionFunction[H, space, T, \[Mu]] is the grand-canonical partition function Z = Tr e^(-(H - \[Mu] N)/T) of the \
number-conserving Hamiltonian H (an expression of FermiWick, a matrix on the whole space or a function sector -> matrix) on the whole Fock space of \
space; PartitionFunction[H, space, T] has \[Mu] = 0. With symbols in H, T or \[Mu] the result is exact, a sum of exponentials over the levels, to be \
differentiated: the grand potential \[CapitalOmega] = -T Log[Z], the entropy -D[\[CapitalOmega], T], the particle number -D[\[CapitalOmega], \[Mu]]. Options: \"N\" (the \
particle numbers kept, default All: one number gives the canonical ensemble), \"UseSz\", \"Assumptions\", \"Tolerance\".";
GrandPotential::usage = "GrandPotential[H, space, T, \[Mu]] is \[CapitalOmega] = -T Log[Z], with Z = PartitionFunction[H, space, T, \[Mu]]; with numbers it is \
computed from the lowest level, without overflow at low temperature, and at T = 0 it is the lowest value of H - \[Mu] N. Options as PartitionFunction.";
GreenMatrix::usage = "GreenMatrix[g, z] evaluates the Green's function g returned by LehmannGreen at the complex frequency z, or at a list of frequencies (a list of matrices); it does the same for the results of LehmannCorrelation, LehmannResponse and Conductivity.";
LehmannSelfEnergy::usage = "LehmannSelfEnergy[g, H0, z] is the self-energy \[CapitalSigma](z) = z - h - G(z)^-1 of the Green's function g returned by LehmannGreen, a matrix between its modes; h is the matrix of the quadratic Hamiltonian H0 \
(the hopping, for instance; the chemical potential of g is taken into account), which must not join these modes to others; or the Green's function without interaction takes the place of H0. z can be a list of frequencies. Its poles are the zeros of G.";
(* --------------------------------------------------- effective Hamiltonians *)
SchriefferWolff::usage = "SchriefferWolff[H, U, n] is the effective Hamiltonian of H at large U, with one electron per site, to order n in the terms of H \
that do not contain U: H_eff = P e^S H e^-S P, where P projects on the lowest level of the terms proportional to U. For the Hubbard model it is a spin \
Hamiltonian with all the couplings up to t^n/U^(n-1), written with SdotS (and SdotScrossS, when time reversal is broken); without the symmetry under spin \
rotations it is written with SzOp, SpOp and SmOp. SchriefferWolff[H, U, {n}] is the term of order n alone. SchriefferWolff[{H0, V}, P, n] is the general case: a large part H0, a perturbation V, and the \
projector P on the states at low energy, which have the same energy in H0 (P can also be a FockSector, the one that contains them); with P = SingleOccupationProjector on an impurity it gives the Kondo coupling from \
the Anderson model. The modes can be c[i, s], c[i] without spin, c[i, f] with any \
number of flavours, c[i, o, s] with orbitals. H is an expression of FermiWick on a finite cluster, of first degree in U, with exact coefficients (numbers or real symbols); its terms proportional to U (or H0) must be diagonal in the occupations of the \
modes. Options: \"N\" (the number of electrons, by default one per site) and \"Matrix\" (True: {matrix, occupations}, the matrix between the states of the \
lowest level and their occupations, also when these are not one electron per site).";
(* -------------------------------------------------- the cache and the limits *)
ClearFockCache::usage = "ClearFockCache[] forgets the sectors built so far (they are cached by space and constraints) and the last ground state.";
$FockFullLimit::usage = "$FockFullLimit is the largest number of modes for which sectors without a fixed particle number, which need the \
whole space, are built (default 24).";
$FockMatrixLimit::usage = "$FockMatrixLimit is the largest dimension of the sectors, without their symmetries, whose states are listed from the start (default 2 10^6). In the larger ones LowestStates and \
LehmannGreen work without the list; the other functions make it when they need it.";
$FockDenseLimit::usage = "$FockDenseLimit is the largest dimension of the matrices that LowestStates diagonalises densely (default 3000).";

Begin["`Private`"];
$FockDenseLimit = 3000;
$FockMatrixLimit = 2 10^6;

(* ================================================================= spaces ================================================================= *)
Options[FockSpace] = {"Orbitals" -> None, "Spins" -> {"\[UpArrow]", "\[DownArrow]"}};
FockSpace[sites_List, opts : OptionsPattern[]] := Module[{orbs = OptionValue["Orbitals"], spins = OptionValue["Spins"], lists, m},
   If[! (orbs === None || ListQ[orbs] && orbs =!= {}) || ! (spins === None || ListQ[spins] && spins =!= {}) || sites === {},
    Message[FockSpace::args, {sites, opts}]; Return[$Failed]];
   lists = DeleteCases[{sites, orbs, spins}, None];
   m = Times @@ Length /@ lists;
   FockSpace[<|"Sites" -> sites, "Orbitals" -> orbs, "Spins" -> spins,
     "Shape" -> {Length[sites], If[orbs === None, 1, Length[orbs]], If[spins === None, 1, Length[spins]]}, "Count" -> m,
     "Dimension" -> 2^m, "Labels" -> Tuples[lists], "Modes" -> Apply[c, Tuples[lists], {1}], "Weights" -> 2^(m - Range[m]),
     "Index" -> AssociationThread[Tuples[lists], Range[m]]|>]];
FockSpace[a_Association][key_String] := a[key];
FockSpaceQ[FockSpace[_Association]] = True; FockSpaceQ[_] = False;
FockSpace /: MakeBoxes[s : FockSpace[a_Association], fmt_] :=
  BoxForm`ArrangeSummaryBox[FockSpace, s, None, {BoxForm`SummaryItem[{"Modes: ", a["Count"]}], BoxForm`SummaryItem[{"Dimension: ", a["Dimension"]}]},
   {BoxForm`SummaryItem[{"Sites: ", a["Sites"]}], BoxForm`SummaryItem[{"Orbitals: ", a["Orbitals"]}], BoxForm`SummaryItem[{"Spins: ", a["Spins"]}]}, fmt];
FockSpace::args = "FockSpace[sites, \"Orbitals\" -> orbitals, \"Spins\" -> spins] with a non-empty list of sites, and None or a non-empty \
list for the orbitals and the spins; got `1`.";

(* the labels of a mode are those of c in FermiWick, matched literally *)
modeOf[a_Association, labels_List] := Lookup[a["Index"], Key[labels], Missing[]];
ModeIndex[FockSpace[a_Association], (c | cDag)[labels___]] := ModeIndex[FockSpace[a], labels];
ModeIndex[FockSpace[a_Association], labels___] := With[{p = modeOf[a, {labels}]},
   If[MissingQ[p], Which[
     a["Shape"][[3]] == 1 && MatchQ[{labels}, {___, "\[UpArrow]" | "\[DownArrow]"}], Message[ModeIndex::spinless, c[labels]],
     MatchQ[First[a["Sites"]], _List] && ! MatchQ[First[{labels}], _List], Message[ModeIndex::list, c[labels]],
     True, Message[ModeIndex::label, c[labels]]]; $Failed, p]];
ModeIndex::label = "`1` is not a mode of the space.";
ModeIndex::spinless = "`1` is not a mode of the space, which has no spin: the density of the site i is there cDag[i] ** c[i].";
ModeIndex::list = "`1` is not a mode of the space, whose sites are lists. DOp and the projectors read a list {a, b} as the two sites a and b: write the repulsion of the site {a, b} with nTotOp[{a, b}].";
(* mode indices or ladder operators -> indices; a failure throws *)
modeIndices[sp_, l_List] := Map[If[IntegerQ[#], #, With[{p = ModeIndex[sp, #]}, If[p === $Failed, Throw[$Failed, fwFail], p]]] &, l];

(* ================================================================= checks ================================================================= *)
modesOK[m_, ops_List] := VectorQ[ops, IntegerQ[#] && # != 0 && Abs[#] <= m &];
checkOps[head_, m_, ops_] := If[modesOK[m, ops], True, Message[head::mode, ops, m]; False];
FockMatrix::mode = "The operator string `1` must contain nonzero integers with absolute value at most the number of modes, `2`.";
LehmannGreen::mode = "Mode indices `1` must be integers between 1 and `2`.";
posModesOK[head_, m_, al_List] := If[VectorQ[al, IntegerQ[#] && 1 <= # <= m &], True, Message[head::mode, al, m]; False];
spinCheck[head_, t_] := If[spaceOf[t]["Shape"][[3]] == 2, True, Message[head::spin]; False];
SpinSquared::spin = "Spin operators need exactly two spins (the first is up).";

(* ================================================================= bits =================================================================== *)
(* BitGet and DigitCount are not vectorised; shifts, masks and table look-ups on packed arrays are. *)
pop16 = Module[{p = {0}}, Do[p = Join[p, p + 1], {16}]; Developer`ToPackedArray[p]];
popCount[k_] := Module[{n = pop16[[BitAnd[k, 65535] + 1]], r = BitShiftRight[k, 16]},
   While[Max[r] > 0, n += pop16[[BitAnd[r, 65535] + 1]]; r = BitShiftRight[r, 16]]; n];
bitsOf[m_, k_, al_] := BitAnd[BitShiftRight[k, m - al], 1];          (* occupation of mode al in the states k *)
maskOf[m_, modes_List] := Total[2^(m - Union[modes])];
countIn[m_, k_, modes_List] := If[modes === {}, 0 k, popCount[BitAnd[k, maskOf[m, modes]]]];

(* all m-bit integers with n bits set, in increasing order, built bit by bit (never enumerates 2^m states) *)
combinations[m_, n_] := Module[{A = <|0 -> {0}|>},
   If[n < 0 || n > m, Return[Developer`ToPackedArray[{}, Integer]]];
   Do[A = Association@Table[q -> Join[Lookup[A, q, {}], Lookup[A, q - 1, {}] + 2^(mp - 1)], {q, Max[0, n - (m - mp)], Min[n, mp]}], {mp, m}];
   Developer`ToPackedArray[A[n]]];
(* rank of k among the m-bit integers with the same number of bits set, in increasing order (combinatorial number system):
   r = Sum_i Binomial[p_i, i] over the set bits p_1 < p_2 < ... It is read 12 bits at a time: the bits of a chunk with j set bits
   below it give Sum_i Binomial[p_i, j + i], tabulated for every value of the chunk and every j (rankTables). *)
rankTables[m_] := rankTables[m] = Table[Module[{w = Min[12, m - 12 c], v, bits, cum},
     v = Range[0, 2^w - 1]; bits = Table[BitAnd[BitShiftRight[v, q], 1], {q, 0, w - 1}]; cum = Accumulate[bits];
     Developer`ToPackedArray[Flatten[Transpose[Table[Total[Table[bits[[q + 1]] Binomial[12 c + q, j + cum[[q + 1]]], {q, 0, w - 1}]], {j, 0, m}]]]]],
    {c, 0, Ceiling[m/12] - 1}];
combRank[m_, k_] := Module[{cnt = 0 k, r = 0 k, v, tabs = rankTables[m]},
   Do[v = BitAnd[BitShiftRight[k, 12 (ch - 1)], 4095]; r += tabs[[ch]][[v (m + 1) + cnt + 1]]; cnt += pop16[[v + 1]], {ch, Length[tabs]}]; r];

(* ================================================================= sectors ================================================================ *)
$FockFullLimit = 24;
Options[FockSector] = {"N" -> All, "Sz" -> All, "Counts" -> {}, "Symmetries" -> {}};
FockSector[sp : FockSpace[a_Association], opts : OptionsPattern[]] := Catch[
   With[{key = {sp, OptionValue["N"], OptionValue["Sz"], countsOf[sp, OptionValue["Counts"]], symmetriesOf[sp, OptionValue["Symmetries"]]}},
    If[KeyExistsQ[$sectorCache, key], $sectorCache[key],
     With[{r = makeSector @@ key}, If[FockSectorQ[r], $sectorCache[key] = r]; r]]], fwFail];     (* failures are not cached *)
(* "Counts": the modes as ladder operators or indices *)
countsOf[sp_, cnt_] := If[MatchQ[cnt, {{_List, _Integer} ...}], {modeIndices[sp, #[[1]]], #[[2]]} & /@ cnt, cnt];
$sectorCache = <||>;
ClearFockCache[] := ($sectorCache = <||>; $lastGround = <||>;);
$lastGround = <||>;
makeSector[sp : FockSpace[a_Association], n_, sz_, cnt_, {}] := Module[{m = a["Count"], idx, keep, lookup},
   If[! (n === All || IntegerQ[n]), Message[FockSector::opt, "N", n]; Return[$Failed]];
   If[! (sz === All || IntegerQ[2 sz]), Message[FockSector::opt, "Sz", sz]; Return[$Failed]];
   If[! MatchQ[cnt, {{{___Integer}, _Integer} ...}] || ! AllTrue[Flatten[cnt[[All, 1]]], 1 <= # <= m &],
    Message[FockSector::counts, cnt, m]; Return[$Failed]];
   If[sz =!= All && a["Shape"][[3]] =!= 2, Message[FockSector::spin]; Return[$Failed]];
   If[n === All && m > $FockFullLimit, Message[FockSector::big, m, $FockFullLimit]; Return[$Failed]];
   (* a large sector with a given number of electrons of each spin is not listed: LowestStates and LehmannGreen do without the list, the other functions make it (toSector) *)
   If[! TrueQ[$listAll] && a["Shape"][[3]] === 2 && cnt === {} && IntegerQ[n] && sz =!= All && IntegerQ[n/2 + sz] && Binomial[m/2, n/2 + sz] Binomial[m/2, n/2 - sz] > $FockMatrixLimit,
    Return[FockSector[<|"Space" -> sp, "Indices" -> None, "Lookup" -> None, "Dimension" -> Binomial[m/2, n/2 + sz] Binomial[m/2, n/2 - sz],
       "Constraints" -> <|"N" -> n, "Sz" -> sz, "Counts" -> cnt|>|>]]];
   If[n =!= All && Binomial[m, n] > 10^8, Message[FockSector::list, Binomial[m, n]]; Return[$Failed]];
   idx = If[n === All, Developer`ToPackedArray[Range[0, 2^m - 1]], combinations[m, n]];
   keep = ConstantArray[1, Length[idx]];
   If[sz =!= All, keep *= 1 - Unitize[countIn[m, idx, Range[1, m, 2]] - countIn[m, idx, Range[2, m, 2]] - 2 sz]];
   Do[keep *= 1 - Unitize[countIn[m, idx, cc[[1]]] - cc[[2]]], {cc, cnt}];
   If[Min[keep] == 0, idx = Pick[idx, keep, 1]];
   (* position look-up: through the rank in the fixed-N sector (array of size Binomial[m, n]) or, without N, an array of size 2^m *)
   lookup = Which[
     n =!= All && Length[idx] == Binomial[m, n], None,
     n =!= All, Module[{map = ConstantArray[0, Binomial[m, n]]}, map[[combRank[m, idx] + 1]] = Range[Length[idx]]; Developer`ToPackedArray[map]],
     True, Module[{map = ConstantArray[0, 2^m]}, map[[idx + 1]] = Range[Length[idx]]; Developer`ToPackedArray[map]]];
   FockSector[<|"Space" -> sp, "Indices" -> Developer`ToPackedArray[idx], "Lookup" -> lookup, "Dimension" -> Length[idx],
     "Constraints" -> <|"N" -> n, "Sz" -> sz, "Counts" -> cnt|>|>]];
FockSector::spin = "\"Sz\" needs exactly two spins.";
FockSector::list = "The matrices of this sector need a list of `1` states: only LowestStates[H, sector, 1] and LehmannGreen work without it, for an H that conserves the number of electrons of each spin.";
FockSector::opt = "Invalid value of \"`1`\": `2`.";
FockSector::counts = "\"Counts\" must be a list {{modes, n}, ...} with modes of the space (`2` modes); got `1`.";
FockSector::big = "A sector without fixed \"N\" on `1` modes needs the whole space; this is allowed up to $FockFullLimit = `2` modes.";
FockSector[a_Association][key_String] := a[key];
FockSectorQ[FockSector[_Association]] = True; FockSectorQ[_] = False;
FockSector /: MakeBoxes[s : FockSector[a_Association], fmt_] :=
  BoxForm`ArrangeSummaryBox[FockSector, s, None, {BoxForm`SummaryItem[{"Dimension: ", a["Dimension"]}],
    BoxForm`SummaryItem[{"Constraints: ", shownConstraints[a]}]}, {}, fmt];
(* those that are set; of the symmetries only the eigenvalues *)
shownConstraints[a_] := MapAt[Last /@ # &, Select[a["Constraints"], # =!= All && # =!= {} &], If[KeyExistsQ[a["Constraints"], "Symmetries"], {Key["Symmetries"]}, {}]];

(* 1-based positions of the states k in the sector, 0 for the states that are not in it *)
positionsIn[s_FockSector, k_] := Module[{m = s["Space"]["Count"], n = s["Constraints"]["N"], lk = s["Lookup"], ok, r},
   If[n === All, lk[[k + 1]],
    ok = 1 - Unitize[popCount[k] - n];
    r = Clip[combRank[m, k], {0, Binomial[m, n] - 1}];
    ok If[lk === None, r + 1, lk[[r + 1]]]]];

(* a sector with the list of its states *)
toSector[s_FockSector] := If[! largeQ[s], s, With[{key = {"list", s}}, If[KeyExistsQ[$sectorCache, key], $sectorCache[key],
      With[{r = Block[{$listAll = True}, makeSector[s["Space"], s["Constraints"]["N"], s["Constraints"]["Sz"], s["Constraints"]["Counts"], symmetryKey[s]]]},
       If[FockSectorQ[r], $sectorCache[key] = r, Throw[$Failed, fwFail]]]]]];
largeQ[s_FockSector] := s["Indices"] === None;
symmetryKey[s_FockSector] := Lookup[s["Constraints"], "Symmetries", {}];
symmetricQ[FockSector[a_Association]] := KeyExistsQ[a, "Parent"]; symmetricQ[_] := False;
toSector[sp_FockSpace] := With[{r = FockSector[sp]}, If[FockSectorQ[r], r, Throw[$Failed, fwFail]]];   (* caught by the public functions *)
spaceOf[s_FockSector] := s["Space"];
spaceOf[sp_FockSpace] := sp;
spaceOf[{s_, _}] := spaceOf[s];

(* sector reached from s by an operator that changes N by dn and Sz by dsz; "Counts" constraints are dropped *)
shiftSector[s_FockSector, dn_, dsz_] := Module[{cs = s["Constraints"]},
   If[(cs["N"] === All || dn == 0) && (cs["Sz"] === All || dsz == 0) && cs["Counts"] === {}, s,
    toSector[FockSector[s["Space"], "N" -> If[cs["N"] === All, All, cs["N"] + dn], "Sz" -> If[cs["Sz"] === All, All, cs["Sz"] + dsz]]]]];
(* sector reached from s by the string ops: N, Sz and every count are shifted by the exact change the string produces *)
targetSector[s_FockSector, ops_List] := Module[{cs = s["Constraints"], dn = opDeltaN[ops], dsz = opDeltaSz[s["Space"], ops], dc},
   dc = Table[Total[Sign[Select[ops, MemberQ[cc[[1]], Abs[#]] &]]], {cc, cs["Counts"]}];
   If[(cs["N"] === All || dn == 0) && (cs["Sz"] === All || dsz == 0) && AllTrue[dc, # == 0 &], s,
    toSector[FockSector[s["Space"], "N" -> If[cs["N"] === All, All, cs["N"] + dn], "Sz" -> If[cs["Sz"] === All, All, cs["Sz"] + dsz],
      "Counts" -> MapThread[{#1[[1]], #1[[2]] + #2} &, {cs["Counts"], dc}]]]]];

OccupationBasis[t : (_FockSpace | _FockSector)] := With[{s = toSector[t]}, IntegerDigits[s["Indices"], 2, s["Space"]["Count"]]];
BasisState[t : (_FockSpace | _FockSector), occ_List] := Module[{s = toSector[t], k, p},
   If[! (VectorQ[occ, MatchQ[#, 0 | 1] &] && Length[occ] == s["Space"]["Count"]), Message[BasisState::occ, occ, s["Space"]["Count"]]; Return[$Failed]];
   k = First[positionsIn[parentOf[s], {FromDigits[occ, 2]}]];
   (* with symmetries: the state of the orbit of the occupations, with the phase that these have in it *)
   p = Which[k == 0, {}, symmetricQ[s], Flatten[s["Orbits"][[k]]["NonzeroPositions"]], True, {k}];
   If[p === {}, Message[BasisState::out]; Return[$Failed]];
   SparseArray[p -> If[symmetricQ[s], Conjugate[s["Orbits"][[k, First[p]]]], 1], {s["Dimension"]}]];
BasisState::occ = "`1` is not a list of `2` occupations 0 or 1.";
BasisState::out = "The state is not in the sector.";

(* ================================================================= ladder strings ========================================================= *)
(* apply the operator string ops (right to left) to the states cur0; pos0 is carried along (the source positions).
   Returns {pos kept, image states, sign}. *)
applyString[m_, ops_List, cur0_, pos0_] := Module[{pos = pos0, cur = cur0, sg = ConstantArray[1, Length[cur0]], b, sel, a, par},
   Do[
    a = Abs[o];
    b = BitAnd[BitShiftRight[cur, m - a], 1];
    sel = If[o > 0, 1 - b, b];                                       (* creation needs an empty mode, annihilation an occupied one *)
    If[Min[sel] == 0, {pos, cur, sg} = Pick[#, sel, 1] & /@ {pos, cur, sg}];
    par = BitAnd[popCount[BitShiftRight[cur, m - a + 1]], 1];       (* Jordan-Wigner: modes beta < alpha are the higher bits *)
    sg = sg (1 - 2 par);
    cur = If[o > 0, cur + 2^(m - a), cur - 2^(m - a)],
    {o, Reverse[ops]}];
   {pos, cur, sg}];

opDeltaN[ops_] := Total[Sign[ops]];
opDeltaSz[sp_, ops_] := If[sp["Shape"][[3]] == 2, Total[Sign[#] If[OddQ[Abs[#]], 1/2, -1/2] & /@ ops], 0];
(* a string that creates and annihilates every mode equally often maps each basis state on itself *)
diagonalStringQ[ops_List] := AllTrue[Values[GroupBy[ops, Abs, Total[Sign[#]] &]], # == 0 &];

(* matrix elements of the string ops from the sector "from" to the sector "to": {{row, column} pairs, values} *)
ladderRules[{from_FockSector, to_FockSector}, ops_List] := Module[{m = from["Space"]["Count"], src, img, sg, rows, keep},
   If[from["Dimension"] == 0 || to["Dimension"] == 0, Return[{{}, {}}]];
   {src, img, sg} = applyString[m, ops, from["Indices"], Range[from["Dimension"]]];
   If[src === {}, Return[{{}, {}}]];
   If[from === to && diagonalStringQ[ops], Return[{Transpose[{src, src}], sg}]];          (* no look-up of the images *)
   rows = positionsIn[to, img];
   keep = Unitize[rows];
   If[Total[keep] == 0, {{}, {}}, {Transpose[{Pick[rows, keep, 1], Pick[src, keep, 1]}], Pick[sg, keep, 1]}]];
(* SparseArray that adds repeated entries instead of keeping the first one *)
summedSparse[pos_, vals_, dims_] := If[pos === {}, SparseArray[{}, dims],
   Module[{old = "TreatRepeatedEntries" /. ("SparseArrayOptions" /. SystemOptions["SparseArrayOptions"])},
    Internal`WithLocalSettings[SetSystemOptions["SparseArrayOptions" -> {"TreatRepeatedEntries" -> 1}],
     SparseArray[pos -> vals, dims], SetSystemOptions["SparseArrayOptions" -> {"TreatRepeatedEntries" -> old}]]]];
ladderMatrix[{from_FockSector, to_FockSector}, ops_List] := With[{r = ladderRules[{from, to}, ops]},
   If[r[[1]] === {}, SparseArray[{}, {to["Dimension"], from["Dimension"]}], SparseArray[r[[1]] -> r[[2]], {to["Dimension"], from["Dimension"]}]]];
pairQ[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}] := If[spaceOf[from] === spaceOf[to], True,
   Message[FockMatrix::space]; False];
pairQ[_] = False;
FockMatrix::space = "The two sectors belong to different spaces.";
ladder[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}, ops_List] :=
  If[pairQ[{from, to}] && checkOps[FockMatrix, spaceOf[from]["Count"], ops], ladderMatrix[{toSector[from], toSector[to]}, ops], $Failed];
ladder[t : (_FockSpace | _FockSector), ops_List] := If[! checkOps[FockMatrix, spaceOf[t]["Count"], ops], $Failed,
   With[{s = toSector[t]}, ladderMatrix[{s, targetSector[s, ops]}, ops]]];

(* fockOperator[target, {{coefficient, string}, ...}]: a sum of strings in one pass, all matrix elements collected and summed in a
   single SparseArray (ladder[target, string] is one string).
   The target is the sector reached by the strings; when they reach different sectors only through "Counts" constraints, the
   target is the (N, Sz) sector without them. *)
termsOK[m_, terms_] := If[MatchQ[terms, {{_, _List} ...}] && AllTrue[terms[[All, 2]], modesOK[m, #] &], True,
   Message[FockMatrix::terms]; False];
FockMatrix::terms = "Terms must be {coefficient, operator string} with nonzero mode indices up to the number of modes.";
fockOperator[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}, terms_List] :=
  If[pairQ[{from, to}] && termsOK[spaceOf[from]["Count"], terms], sumOfStrings[toSector[from], toSector[to], terms], $Failed];
fockOperator[t : (_FockSpace | _FockSector), terms_List] := Module[{s, targets, dn, dsz},
   If[! termsOK[spaceOf[t]["Count"], terms], Return[$Failed]];
   s = toSector[t];
   If[terms === {}, Return[SparseArray[{}, {s["Dimension"], s["Dimension"]}]]];
   targets = DeleteDuplicates[targetSector[s, #[[2]]] & /@ terms];
   If[Length[targets] > 1,
    {dn, dsz} = {DeleteDuplicates[opDeltaN /@ terms[[All, 2]]], DeleteDuplicates[opDeltaSz[s["Space"], #] & /@ terms[[All, 2]]]};
    If[Length[dn] > 1 || (s["Constraints"]["Sz"] =!= All && Length[dsz] > 1), Message[FockMatrix::mixed]; Return[$Failed]];
    targets = {shiftSector[s, First[dn], First[dsz]]}];
   sumOfStrings[s, First[targets], terms]];
(* The matrix elements are summed in batches of about $batchEntries: the memory is that of the result and of one batch, not that of
   all the matrix elements of all the strings together. The strings that map each state on itself (densities, interactions) are
   summed in one vector, the diagonal. *)
$batchEntries = 4 10^6;
sumOfStrings[s_FockSector, to_FockSector, terms_] :=
  Module[{d = s["Dimension"], dims = {to["Dimension"], s["Dimension"]}, total, diagonal = 0, positions, values, count = 0, size = 0, addBatch, r, v},
   total = SparseArray[{}, dims];
   addBatch[] := If[count > 0,
     total = total + summedSparse[Join @@ Array[positions, count], Join @@ Array[values, count], dims];
     Clear[positions, values]; count = size = 0];
   Do[
    If[s === to && d > 0 && diagonalStringQ[tm[[2]]],
     r = applyString[s["Space"]["Count"], tm[[2]], s["Indices"], Range[d]];                 (* {states kept, their images, signs} *)
     v = ConstantArray[0, d]; v[[r[[1]]]] = r[[3]]; diagonal = diagonal + tm[[1]] v,
     r = ladderRules[{s, to}, tm[[2]]];
     If[r[[1]] =!= {},
      count++; positions[count] = r[[1]]; values[count] = tm[[1]] r[[2]]; size += Length[r[[2]]];
      If[size > $batchEntries, addBatch[]]]],
    {tm, terms}];
   addBatch[];
   If[diagonal === 0, total, total + diagonalSparse[diagonal]]];
diagonalSparse[v_] := With[{p = Flatten[SparseArray[v]["NonzeroPositions"]]},       (* numbers or symbols *)
   If[p === {}, SparseArray[{}, {Length[v], Length[v]}], SparseArray[Transpose[{p, p}] -> v[[p]], {Length[v], Length[v]}]]];
FockMatrix::mixed = "All the terms must change N (and Sz, on a sector with fixed Sz) by the same amount: give the target {fromSector, toSector}.";

(* ================================================================= the symmetries of a sector =========================================== *)
(* A permutation T of the sites acts on the ladder operators, T c^+_i T^-1 = c^+_T(i), and on a state with the modes a_1 < a_2 < ... occupied, T |k> = s_T(k) |T k>, with a minus sign for every pair of
   modes that exchange their order. "Symmetries" -> {T -> lambda, ...} selects the states with T psi = lambda psi. They are fixed by their values on one state of each orbit of the group that the T generate:
   if h k = r, the smallest state of the orbit, then psi(k) = chi_h s_h(k) psi(r), where chi_h is the eigenvalue of h. An orbit has such a state if s_h(r) = chi_h for every h with h r = r. *)
FockSector::permutation = "`1` does not give a permutation of the sites `2`.";
FockSector::eigenvalue = "No state has these eigenvalues: a product of the permutations is the identity, and that of the eigenvalues is `1`.";
FockSector::broken = "The constraint \"Counts\" does not have the symmetries.";
FockSector::invariant = "The operator does not commute with the symmetries of the sector.";
(* {images of the sites as positions, eigenvalue} for each symmetry *)
symmetriesOf[sp_, sym_] := If[! MatchQ[sym, {(_ -> _) ...}], Message[FockSector::opt, "Symmetries", sym]; Throw[$Failed, fwFail],
   Module[{sites = sp["Sites"], images, positions}, Table[
     images = Which[MatchQ[s[[1]], {(_Rule | _RuleDelayed) ..}], Replace[sites, s[[1]], {1}], ListQ[s[[1]]], s[[1]], True, s[[1]] /@ sites];
     positions = Lookup[AssociationThread[sites, Range[Length[sites]]], images];
     If[Sort[positions] =!= Range[Length[sites]], Message[FockSector::permutation, s[[1]], sites]; Throw[$Failed, fwFail]];
     {positions, s[[2]]}, {s, sym}]]];
(* the group: {permutation of the modes, eigenvalue}, the identity first *)
symmetryGroup[sp_, sym_] := Module[{block = sp["Count"]/Length[sp["Sites"]], generators, elements, new, p, x},
   generators = {Flatten[Table[block (i - 1) + j, {i, #[[1]]}, {j, block}]], #[[2]]} & /@ sym;
   elements = <|Range[sp["Count"]] -> 1|>; new = Keys[elements];
   While[new =!= {}, new = Reap[Do[p = g[[1]][[e]]; x = g[[2]] elements[e];
        If[! KeyExistsQ[elements, p], elements[p] = x; Sow[p], If[Abs[N[elements[p] - x]] > 10^-9, Message[FockSector::eigenvalue, x/elements[p]]; Throw[$Failed, fwFail]]], {e, new}, {g, generators}]][[2]] /. {{l___}} :> {l}];
   KeyValueMap[List, elements]];
permuteStates[m_, p_, k_] := Module[{image = 0 k, exchanges = 0 k, b, later},
   Do[b = bitsOf[m, k, a]; image += b 2^(m - p[[a]]); later = Select[Range[a + 1, m], p[[#]] < p[[a]] &]; If[later =!= {}, exchanges += b countIn[m, k, later]], {a, m}];
   {image, 1 - 2 BitAnd[exchanges, 1]}];
(* for every state k: the smallest state of its orbit, the number of an element h of the group that leads there, and the sign s_h(k) *)
orbits[m_, k_, permutations_] := Module[{smallest = k, which = 0 k + 1, sign = 0 k + 1, image, s, less},
   Do[{image, s} = permuteStates[m, permutations[[g]], k]; less = UnitStep[smallest - image - 1];
    smallest += less (image - smallest); which += less (g - which); sign += less (s - sign), {g, 2, Length[permutations]}];
   {smallest, which, sign}];
(* the elements h with h r = r, as {number, chi_h s_h(r)}, for the states r whose orbit is not complete; the state has the symmetry if these factors are 1 *)
stabilisers[m_, r_, group_] := Module[{images = permuteStates[m, #, r] & /@ group[[All, 1]]},
   Table[{h, group[[h, 2]] images[[h, 2, j]]}, {j, Length[r]}, {h, Flatten[Position[images[[All, 1, j]], r[[j]], {1}, Heads -> False]]}]];
oneQ[x_] := Abs[N[x] - 1] < 10^-9;

makeSector[sp : FockSpace[a_Association], n_, sz_, cnt_, sym_] := Module[{parent = makeOrFind[sp, n, sz, cnt], group = symmetryGroup[sp, sym], constraints, m = a["Count"], k, smallest, which, sign, r, length, position,
    allowed, chi},
   If[! FockSectorQ[parent], Return[$Failed]];
   constraints = Append[parent["Constraints"], "Symmetries" -> sym];
   If[largeQ[parent], Return[FockSector[<|"Space" -> sp, "Indices" -> None, "Lookup" -> None, "Dimension" -> symmetricDimension[parent, group], "Constraints" -> constraints, "Parent" -> parent, "Group" -> group|>]]];
   k = parent["Indices"];
   If[cnt =!= {} && AnyTrue[group[[All, 1]], Min[positionsIn[parent, permuteStates[m, #, k][[1]]]] == 0 &], Message[FockSector::broken]; Return[$Failed]];
   {smallest, which, sign} = orbits[m, k, group[[All, 1]]]; r = Union[smallest]; chi = group[[All, 2]];
   length = Lookup[Counts[smallest], r];
   allowed = Table[length[[j]] == Length[group], {j, Length[r]}];
   With[{short = Flatten[Position[allowed, False]]}, If[short =!= {}, allowed[[short]] = AllTrue[#, oneQ[#[[2]]] &] & /@ stabilisers[m, r[[short]], group]]];
   {r, length} = {Pick[r, allowed], Pick[length, allowed]};
   position = Lookup[AssociationThread[r, Range[Length[r]]], smallest, 0];
   (* "Orbits": the states with the symmetry in the basis of the sector without it, a column chi_h s_h(k) for each orbit; to be divided by the square root of "Lengths" *)
   With[{keep = Flatten[Position[Unitize[position], 1]]}, FockSector[<|"Space" -> sp, "Indices" -> Developer`ToPackedArray[r], "Lookup" -> None, "Dimension" -> Length[r], "Constraints" -> constraints, "Parent" -> parent, "Group" -> group,
      "Orbits" -> If[keep === {}, SparseArray[{}, {Length[k], 0}], SparseArray[Transpose[{keep, position[[keep]]}] -> chi[[which[[keep]]]] sign[[keep]], {Length[k], Length[r]}]], "Lengths" -> length|>]]];
makeOrFind[sp_, n_, sz_, cnt_] := If[TrueQ[$listAll], toSector, Identity][FockSector[sp, "N" -> n, "Sz" -> sz, "Counts" -> cnt]];

(* the operators of FermiWick between sectors with symmetries: those between the sectors without, seen from the states with the symmetry *)
parentOf[t_] := If[symmetricQ[t], toSector[t]["Parent"], toSector[t]];
unfolded[v_, s_] := If[symmetricQ[s], With[{l = toSector[s]}, l["Orbits"] . (v/Sqrt[l["Lengths"]])], v];
between[{from_, to_}, m_] := Module[{r = m, numbers = ArrayQ[m, 2, MachineNumberQ], orbits, scale},
   orbits[s_] := If[numbers, N, Identity][s["Orbits"]]; scale[s_] := DiagonalMatrix[SparseArray[1/Sqrt[If[numbers, N, Identity][s["Lengths"]]]]];
   If[symmetricQ[from], With[{s = toSector[from]}, r = r . orbits[s] . scale[s]]]; If[symmetricQ[to], With[{s = toSector[to]}, r = scale[s] . (ConjugateTranspose[orbits[s]] . r)]]; r];
(* the eigenvalue x of an operator, T A T^-1 = x A, for a permutation p of the modes; None if it has none *)
operatorEigenvalue[terms_, p_] := Module[{a = nonzero[normalStrings[terms]], moved = nonzero[normalStrings[{#1, Sign[#2] p[[Abs[#2]]]} & @@@ terms]], ratios},
   If[Sort[Keys[moved]] =!= Sort[Keys[a]], None, ratios = Table[moved[x]/a[x], {x, Keys[a]}]; If[AllTrue[ratios, Abs[N[# - First[ratios]]] < 10^-9 &], First[ratios], None]]];
nonzero[a_] := Select[a, If[NumericQ[#], Abs[N[#]] > 10^-12, ! PossibleZeroQ[#]] &];
(* the sector reached from s by an operator, a sum of strings; None if there is more than one. It has the symmetries that the operator has: c_k those of c_k, c_i none of the translations *)
operatorTarget[s_FockSector, terms_] := Module[{sp = s["Space"], cs = s["Constraints"], shifts, x, block},
   shifts = Union[{opDeltaN[#], If[cs["Sz"] === All, 0, opDeltaSz[sp, #]], Table[Total[Sign[Select[#, Function[o, MemberQ[c[[1]], Abs[o]]]]]], {c, cs["Counts"]}]} & /@ terms[[All, 2]]];
   If[Length[shifts] =!= 1, Return[None]];
   block = sp["Count"]/Length[sp["Sites"]];
   x = Table[operatorEigenvalue[terms, Flatten[Table[block (i - 1) + j, {i, g[[1]]}, {j, block}]]], {g, symmetryKey[s]}];
   FockSector[sp, "N" -> If[cs["N"] === All, All, cs["N"] + shifts[[1, 1]]], "Sz" -> If[cs["Sz"] === All, All, cs["Sz"] + shifts[[1, 2]]], "Counts" -> MapThread[{#1[[1]], #1[[2]] + #2} &, {cs["Counts"], shifts[[1, 3]]}],
    "Symmetries" -> MapThread[If[#2 === None, Nothing, sp["Sites"][[#1[[1]]]] -> #1[[2]] #2] &, {symmetryKey[s], x}]]];

diag[s_FockSector, v_] := With[{d = s["Dimension"], nz = Unitize[v]},       (* Band[] with a long list of values is slow *)
   If[Total[nz] == 0, SparseArray[{}, {d, d}], With[{r = Pick[Range[d], nz, 1]}, SparseArray[Transpose[{r, r}] -> Pick[v, nz, 1], {d, d}]]]];
spinZ[t : (_FockSpace | _FockSector)] := If[! spinCheck[SpinSquared, t], $Failed,
   With[{s = toSector[t], m = spaceOf[t]["Count"]}, diag[s, (countIn[m, s["Indices"], Range[1, m, 2]] - countIn[m, s["Indices"], Range[2, m, 2]])/2]]];
spinPlus[s_FockSector] := fockOperator[{s, shiftSector[s, 0, 1]}, Table[{1, {a, -(a + 1)}}, {a, 1, s["Space"]["Count"], 2}]];
SpinSquared[s_FockSector?symmetricQ] := between[{s, s}, SpinSquared[parentOf[s]]];
SpinSquared[t : (_FockSpace | _FockSector)] := If[! spinCheck[SpinSquared, t], $Failed,
   With[{s = toSector[t]}, With[{sp = spinPlus[s], sz = spinZ[s]}, ConjugateTranspose[sp] . sp + sz . sz + sz]]];

(* ================================================================= operators of FermiWick ================================================= *)
(* expr -> list of {coefficient, string}: ToLadderBasis writes the composite and defined operators with c and cDag, and iTermList
   gives every product in the order written *)
stringOf[sp_, op_] := Which[
   MatchQ[op, _cDag], {modeIndices[sp, {op}][[1]]},
   MatchQ[op, _c], {-modeIndices[sp, {op}][[1]]},
   True, Message[FockMatrix::op, op]; Throw[$Failed, fwFail]];
fockTerms[sp_, expr_] := Select[{#[[1]], Join @@ (stringOf[sp, #] & /@ #[[2]])} & /@ FermiWick`Private`iTermList[ToLadderBasis[expr]],
   #[[1]] =!= 0 &];
FockMatrix::op = "`1` is not a ladder operator of FermiWick, and ToLadderBasis does not write it with c and cDag.";
(* with symmetries: the matrix elements between the states of the sector, whether the operator has the symmetry or not; to a sector without symmetries, if the operator changes N, Sz or a count *)
FockMatrix[expr_, s_FockSector?symmetricQ] := With[{parent = parentOf[s]}, With[{targets = DeleteDuplicates[targetSector[parent, #[[2]]] & /@ fockTerms[s["Space"], expr]]},
    Which[targets === {} || targets === {parent}, FockMatrix[expr, {s, s}], Length[targets] == 1, FockMatrix[expr, {s, First[targets]}], True, Message[FockMatrix::mixed]; $Failed]]];
FockMatrix[expr_, t : {_FockSpace | _FockSector, _FockSpace | _FockSector}] /; AnyTrue[t, symmetricQ] := With[{m = FockMatrix[expr, parentOf /@ t]}, If[m === $Failed, $Failed, between[t, m]]];
FockMatrix[expr_, t : (_FockSpace | _FockSector | {_FockSpace | _FockSector, _FockSpace | _FockSector})] :=
  With[{terms = fockTerms[spaceOf[t], expr]},
   If[terms === {}, With[{s = toSector[If[ListQ[t], First[t], t]]}, SparseArray[{}, {s["Dimension"], s["Dimension"]}]], fockOperator[t, terms]]];
FockExpectation[expr_, v_?VectorQ, t : (_FockSpace | _FockSector)] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    Conjugate[v] . FockMatrix[expr, {s, s}] . v]];
FockExpectation::dim = "The vector has length `1`, the space or sector dimension `2`.";

(* ================================================================= symmetries ============================================================= *)
ParticleHoleOperator[sp : FockSpace[a_Association], first0_Integer : 1, last_ : Automatic] := Module[{m = a["Count"], first = Max[first0, 1], l, idx, flip, sgn, img},
   l = If[last === Automatic, m, Min[last, m]];
   If[first > l, Return[IdentityMatrix[2^m, SparseArray]]];               (* empty range *)
   idx = Developer`ToPackedArray[Range[0, 2^m - 1]];
   flip = Total[a["Weights"][[first ;; l]]];
   (* exp(-i pi sum_alpha (alpha - 1) n_alpha) on the image, times sigma_x on each mode *)
   img = BitXor[idx, flip];
   sgn = 1 - 2 BitAnd[Total[Table[(al - 1) bitsOf[m, img, al], {al, first, l}]], 1];
   SparseArray[Transpose[{img + 1, idx + 1}] -> sgn, {2^m, 2^m}]];

TimeReversal[sp : FockSpace[a_Association]] := Module[{npair, cup, cdn, g, uloc, U},
   If[a["Shape"][[3]] =!= 2, Message[TimeReversal::spin]; Return[$Failed]];
   npair = a["Shape"][[1]] a["Shape"][[2]];
   cup = KroneckerProduct[{{0, 1}, {0, 0}}, IdentityMatrix[2]];
   cdn = KroneckerProduct[{{1, 0}, {0, -1}}, {{0, 1}, {0, 0}}];
   g = Sum[ConjugateTranspose[{cup, cdn}[[s1]]] . {cup, cdn}[[s2]] PauliMatrix[2][[s1, s2]], {s1, 2}, {s2, 2}];
   uloc = MatrixExp[-I Pi/2 g];
   U = If[npair == 1, SparseArray[uloc], SparseArray[KroneckerProduct @@ ConstantArray[SparseArray[uloc], npair]]];
   <|"U" -> U, "Apply" -> (U . Conjugate[#] &), "Inverse" -> (Conjugate[ConjugateTranspose[U] . #] &)|>];
TimeReversal::spin = "Time reversal needs exactly two spins.";

(* ================================================================= states and kets ======================================================= *)
localSymbols = {"0", "\[DownArrow]", "\[UpArrow]", "\[UpArrow]\[DownArrow]"};
StateToKet[s_FockSector?symmetricQ, v_?VectorQ] := If[Length[v] == s["Dimension"], StateToKet[parentOf[s], unfolded[v, s]], Message[StateToKet::dim, Length[v], s["Dimension"]]; $Failed];
StateToKet[t : (_FockSpace | _FockSector), v_?VectorQ] := Module[{s = toSector[t], sp = spaceOf[t], sh, nz, label},
   If[Length[v] != s["Dimension"], Message[StateToKet::dim, Length[v], s["Dimension"]]; Return[$Failed]];
   sh = sp["Shape"]; nz = Most[ArrayRules[SparseArray[v]]];
   label[k_] := Module[{o = IntegerDigits[s["Indices"][[k]], 2, sp["Count"]]},
     If[sh[[3]] == 2, Partition[localSymbols[[FromDigits[#, 2] + 1]] & /@ Partition[o, 2], sh[[2]]], Partition[o, sh[[2]] sh[[3]]]]];
   Total[(#[[2]] Ket[label[#[[1, 1]]]]) & /@ nz]];
StateToKet::dim = FockExpectation::dim;

(* The reduced density matrix. The modes chosen are brought in front of the others, in the order given: a state takes a minus sign for every pair of occupied modes
   that change their order. Then v is a matrix, the states of the chosen modes by those of the others, and rho = V V^+. *)
schmidtMatrix[v_, s_FockSector, chosen_List] :=
  Module[{m = s["Space"]["Count"], occupied = Transpose[OccupationBasis[s]], none, others, crossings, sign, number, rows, columns},    (* occupied: a list of 0 and 1 for each mode *)
   none = 0 First[occupied]; others = Complement[Range[m], chosen];
   crossings = Select[Subsets[Join[chosen, others], {2}], #[[1]] > #[[2]] &];
   sign = 1 - 2 Mod[none + Total[occupied[[#1]] occupied[[#2]] & @@@ crossings], 2];
   number[list_] := Fold[2 #1 + #2 &, none, list];                                          (* the state of some modes as an integer *)
   {rows, columns} = {1 + number[occupied[[chosen]]], number[occupied[[others]]]};
   columns = Lookup[AssociationThread[Union[columns], Range[Length[Union[columns]]]], columns];
   SparseArray[Transpose[{rows, columns}] -> sign Normal[v], {2^Length[chosen], Max[columns]}]];
chosenModes[sp_, l_List] := If[MatchQ[l, {(_c | _cDag) ..}], modeIndices[sp, l],
   With[{positions = Join @@ (Function[site, Flatten[Position[sp["Modes"], c[site, ___], {1}, Heads -> False]]] /@ l)},
    If[positions === {} || ! SubsetQ[sp["Sites"], l], Message[ReducedDensityMatrix::sites, l]; Throw[$Failed, fwFail], positions]]];
ReducedDensityMatrix[v_?VectorQ, s_FockSector?symmetricQ, l_List] := If[Length[v] == s["Dimension"], ReducedDensityMatrix[unfolded[v, s], parentOf[s], l], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed];
ReducedDensityMatrix[v_?VectorQ, t : (_FockSpace | _FockSector), l_List] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    With[{m = schmidtMatrix[v, s, chosenModes[spaceOf[t], l]]}, m . ConjugateTranspose[m]]]];
ReducedDensityMatrix::sites = "`1` is not a list of sites, or of modes c[...], of the space.";
EntanglementEntropy[v_?VectorQ, s_FockSector?symmetricQ, l_List] := If[Length[v] == s["Dimension"], EntanglementEntropy[unfolded[v, s], parentOf[s], l], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed];
EntanglementEntropy[v_?VectorQ, t : (_FockSpace | _FockSector), l_List] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    With[{m = Normal[schmidtMatrix[v, s, chosenModes[spaceOf[t], l]]]},
     With[{p = If[MatrixQ[m, NumericQ] && ! FreeQ[m, _Real], Select[SingularValueList[m]^2, # > 10^-16 &], DeleteCases[Eigenvalues[m . ConjugateTranspose[m]], 0]]},
      If[VectorQ[p, NumberQ], -Total[p Log[p]], Simplify[-Total[p Log[p]]]]]]]];

(* The Jordan-Wigner transformation. A Pauli string is X^x Z^z, with x and z integers whose bits are the modes: c_a = Z_1 ... Z_(a-1) X_a (1 - Z_a)/2 and
   cDag_a = Z_1 ... Z_(a-1) X_a (1 + Z_a)/2, and (X^x Z^z) (X^u Z^w) = (-1)^|z & u| X^(x xor u) Z^(z xor w). At the end X Z = -I Y. *)
ToPauliStrings[expr_, sp_FockSpace] := Module[{m = sp["Count"], below, bit, factors, multiply, terms, string},
   bit[a_] := 2^(m - a); below[a_] := 2^m - 2^(m - a + 1);
   factors[a_] := With[{b = Abs[a]}, {{1/2, bit[b], below[b]}, {Sign[a]/2, bit[b], below[b] + bit[b]}}];
   multiply[l_, r_] := Join @@ Outer[{#1[[1]] #2[[1]] (-1)^DigitCount[BitAnd[#1[[3]], #2[[2]]], 2, 1], BitXor[#1[[2]], #2[[2]]], BitXor[#1[[3]], #2[[3]]]} &, l, r, 1];
   terms = Join @@ (Function[{coefficient, ops}, {coefficient #1, #2, #3} & @@@ Fold[multiply, {{1, 0, 0}}, factors /@ ops]] @@@ fockTerms[sp, expr]);
   string[x_, z_] := StringJoin[Switch[#, {0, 0}, "I", {1, 0}, "X", {0, 1}, "Z", {1, 1}, "Y"] & /@ Transpose[IntegerDigits[{x, z}, 2, m]]];
   KeySort[DeleteCases[KeyMap[string @@ # &, Association[KeyValueMap[#1 -> Expand[Total[#2] (-I)^DigitCount[BitAnd @@ #1, 2, 1]] &, GroupBy[terms, Rest -> First]]]], _?PossibleZeroQ]]];

(* X_a = Z_1 ... Z_(a-1) (cDag_a + c_a), Y_a = I Z_1 ... Z_(a-1) (cDag_a - c_a), Z_a = 1 - 2 n_a. In a string, read from the first mode, every X or Y after the mode b leaves a Z_b there,
   which only changes the sign of c_b in (cDag_b +- c_b) *)
FromPauliStrings[strings_Association, sp_FockSpace] := Module[{m = sp["Count"], modes = sp["Modes"]},
   Scan[If[! StringMatchQ[#, RegularExpression["[IXYZ]{" <> ToString[m] <> "}"]], Message[ToPauliStrings::string, #, m]; Throw[$Failed, fwFail]] &, Keys[strings]];
   NormalOrder[Total[KeyValueMap[Function[{string, coefficient}, Module[{letters = Characters[string], after, factor},
         after = Reverse[Prepend[Most[Accumulate[Reverse[Boole[MemberQ[{"X", "Y"}, #]] & /@ letters]]], 0]];           (* the number of X and Y after each mode *)
         factor[a_] := With[{e = (-1)^after[[a]], x = modes[[a]], y = cDag @@ modes[[a]]},
           Switch[letters[[a]], "X", y + e x, "Y", I (y - e x), "Z", If[e == 1, 1 - 2 y ** x, 1], "I", If[e == 1, 1, 1 - 2 y ** x]]];
         coefficient If[Length[#] == 0, 1, If[Length[#] == 1, First[#], NonCommutativeMultiply @@ #]] &[DeleteCases[Array[factor, m], 1]]]], strings]]]];

(* ================================================================= diagonalisation and Green's functions =================================== *)
SectorBlock[H_, s_FockSector?symmetricQ] := between[{s, s}, SectorBlock[H, parentOf[s]]];
SectorBlock[H_, s0_FockSector] := With[{s = toSector[s0]}, H[[s["Indices"] + 1, s["Indices"] + 1]]];

LowestStates[H_, k_Integer] := Module[{n = Length[H], vals, vecs, ord},
   If[n == 0, Return[{{}, {}}]];
   If[n <= $FockDenseLimit || k >= n - 1,
    {vals, vecs} = Eigensystem[N@Normal[(H + ConjugateTranspose[H])/2]]; ord = Ordering[Re@vals, Min[k, n]];
    {Re@vals[[ord]], vecs[[ord]]},
    If[k == 1, lanczosGround[N[H]], lowestComplete[H, k]]]];
(* The ground state by the Lanczos recursion. The first pass builds the tridiagonal matrix {a, b} until its lowest eigenvector has converged:
   the residual |H v - E v| is the last off-diagonal element times the last component of that eigenvector. The second pass repeats the
   recursion from the same vector and sums the state, so that only a few vectors are kept in memory. Without convergence, Arnoldi. *)
lanczosGround[H_] := Module[{start, q, old, w, a = {}, b = {}, beta = 0., steps = 0, check = 20, energy, ritz, converged = False, state},
   start = BlockRandom[SeedRandom[1]; Normalize[RandomReal[{-1, 1}, Length[H]]]];       (* always the same vector, without touching the random state of the session *)
   q = start; old = 0. start;
   While[! converged && steps < 2000,
    steps++;
    w = H . q - beta old; AppendTo[a, Re[Conjugate[q] . w]]; w = w - Last[a] q; beta = Norm[w]; AppendTo[b, beta];
    If[steps == check || beta < 10.^-12,
     {energy, ritz} = lowestTridiagonal[a, Most[b]];
     converged = beta Abs[Last[ritz]] < 10.^-11 (Max[Abs[a]] + 2 Max[b]);
     check = Ceiling[1.15 check]];
    If[! converged, old = q; q = w/beta]];
   If[! converged, Return[arnoldi[H, 1, Automatic]]];
   q = start; old = 0. start; state = First[ritz] q; beta = 0.;
   Do[w = H . q - beta old; w = w - a[[j]] q; beta = b[[j]]; old = q; q = w/beta; state = state + ritz[[j + 1]] q, {j, steps - 1}];
   {{energy}, {Normalize[state]}}];
(* the lowest eigenvalue, with its vector, of the symmetric tridiagonal matrix with diagonal a and off-diagonal b *)
lowestTridiagonal[a_, b_] := Module[{vals, vecs, i},
   {vals, vecs} = Eigensystem[If[b === {}, {a}, DiagonalMatrix[a] + DiagonalMatrix[b, 1] + DiagonalMatrix[b, -1]]];
   i = First[Ordering[vals, 1]]; {vals[[i]], vecs[[i]]}];
(* Arnoldi from a given (or the default) starting vector: the kk lowest Ritz pairs *)
arnoldi[H_, kk_, v0_] := Module[{vals, vecs, ord},
   {vals, vecs} = Eigensystem[-N[H], kk, Method -> Join[{"Arnoldi", "Criteria" -> "RealPart"}, If[v0 === Automatic, {}, {"StartingVector" -> v0}]]];
   ord = Ordering[-Re@vals]; {-Re@vals[[ord]], vecs[[ord]]}];
(* A Krylov space built from one vector contains a single copy of each exactly degenerate eigenvalue, so Arnoldi finds the other
   copies only by accident. For k > 1: run Arnoldi from several random starting vectors, collect the vectors found, and diagonalise H
   in their span (Rayleigh-Ritz), until the k lowest values stop changing. *)
lowestComplete[H_, k_] := Module[{n = Length[H], kk, basis = {}, new, hs, e, v, prev = None, runs = 0, stable = 0, Hn = N[H]},
   kk = Min[k + 5, n - 2];
   While[stable < 2 && runs < 12,
    runs++;
    new = arnoldi[Hn, kk, If[runs == 1, Automatic, RandomReal[{-1, 1}, n]]][[2]];
    basis = Select[Orthogonalize[Join[basis, new]], Norm[#] > 0.5 &];
    hs = Conjugate[basis] . (Hn . Transpose[basis]);
    {e, v} = Eigensystem[(hs + ConjugateTranspose[hs])/2];
    e = Re[e]; With[{o = Ordering[e]}, e = e[[o]]; v = v[[o]]];
    If[prev =!= None && Max[Abs[e[[;; k]] - prev]] < 10^-9 Max[1, Abs[e[[1]]]], stable++, stable = 0];
    prev = e[[;; k]]];
   {e[[;; k]], v[[;; k]] . basis}];

Options[LehmannGreen] = {"Temperature" -> 0, "ChemicalPotential" -> 0, "Assumptions" :> $Assumptions, "Tolerance" -> 10^-9, "ResidueCutoff" -> 10^-12, "N" -> All,
   "UseSz" -> Automatic, "Steps" -> 200};
(* H: a matrix on the whole space, a function sector -> matrix, or an expression of FermiWick (its matrix is built sector by sector) *)
LehmannGreen[H_, sp_FockSpace, modes0_List, opts : OptionsPattern[]] := With[{h = (checkHamiltonian[H, sp]; matrixFunction[H, sp])},
   withPotential[OptionValue["ChemicalPotential"]] @ Block[{$levelTolerance = relative[OptionValue["Tolerance"], H, sp]}, If[AllTrue[modes0, MatchQ[#, _Integer | _c | _cDag] &], lehmannGreen[h, sp, modes0, opts],
    (* linear combinations m_a = Sum_x U_ax c_x: G_ab = Sum_xy U_ax G_xy U_by^* *)
    Module[{combinations = modeTerms[LehmannGreen, sp, #] & /@ modes0, modes, U, g},
     modes = Union[Flatten[combinations[[All, All, 2]]]];
     U = Table[Total[Cases[m, {x_, mode} :> x]], {m, combinations}, {mode, modes}];
     g = lehmannGreen[h, sp, modes, opts];
     If[g === $Failed, $Failed, <|g, "Modes" -> modes0, "Residues" -> (U . # . Transpose[lehmannConj[U]] & /@ g["Residues"])|>]]]]];
$levelTolerance = None;
matrixFunction[H_, sp_] := If[MatrixQ[H] || MatchQ[H, _Function | _Symbol], H,                       (* the expression is read once, and not for every sector *)
   With[{terms = fockTerms[sp, H]}, If[terms === {}, SparseArray[{}, {1, 1} #["Dimension"]], fockOperator[#, terms]] &]];
(* the matrix on a sector with machine numbers from the start: with the symmetries the exact ones are sums of square roots *)
numericMatrix[H_, s_] := With[{terms = MapAt[N, fockTerms[s["Space"], H], {All, 1}]}, With[{m = fockOperator[{parentOf[s], parentOf[s]}, terms]}, If[m === $Failed, $Failed, between[{s, s}, m]]]];
(* a mode, or a linear combination of modes, as a list {coefficient, mode index} *)
modeTerms[head_, sp_, k_Integer] := If[1 <= k <= sp["Count"], {{1, k}}, Message[head::mode, k, sp["Count"]]; Throw[$Failed, fwFail]];
modeTerms[head_, sp_, cDag[l__]] := modeTerms[head, sp, c[l]];
modeTerms[head_, sp_, m_] := With[{terms = fockTerms[sp, m]},
   If[MatchQ[terms, {{_, {_Integer?Negative}} ..}], {#1, -First[#2]} & @@@ terms, Message[head::combination, m]; Throw[$Failed, fwFail]]];
LehmannGreen::combination = "`1` is not a linear combination of the operators c[...].";

(* The ground state of a sector, and G_ab(z) = <m_a (z - H + E0)^-1 m_b^+> + <m_b^+ (z + H - E0)^-1 m_a> from the Krylov spaces of the vectors m_b^+|0> and m_a|0>.
   When the sector is small its lowest level is complete, and the result is the mean over it; in a large one the ground state is taken as not degenerate. *)
LehmannGreen[H_, sector_FockSector, modes0_List, opts : OptionsPattern[]] := Module[{modes, mu = OptionValue["ChemicalPotential"], strings, r, tol = relative[OptionValue["Tolerance"], H, sector]},
   If[! PossibleZeroQ[OptionValue["Temperature"]], Message[LehmannGreen::sector]; Return[$Failed]];
   modes = modeTerms[LehmannGreen, sector["Space"], #] & /@ modes0;
   strings = Table[Map[{If[sign == 1, lehmannConj[#[[1]]], #[[1]]], {sign #[[2]]}} &, modes, {2}], {sign, {1, -1}}];
   r = excitations[LehmannGreen, H, sector, strings, modes0, OptionValue["Steps"], tol, OptionValue["ResidueCutoff"]]; If[r === $Failed, Return[$Failed]];
   lehmannResult[sector, modes0, r, r["Energy"] - mu Replace[sector["Constraints"]["N"], All -> 0], Join[r["Levels"][[1]] - mu, -r["Levels"][[2]] - mu],
    Join[Outer[Times, Conjugate[#], #] & /@ r["Amplitudes"][[1]], Outer[Times, #, Conjugate[#]] & /@ r["Amplitudes"][[2]]], tol, OptionValue["ResidueCutoff"]] // withPotential[mu]];
withPotential[mu_][g_] := If[AssociationQ[g] && ! PossibleZeroQ[mu], <|g, "ChemicalPotential" -> mu|>, g];
LehmannGreen::sector = "The Green's function on a sector is that of its ground state: for a temperature give the whole space.";
LehmannGreen::empty = "The sector has no states.";
LehmannGreen::mixed = "The operator `1` leads to several sectors: take a sector without the constraint (\"Sz\" for a mode that mixes the spins).";

(* The same for any operators: C_ab(z) = <A_a^+ (z - H + E0)^-1 A_b> *)
Options[LehmannCorrelation] = {"Steps" -> 200, "Tolerance" -> 10^-9, "ResidueCutoff" -> 10^-12};
LehmannCorrelation[H_, sector_FockSector, operators_List, opts : OptionsPattern[]] := Module[{r, tol = relative[OptionValue["Tolerance"], H, sector]},
   r = excitations[LehmannCorrelation, H, sector, {fockTerms[sector["Space"], #] & /@ operators}, operators, OptionValue["Steps"], tol, OptionValue["ResidueCutoff"]];
   If[r === $Failed, $Failed, lehmannResult[sector, operators, r, r["Energy"], r["Levels"][[1]], Outer[Times, Conjugate[#], #] & /@ r["Amplitudes"][[1]], tol, OptionValue["ResidueCutoff"]]]];
LehmannCorrelation::empty = LehmannGreen::empty; LehmannCorrelation::mixed = LehmannGreen::mixed;

(* Poles closer than the tolerance are one level: with rounding the recursion finds a level that has converged more than once, and shares its residue among the copies *)
lehmannResult[sector_, operators_, r_, energy_, poles_, residues_, tolerance_, cutoff_] := Module[{order = Ordering[poles], groups, sums, keep},
   groups = Split[order, poles[[#2]] - poles[[#1]] < tolerance &]; sums = Total[residues[[#]]] & /@ groups; keep = Flatten[Position[Max[Abs[#]] & /@ sums, x_ /; x > cutoff, {1}, Heads -> False]];
   <|"Temperature" -> 0, "GroundEnergy" -> energy, "GroundSectors" -> {sector["Constraints"]}, "Degeneracy" -> r["Degeneracy"], "Modes" -> operators,
    "Poles" -> (Mean[poles[[#]]] & /@ groups[[keep]]), "Residues" -> sums[[keep]]|>];

(* The states that some operators make from the ground state of a sector. strings: one or more lists, with the strings of every operator. For each list the energies E - E0 of the levels, and for every
   level the amplitudes <level|operator|0>, divided by the square root of the number of ground states. *)
excitations[head_, H_, sector_, strings_, names_, steps_, tolerance_, cutoff_] := Module[{targets, block, energies, states, e0, result, levels, amplitudes},
   If[sector["Dimension"] == 0, Message[MessageName[head, "empty"]]; Return[$Failed]];
   checkHamiltonian[H, sector]; checkInvariant[H, sector];
   targets = Table[Table[With[{to = If[list[[i]] === {}, sector, operatorTarget[sector, list[[i]]]]}, If[to === None, Message[MessageName[head, "mixed"], names[[i]]]; Throw[$Failed, fwFail], to]], {i, Length[list]}], {list, strings}];
   If[sector["Dimension"] > $FockDenseLimit || largeQ[sector], result = excitationsWithoutMatrix[head, H, sector, strings, targets, names, steps, cutoff]; If[result =!= None, Return[result]]];
   block[s_] := block[s] = With[{b = Which[MatrixQ[H], N[SectorBlock[H, s]], MatchQ[H, _Function | _Symbol], N[H[s]], True, numericMatrix[H, s]]},
      If[MatrixQ[b, NumericQ] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b, Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]];
   {energies, states} = LowestStates[block[sector], If[sector["Dimension"] <= $FockDenseLimit, sector["Dimension"], 1]];
   e0 = First[energies]; states = Pick[states, UnitStep[energies - e0 - tolerance], 0];
   result = Table[levels = {}; amplitudes = {};
     Do[If[to["Dimension"] > 0,                                          (* the operators that lead to the same sector have elements between them *)
       Module[{members = Flatten[Position[targets[[j]], to, {1}, Heads -> False]], operators},
        operators = N[between[{sector, to}, fockOperator[parentOf /@ {sector, to}, strings[[j, #]]]]] & /@ members;
        Do[Module[{values, found, full}, {values, found} = krylovLevels[block[to], # . v & /@ operators, steps];
          If[values =!= {}, full = ConstantArray[0., {Length[values], Length[names]}]; full[[All, members]] = found/Sqrt[N[Length[states]]];
           levels = Join[levels, values - e0]; amplitudes = Join[amplitudes, full]]], {v, states}]]], {to, DeleteDuplicates[targets[[j]]]}];
     {levels, amplitudes}, {j, Length[strings]}];
   <|"Energy" -> e0, "Degeneracy" -> Length[states], "Levels" -> result[[All, 1]], "Amplitudes" -> result[[All, 2]]|>];

(* The levels of the Hermitian matrix h in the Krylov space of some vectors, and the components <level|vector>, by a block Lanczos recursion:
   h q_n = q_(n-1) B_(n-1)^+ + q_n A_n + q_(n+1) B_n, with a block of orthonormal vectors q_n (here the rows) at every step; only two blocks are kept. *)
krylovLevels[h_, {vector_}, steps_] := Module[{norm = Norm[vector], q, old, w, a, b = 0., diagonal = {}, below = {}, scale, values, states},     (* one vector: numbers in place of blocks *)
   If[norm < 10.^-10, Return[{{}, {}}]];
   scale = Replace[Max[Abs[h["NonzeroValues"]], 0.], 0. -> 1.]; q = vector/norm; old = 0. q;
   Do[w = h . q - b old; a = Re[Conjugate[q] . w]; AppendTo[diagonal, a]; w = w - a q; b = Norm[w];
    If[n == steps || b < 10.^-9 scale, Break[]];
    AppendTo[below, b]; old = q; q = w/b, {n, steps}];
   {values, states} = Eigensystem[If[below === {}, {diagonal}, DiagonalMatrix[diagonal] + DiagonalMatrix[below, 1] + DiagonalMatrix[below, -1]]];
   {values, norm states[[All, {1}]]}];
krylovLevels[h_, vectors_, steps_] := Module[{q, r, first, old, next, w, a, b = None, diagonal = {}, below = {}, sizes, starts, matrix, values, states, scale},
   {q, first} = orthonormalRows[vectors, 10.^-10];
   If[q === {}, Return[{{}, {}}]];
   scale = Replace[Max[Abs[h["NonzeroValues"]], 0.], 0. -> 1.]; old = 0. q;
   Do[w = Transpose[h . Transpose[q]];
    If[b =!= None, w = w - Conjugate[b] . old];
    a = Conjugate[q] . Transpose[w]; a = (a + ConjugateTranspose[a])/2; AppendTo[diagonal, a];
    If[n == steps, Break[]];
    {next, r} = orthonormalRows[w - Transpose[a] . q, 10.^-9 scale];
    If[next === {}, Break[]];                                          (* the space is complete: the levels are exact *)
    b = Transpose[r]; AppendTo[below, b]; old = q; q = next, {n, steps}];
   sizes = Length /@ diagonal; starts = Prepend[Accumulate[sizes], 0];
   matrix = ConstantArray[0., {Last[starts], Last[starts]}];
   Do[matrix[[starts[[n]] + 1 ;; starts[[n + 1]], starts[[n]] + 1 ;; starts[[n + 1]]]] = diagonal[[n]], {n, Length[diagonal]}];
   Do[matrix[[starts[[n + 1]] + 1 ;; starts[[n + 2]], starts[[n]] + 1 ;; starts[[n + 1]]]] = below[[n]];
    matrix[[starts[[n]] + 1 ;; starts[[n + 1]], starts[[n + 1]] + 1 ;; starts[[n + 2]]]] = ConjugateTranspose[below[[n]]], {n, Min[Length[below], Length[diagonal] - 1]}];
   {values, states} = Eigensystem[matrix];
   {Re[values], Conjugate[states[[All, ;; First[sizes]]]] . Transpose[first]}];
(* {q, r} with vectors = r . q and the rows of q orthonormal; the directions that are shorter than the tolerance are left out *)
orthonormalRows[vectors_, tolerance_] := Module[{q = {}, r, v, norm, columns = {}, c1},
   If[Length[vectors] == 1, norm = Norm[First[vectors]]; Return[If[norm < tolerance, {{}, {{}}}, {{First[vectors]/norm}, {{norm}}}], Module]];
   Do[v = x; Do[Do[v = v - (Conjugate[y] . v) y, {y, q}], {2}];           (* twice, for the rounding *)
    norm = Norm[v]; If[norm > tolerance, AppendTo[q, v/norm]], {x, vectors}];
   {q, If[q === {}, {}, vectors . ConjugateTranspose[q]]}];
SpectralFunction[g_Association, omega_, eta_] := With[{weights = Tr /@ g["Residues"], poles = g["Poles"]},
   If[VectorQ[omega, NumericQ] && VectorQ[poles, NumericQ] && NumericQ[eta],
    (* many frequencies at once: one Lorentzian for each pole *)
    With[{w = N[Re[weights]] N[eta]/Pi, p = N[Re[poles]], e2 = N[eta]^2}, (Total[w/((# - p)^2 + e2)] &) /@ N[omega]],
    Total[Re[weights] (eta/Pi)/((omega - poles)^2 + eta^2)]]];
zeroMatrixQ[x_] := With[{f = Flatten[Normal[x]]}, If[VectorQ[f, NumericQ], Max[Abs[f], 0] < 10^-12, AllTrue[f, PossibleZeroQ]]];
lehmannGreen[H_, sp_FockSpace, modes0_List, opts : OptionsPattern[LehmannGreen]] := Module[{m = sp["Count"], tol = Replace[$levelTolerance, None :> OptionValue[LehmannGreen, {opts}, "Tolerance"]], useSz, keys,
    sec, block, eig, E0, gs, deg, spinOf, poles = {}, res = {}, modes = modeIndices[sp, modes0], isMatrix = MatrixQ[H], temp, mu, symbolic},
   If[! posModesOK[LehmannGreen, m, modes], Return[$Failed]];
   (* Sz sectors are used only if H conserves Sz (checked when H is a full-space matrix; a function H must conserve it,
      or be called with "UseSz" -> False) *)
   If[isMatrix && Dimensions[H] =!= {2^m, 2^m}, Message[LehmannGreen::dims, Dimensions[H], 2^m]; Return[$Failed]];
   If[TrueQ[OptionValue[LehmannGreen, {opts}, "UseSz"]] && sp["Shape"][[3]] =!= 2, Message[LehmannGreen::spin]; Return[$Failed]];
   useSz = Which[OptionValue[LehmannGreen, {opts}, "UseSz"] =!= Automatic, TrueQ[OptionValue[LehmannGreen, {opts}, "UseSz"]], sp["Shape"][[3]] =!= 2, False,
     isMatrix, With[{sz = spinZ[sp]}, zeroMatrixQ[H . sz - sz . H]],
     (* a function H: test the sector with N = M/2 and any Sz *)
     True, With[{s = FockSector[sp, "N" -> Floor[m/2]]}, With[{b = H[s]}, MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]} &&
        With[{sz = spinZ[s]}, zeroMatrixQ[b . sz - sz . b]]]]];
   If[useSz && isMatrix && OptionValue[LehmannGreen, {opts}, "UseSz"] === True && With[{sz = spinZ[sp]}, ! zeroMatrixQ[H . sz - sz . H]],
    Message[LehmannGreen::sz]];
   (* a temperature, or a Hamiltonian with symbols: the general sum over the levels of every sector *)
   temp = OptionValue[LehmannGreen, {opts}, "Temperature"];
   If[NumericQ[temp] && ! TrueQ[temp >= 0], Message[LehmannGreen::temp, temp]; Return[$Failed]];
   symbolic = If[isMatrix, ! MatrixQ[H, NumericQ],
     AnyTrue[{FockSector[sp, "N" -> Floor[m/2]], FockSector[sp, "N" -> 1]}, With[{b = H[#]}, MatrixQ[b] && ! MatrixQ[b, NumericQ]] &]];
   mu = OptionValue[LehmannGreen, {opts}, "ChemicalPotential"];
   If[symbolic || ! PossibleZeroQ[temp] || ! NumericQ[mu],
    Return[lehmannLevels[H, isMatrix, sp, modes0, modes, useSz, temp, mu, OptionValue[LehmannGreen, {opts}, "Assumptions"], tol,
      OptionValue[LehmannGreen, {opts}, "ResidueCutoff"], OptionValue[LehmannGreen, {opts}, "N"]]]];
   spinOf[a_] := If[useSz, If[OddQ[a], 1/2, -1/2], 0];
   keys = Flatten[Table[If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}],
      {n, If[OptionValue[LehmannGreen, {opts}, "N"] === All, Range[0, m], Flatten[{OptionValue[LehmannGreen, {opts}, "N"]}]]}], 1];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   block[k_] := With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b, NumericQ] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b,
       Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   eig[k_] := eig[k] = If[sec[k]["Dimension"] == 0, {{}, {}},
      Module[{b = block[k], vals, vecs}, {vals, vecs} = Eigensystem[N@Normal[(b + ConjugateTranspose[b])/2]]; {Re@vals - mu k[[1]], vecs}]];
   E0 = Min[Flatten[eig[#][[1]] & /@ keys]];
   gs = Flatten[Table[{k, i}, {k, keys}, {i, Flatten@Position[eig[k][[1]], e_ /; e < E0 + tol]}], 1];
   deg = Length[gs];
   Do[Module[{k = g[[1]], v = eig[g[[1]]][[2, g[[2]]]], targets},
      (* particle (+1) and hole (-1) excitations, grouped by target sector *)
      Do[With[{n = k[[1]] + pm},
         If[0 <= n <= m,
          targets = GatherBy[modes, If[useSz, k[[2]] + pm spinOf[#], All] &];
          Do[Module[{tk = {n, If[useSz, k[[2]] + pm spinOf[First[grp]], All]}, e1, w1, amp},
             If[sec[tk]["Dimension"] > 0,
              {e1, w1} = eig[tk];
              amp = Conjugate[w1] . Transpose[Table[If[MemberQ[grp, a], ladder[{sec[k], sec[tk]}, {pm a}] . v,
                   ConstantArray[0, sec[tk]["Dimension"]]], {a, modes}]];
              poles = Join[poles, pm (e1 - E0)];
              res = Join[res, Table[If[pm == 1, Outer[Times, Conjugate[amp[[q]]], amp[[q]]], Outer[Times, amp[[q]], Conjugate[amp[[q]]]]]/deg,
                 {q, Length[e1]}]]]], {grp, targets}]]], {pm, {1, -1}}]], {g, gs}];
   With[{keep = Flatten@Position[Max[Abs[#]] & /@ res, x_ /; x > OptionValue[LehmannGreen, {opts}, "ResidueCutoff"]]},
    <|"Temperature" -> 0, "GroundEnergy" -> E0, "GroundSectors" -> Union[gs[[All, 1]]], "Degeneracy" -> deg, "Modes" -> modes0,
      "Poles" -> poles[[keep]], "Residues" -> res[[keep]]|>]];

(* The general Lehmann sum, at any temperature and for matrices with symbols:
     G_ab(z) = Sum_{n, m} (w_n + w_m) <n|c_a|m> <m|c_b^dagger|n> / (z - (E_m - E_n)),
   n in a sector and m in the sector with one particle more, w the weight of a state: e^(-E/T)/Z over the whole Fock space
   (or over the particle numbers of "N"), and at T = 0 the average over the ground multiplet. The states are grouped in
   levels: a pole for each difference of two levels, its residue (w_L + w_L') Tr[P_L c_a P_L' c_b^dagger], P the projectors
   on the levels, so that degenerate eigenvectors need no orthogonalisation and the residues of a symbolic matrix are
   rational in its eigenvalues. Symbols are real (as for Dagger); a matrix of numbers goes through its eigenvectors. *)
lehmannConj[x_] := x /. Complex[u_, v_] :> Complex[u, -v];
lehmannZeroQ[x_] := If[NumericQ[x], Abs[x] < 10^-9, PossibleZeroQ[x]];
lehmannDecompose[b_, exact_, shift_, assum_, tol_] :=
  If[! exact,
   Module[{vals, vecs, o, groups},
    {vals, vecs} = Eigensystem[N[Normal[(b + ConjugateTranspose[b])/2]]]; vals = Re[vals]; o = Ordering[vals]; vals = vals[[o]]; vecs = vecs[[o]];
    groups = Split[Range[Length[vals]], Abs[vals[[#1]] - vals[[#2]]] <= tol &];
    <|"Numeric" -> True, "Energies" -> (Mean[vals[[#]]] + shift & /@ groups), "Mult" -> (Length /@ groups), "Vectors" -> vecs, "Groups" -> groups|>],
   Module[{vals, vecs, groups = {}, q},
    {vals, vecs} = Eigensystem[Normal[b]]; vals = Simplify[vals, assum];
    Do[q = FirstPosition[groups, g_List /; lehmannZeroQ[Simplify[vals[[First[g]]] - vals[[i]], assum]], None, {1}, Heads -> False];
     If[q === None, AppendTo[groups, {i}], groups[[First[q]]] = Append[groups[[First[q]]], i]], {i, Length[vals]}];
    <|"Numeric" -> False, "Energies" -> (Simplify[vals[[First[#]]] + shift, assum] & /@ groups), "Mult" -> (Length /@ groups),
      "Projectors" -> (With[{v = vecs[[#]]}, Simplify[Transpose[v] . Inverse[lehmannConj[v] . Transpose[v]] . lehmannConj[v], assum]] & /@ groups)|>]];
lehmannProjector[d_, i_] := If[d["Numeric"], With[{v = d["Vectors"][[d["Groups"][[i]]]]}, Transpose[v] . Conjugate[v]], d["Projectors"][[i]]];
(* a <= b for every value of the symbols allowed by the assumptions *)
lehmannLessEqual[a_, b_, assum_] :=
  With[{d = Simplify[b - a, assum]},
   Which[NumericQ[d], d >= -10^-9,
    TrueQ[Simplify[d >= 0, assum]], True,
    True, With[{vars = Union[Cases[{d, assum}, x_Symbol /; ! NumericQ[x] && Context[x] =!= "System`", {0, Infinity}]]},
      TrueQ[Quiet[Resolve[ForAll[vars, assum, d >= 0], Reals]]]]]];
lehmannLevels[H_, isMatrix_, sp_, modes0_, modes_, useSz_, temp_, mu_, assum_, tol_, cutoff_, nOpt_] :=
  Module[{m = sp["Count"], zeroT = PossibleZeroQ[temp], keysOf, weighted, sec, block, dec, spinOf, all, energies, E0 = Missing["NotAvailable"],
    groundKeys = {}, deg = Missing["NotAvailable"], ref = 0, Z = 1, weight, entries = {}, together = {{}, {}}, numericPoles, free = Missing["NotAvailable"], exact},
   spinOf[a_] := If[useSz, If[OddQ[a], 1/2, -1/2], 0];
   keysOf[n_] := If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   block[k_] := block[k] = With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b, Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   (* with symbols anywhere, every block is diagonalised exactly (a block of numbers too: no machine numbers in the result) *)
   exact = ! AllTrue[Select[Flatten[keysOf /@ Range[0, m], 1], sec[#]["Dimension"] > 0 &], MatrixQ[block[#], NumericQ] &];
   dec[k_] := dec[k] = lehmannDecompose[block[k], exact, -mu k[[1]], assum, tol];
   (* the sectors that carry weight, and the energies of their levels *)
   weighted = Select[Flatten[keysOf /@ If[nOpt === All, Range[0, m], Flatten[{nOpt}]], 1], sec[#]["Dimension"] > 0 &];
   all = Flatten[Table[{k, i}, {k, weighted}, {i, Length[dec[k]["Energies"]]}], 1];
   energies = dec[#[[1]]]["Energies"][[#[[2]]]] & /@ all;
   If[zeroT || VectorQ[energies, NumericQ],
    (* the ground level: the lowest energy, for every value of the symbols that the assumptions allow *)
    E0 = If[VectorQ[energies, NumericQ], Min[energies],
      SelectFirst[DeleteDuplicates[energies, lehmannZeroQ[Simplify[#1 - #2, assum]] &],
       Function[e, AllTrue[energies, lehmannLessEqual[e, #, assum] &]], None]];
    If[E0 === None, Message[LehmannGreen::ground]; Throw[$Failed, fwFail]];
    groundKeys = Pick[all, lehmannZeroQ[Simplify[# - E0, assum]] & /@ energies];
    deg = Total[dec[#[[1]]]["Mult"][[#[[2]]]] & /@ groundKeys]];
   If[zeroT,
    weight[k_, i_] := If[MemberQ[groundKeys, {k, i}], 1/deg, 0],
    If[VectorQ[energies, NumericQ] && NumericQ[temp], ref = E0];
    Z = Quiet[Total[MapThread[#2 Exp[-(#1 - ref)/temp] &, {energies, dec[#[[1]]]["Mult"][[#[[2]]]] & /@ all}]], General::munfl];
    free = ref - temp Log[Z];
    weight[k_, i_] := If[MemberQ[weighted, k], Quiet[Exp[-(dec[k]["Energies"][[i]] - ref)/temp], General::munfl]/Z, 0]];
   (* every sector and the one with a particle more, created by the modes of one spin *)
   Do[If[sec[k]["Dimension"] > 0 && k[[1]] < m,
     Do[Module[{tk = {k[[1]] + 1, If[useSz, k[[2]] + spinOf[First[grp]], All]}, d0, d1, cd, amp, w, r},
        If[sec[tk]["Dimension"] > 0 && (MemberQ[weighted, k] || MemberQ[weighted, tk]),
         d0 = dec[k]; d1 = dec[tk];
         cd = Table[If[MemberQ[grp, a], ladder[{sec[k], sec[tk]}, {a}], None], {a, modes}];
         If[d0["Numeric"] && d1["Numeric"],
          amp = Table[If[x === None, None, Conjugate[d1["Vectors"]] . (x . Transpose[d0["Vectors"]])], {x, cd}],
          cd = Replace[cd, x : Except[None] :> Normal[x], {1}]];
         If[d0["Numeric"] && d1["Numeric"] && NumericQ[weight[k, 1] + weight[tk, 1]],
          With[{members = Flatten[Position[amp, _List, {1}, Heads -> False]], states = Function[{x, d}, Join @@ MapThread[ConstantArray, {x, d["Mult"]}]]},
           With[{a = Flatten /@ amp[[members]], w = Flatten[Outer[Plus, states[weight[tk, #] & /@ Range[Length[d1["Energies"]]], d1], states[weight[k, #] & /@ Range[Length[d0["Energies"]]], d0]]],
             difference = Flatten[Outer[Subtract, states[d1["Energies"], d1], states[d0["Energies"], d0]]]},
            With[{keep = Pick[Range[Length[w]], UnitStep[10^-5 cutoff - Abs[w] Total[Abs[a]^2]], 0]},              (* the terms are many: the cutoff itself is for their sums *)
             If[keep =!= {}, With[{rows = ConstantArray[0. I, {Length[keep], Length[modes], Length[modes]}]}, Module[{x = rows},
                Do[x[[All, members[[p]], members[[q]]]] = w[[keep]] Conjugate[a[[p, keep]]] a[[q, keep]], {p, Length[members]}, {q, Length[members]}];
                together = {Join[together[[1]], difference[[keep]]], Join[together[[2]], x]}]]]]]],
         Do[w = weight[k, i] + weight[tk, j];
          If[! (NumericQ[w] && Abs[w] <= cutoff),
           r = If[d0["Numeric"] && d1["Numeric"],
             With[{gi = d0["Groups"][[i]], gj = d1["Groups"][[j]]},
              Table[If[amp[[p]] === None || amp[[q]] === None, 0, Total[Conjugate[amp[[p]][[gj, gi]]] amp[[q]][[gj, gi]], 2]],
               {p, Length[modes]}, {q, Length[modes]}]],
             With[{p0 = lehmannProjector[d0, i], p1 = lehmannProjector[d1, j]},
              Table[If[cd[[p]] === None || cd[[q]] === None, 0, Tr[p0 . Transpose[cd[[p]]] . p1 . cd[[q]]]], {p, Length[modes]}, {q, Length[modes]}]]];
           AppendTo[entries, {d1["Energies"][[j]] - d0["Energies"][[i]], w r}]],
          {i, Length[d0["Energies"]]}, {j, Length[d1["Energies"]]}]]]], {grp, GatherBy[modes, spinOf]}]],
    {k, Flatten[keysOf /@ Range[0, m - 1], 1]}];
   If[entries === {} && together[[1]] =!= {}, together = gatheredPoles[together[[1]], together[[2]], assum, tol, cutoff];
    Return[DeleteMissing[<|"Temperature" -> temp, "GroundEnergy" -> E0, "GroundSectors" -> If[groundKeys === {}, Missing[], Union[groundKeys[[All, 1]]]],
       "Degeneracy" -> deg, "GrandPotential" -> free, "Modes" -> modes0, "Poles" -> together[[1]], "Residues" -> together[[2]]|>]]];
   (* one pole for each energy difference; the residues that vanish are dropped *)
   numericPoles = VectorQ[entries[[All, 1]], NumericQ];
   entries = If[numericPoles,
     {Mean[#[[All, 1]]], Total[#[[All, 2]]]} & /@ Split[SortBy[entries, First], Abs[#1[[1]] - #2[[1]]] <= tol &],
     {Simplify[#[[1, 1]], assum], Total[#[[All, 2]]]} & /@ Gather[entries, lehmannZeroQ[Simplify[#1[[1]] - #2[[1]], assum]] &]];
   entries = Map[{#[[1]], If[MatrixQ[#[[2]], NumericQ], #[[2]], Simplify[#[[2]], assum]]} &, entries];
   entries = Select[entries, If[MatrixQ[#[[2]], NumericQ], Max[Abs[#[[2]]]] > cutoff, ! AllTrue[Flatten[#[[2]]], PossibleZeroQ]] &];
   DeleteMissing[<|"Temperature" -> temp, "GroundEnergy" -> E0, "GroundSectors" -> If[groundKeys === {}, Missing[], Union[groundKeys[[All, 1]]]],
     "Degeneracy" -> deg, "GrandPotential" -> free, "Modes" -> modes0, "Poles" -> entries[[All, 1]], "Residues" -> entries[[All, 2]]|>]];

(* The levels of H on the whole Fock space, sector by sector: {N, energy, multiplicity}; then
   Z = Tr e^(-(H - mu N)/T) = Sum g e^(-(E - mu N)/T), the particle number being fixed in each sector *)
levelEnergies[b_, exact_, assum_, tol_] :=
  If[! exact,
   With[{v = Sort[Re[Eigenvalues[N[Normal[(b + ConjugateTranspose[b])/2]]]]]}, {Mean[#], Length[#]} & /@ Split[v, Abs[#1 - #2] <= tol &]],
   With[{v = Simplify[Eigenvalues[Normal[b]], assum]}, {First[#], Length[#]} & /@ Gather[v, lehmannZeroQ[Simplify[#1 - #2, assum]] &]]];
thermalBlocks[head_, H0_, sp_, opts_List] :=
  Module[{H = (checkHamiltonian[H0, If[$onlySector === None, sp, $onlySector]]; matrixFunction[H0, sp]), m = sp["Count"], isMatrix, useSz, keysOf, keys, flip,
    sec, block, exact, assum = OptionValue[head, opts, "Assumptions"], tol = relative[OptionValue[head, opts, "Tolerance"], H0, sp], nOpt = OptionValue[head, opts, "N"]},
   isMatrix = MatrixQ[H];
   If[isMatrix && Dimensions[H] =!= {2^m, 2^m}, Message[LehmannGreen::dims, Dimensions[H], 2^m]; Throw[$Failed, fwFail]];
   useSz = With[{o = OptionValue[head, opts, "UseSz"]},
     Which[sp["Shape"][[3]] =!= 2, False, o =!= Automatic, TrueQ[o],
      isMatrix, With[{sz = spinZ[sp]}, zeroMatrixQ[H . sz - sz . H]],
      True, With[{s = FockSector[sp, "N" -> Floor[m/2]]}, With[{b = H[s], sz = spinZ[s]}, MatrixQ[b] && zeroMatrixQ[b . sz - sz . b]]]]];
   keysOf[n_] := If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   keys = Select[Flatten[keysOf /@ If[nOpt === All, Range[0, m], Flatten[{nOpt}]], 1], sec[#]["Dimension"] > 0 &];
   block[k_] := block[k] = With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b, Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   (* the two spins exchanged: the sectors {N, Sz} and {N, -Sz} then have the same levels *)
   flip = useSz && ! isMatrix && ! MatchQ[H0, _Function | _Symbol] && operatorEigenvalue[fockTerms[sp, H0], Riffle[Range[2, m, 2], Range[1, m, 2]]] === 1;
   If[$onlySector =!= None, With[{s = $onlySector, n = $onlySector["Constraints"]["N"], z = $onlySector["Constraints"]["Sz"]},
     If[n === All, Message[Thermodynamics::sector]; Throw[$Failed, fwFail]];
     flip = False; keys = {{n, z}}; sec[{n, z}] = s; block[{n, z}] = If[MatrixQ[H0] || MatchQ[H0, _Function | _Symbol], H[s], If[FreeQ[N[H0], _Symbol?(! NumericQ[#] && Context[#] =!= "System`" &)] && symmetricQ[s], numericMatrix[H0, s], FockMatrix[H0, s]]]]];
   exact = ! AllTrue[If[flip, Select[keys, #[[2]] >= 0 &], keys], MatrixQ[block[#], NumericQ] &];
   <|"Keys" -> keys, "Flip" -> flip, "Sector" -> sec, "Block" -> block, "Exact" -> exact, "UseSz" -> useSz, "Assumptions" -> assum, "Tolerance" -> tol|>];
(* {N, energy, multiplicity, Sz} for every level *)
thermalLevels[head_, H_, sp_, opts_List] := Module[{b = thermalBlocks[head, H, sp, opts], levels},
   levels[k_] := levels[k] = If[b["Flip"] && k[[2]] < 0, levels[{k[[1]], -k[[2]]}], levelEnergies[b["Block"][k], b["Exact"], b["Assumptions"], b["Tolerance"]]];
   Flatten[Table[{k[[1]], #[[1]], #[[2]], k[[2]]} & /@ levels[k], {k, b["Keys"]}], 1]];
Options[PartitionFunction] = {"Assumptions" :> $Assumptions, "Tolerance" -> 10^-9, "N" -> All, "UseSz" -> Automatic};
Options[GrandPotential] = Options[PartitionFunction];
PartitionFunction[H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := PartitionFunction[H, sp, temp, 0, opts];
PartitionFunction[H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  If[PossibleZeroQ[temp], Message[PartitionFunction::temp]; $Failed,
   Total[#[[3]] Exp[-(#[[2]] - mu #[[1]])/temp] & /@ thermalLevels[PartitionFunction, H, sp, {opts}]]];
GrandPotential[H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := GrandPotential[H, sp, temp, 0, opts];
GrandPotential[H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  Module[{lv = thermalLevels[GrandPotential, H, sp, {opts}], x},
   x = #[[2]] - mu #[[1]] & /@ lv;
   Which[
    (* numbers: the lowest level taken out of the sum, so that a low temperature does not overflow *)
    VectorQ[x, NumericQ] && NumericQ[temp],
    With[{ref = Min[x]}, If[PossibleZeroQ[temp], ref, ref - temp Log[Quiet[Total[lv[[All, 3]] Exp[-(x - ref)/temp]], General::munfl]]]],
    PossibleZeroQ[temp], Message[PartitionFunction::temp]; $Failed,
    True, -temp Log[Total[lv[[All, 3]] Exp[-x/temp]]]]];
PartitionFunction::temp = "At zero temperature the partition function is not defined; with numbers, GrandPotential gives the ground-state value of H - \[Mu] N.";
LehmannGreen::ground = "The ground state of a Hamiltonian with symbols depends on their values: give \"Assumptions\" that rank its levels (as t > 0 && U > 0), or a temperature.";
LehmannGreen::temp = "The temperature `1` is neither zero, nor a positive number, nor a symbol.";
LehmannGreen::dims = "H has dimensions `1`; the space has dimension `2`.";
LehmannGreen::spin = "\"UseSz\" -> True needs exactly two spins.";
LehmannGreen::block = "H does not give a numerical square matrix on the sector `1`.";
LehmannGreen::sz = "\"UseSz\" -> True, but H does not conserve Sz: the result is wrong.";
GreenMatrix[g_Association, z_List] := GreenMatrix[g, #] & /@ z;
GreenMatrix[g_Association, z_] := Total[MapThread[#2/(z - #1) &, {g["Poles"], g["Residues"]}]];

(* the matrix of a quadratic Hamiltonian between the modes of a Green's function: h_ab = {[m_a, H0], m_b^+} *)
LehmannSelfEnergy[g_Association, H0_, z_List] := With[{first = LehmannSelfEnergy[g, H0, First[z]]}, If[first === $Failed, $Failed, Prepend[Quiet[LehmannSelfEnergy[g, H0, #], LehmannSelfEnergy::coupled] & /@ Rest[z], first]]];
LehmannSelfEnergy[g_Association, g0_Association, z_] := With[{s = Inverse[GreenMatrix[g0, z]] - Inverse[GreenMatrix[g, z]]}, If[MatrixQ[s, NumericQ], s, Simplify[s]]];     (* Dyson's equation *)
LehmannSelfEnergy[g_Association, H0_, z_] := Module[{modes = g["Modes"], h, s},
   If[! FreeQ[modes, _Integer?(MemberQ[modes, #] &)], Message[LehmannSelfEnergy::modes]; Return[$Failed]];
   h = Outer[OperatorAnticommutator[OperatorCommutator[#1, H0], Dagger[#2]] &, modes, modes];
   If[! FreeQ[h, _c | _cDag], Message[LehmannSelfEnergy::quadratic]; Return[$Failed]];
   If[! AllTrue[Flatten[Outer[OperatorAnticommutator[#1, Dagger[#2]] &, modes, modes] - IdentityMatrix[Length[modes]]], If[NumericQ[#], Abs[N[#]] < 10^-9, PossibleZeroQ[#]] &], Message[LehmannSelfEnergy::norm]; Return[$Failed]];
   If[AnyTrue[Range[Length[modes]], ! FreeQ[NormalOrder[Chop[N[Expand[OperatorCommutator[modes[[#]], H0] - h[[#]] . modes]] /. x_Real /; Abs[x] < 10^-9 -> 0]], _c | _cDag] &], Message[LehmannSelfEnergy::coupled]];
   s = (z + Lookup[g, "ChemicalPotential", 0]) IdentityMatrix[Length[modes]] - h - Inverse[GreenMatrix[g, z]]; If[MatrixQ[s, NumericQ], s, TimeConstrained[Simplify[s], 20, Together[s]]]];
LehmannSelfEnergy::modes = "The modes of the Green's function must be operators c[...], not their numbers.";
LehmannSelfEnergy::coupled = "H0 joins the modes of the Green's function to others: the result contains their hybridisation, besides the self-energy. For the self-energy alone the Green's function must have all the modes that H0 joins.";
LehmannSelfEnergy::norm = "The modes of the Green's function must be orthonormal: a bonding orbital, for instance, is (c[1, s] + c[2, s])/Sqrt[2].";
LehmannSelfEnergy::quadratic = "The second argument must be a quadratic Hamiltonian that conserves the number of electrons.";

(* ================================================================= thermodynamics and linear response ===================================== *)
(* Averages and fluctuations over the levels: with x = E - mu N, C = (<x^2>_c - <x N>_c^2/<N^2>_c)/T^2 at a constant number, dN/dmu = <N^2>_c/T, dSz/dh = <Sz^2>_c/T *)
Options[Thermodynamics] = Options[ThermalExpectation] = Options[PartitionFunction];
Thermodynamics[H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := Thermodynamics[H, sp, temp, 0, opts];
Thermodynamics[H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  Module[{levels, one},
   If[AnyTrue[Flatten[{temp}], NumericQ[#] && ! TrueQ[# > 0] &], Message[Thermodynamics::temp]; Return[$Failed]];
   levels = Transpose[thermalLevels[Thermodynamics, H, sp, {opts}]];
   one[t_, m_] := Module[{n, e, g, sz, x, ref, w, z, average, fluctuation, omega, nn, xx, xn},
     {n, e, g, sz} = levels; x = e - m n; ref = If[VectorQ[x, NumericQ] && NumericQ[t], Min[x], 0];
     w = Quiet[g Exp[-(x - ref)/t], General::munfl]; z = Total[w]; average[a_] := w . a/z; fluctuation[a_, b_] := average[(a - average[a]) (b - average[b])];
     omega = ref - t Log[z]; nn = If[Length[Union[n]] == 1, 0, fluctuation[n, n]]; xx = fluctuation[x, x]; xn = fluctuation[x, n];
     <|"GrandPotential" -> omega, "ParticleNumber" -> average[n], "Energy" -> average[e], "Entropy" -> (average[x] - omega)/t,
      "HeatCapacity" -> (xx - If[nn === 0 || TrueQ[Abs[nn] < 10^-14], 0, xn^2/nn])/t^2, "Compressibility" -> If[nn === 0, Missing["NotAvailable"], nn/t],
      "SpinSusceptibility" -> If[FreeQ[sz, All], fluctuation[sz, sz]/t, Missing["NotAvailable"]]|>];
   Which[ListQ[temp] && ListQ[mu], Merge[Function[t, Merge[one[t, #] & /@ mu, Identity]] /@ temp, Identity], ListQ[temp], Merge[one[#, mu] & /@ temp, Identity], ListQ[mu], Merge[one[temp, #] & /@ mu, Identity], True, one[temp, mu]]];
(* a sector: the ensemble of its states *)
Thermodynamics[H_, s_FockSector, temp_, opts : OptionsPattern[]] := Block[{$onlySector = s}, Thermodynamics[H, s["Space"], temp, 0, opts]];
ThermalExpectation[expr_, H_, s_FockSector, temp_, opts : OptionsPattern[]] := Block[{$onlySector = s}, ThermalExpectation[expr, H, s["Space"], temp, 0, opts]];
$onlySector = None;
Thermodynamics::temp = "The temperature must be positive, or a symbol.";
Thermodynamics::sector = "The sector must have a fixed number of electrons, \"N\".";

(* The states of every sector and their weights: e^(-(E - mu N)/T)/Z over the ensemble, or at T = 0 the same for all the ground states *)
thermalStates[head_, H_, sp_, mu_, opts_List] := Module[{b = thermalBlocks[head, H, sp, opts], states, keys, energies},
   states[k_] := states[k] = lehmannDecompose[b["Block"][k], b["Exact"], -mu k[[1]], b["Assumptions"], b["Tolerance"]];
   energies = Join @@ (states[#]["Energies"] & /@ b["Keys"]);
   <|b, "States" -> states, "Energies" -> energies, "Mult" -> Join @@ (states[#]["Mult"] & /@ b["Keys"])|>];
(* {weight of a state for every level of every sector, in the order of the keys; the lowest energy; the number of ground states} *)
thermalWeights[s_, temp_] := Module[{x = s["Energies"], g = s["Mult"], ground, e0 = 0, w},
   If[NumericQ[temp] && ! TrueQ[temp >= 0], Message[LehmannGreen::temp, temp]; Throw[$Failed, fwFail]];
   If[! PossibleZeroQ[temp],
    If[VectorQ[x, NumericQ] && NumericQ[temp], e0 = Min[x]]; w = Quiet[Exp[-(x - e0)/temp], General::munfl]; w/(g . w),
    e0 = If[VectorQ[x, NumericQ], Min[x], SelectFirst[DeleteDuplicates[x, lehmannZeroQ[Simplify[#1 - #2, s["Assumptions"]]] &],
       Function[e, AllTrue[x, lehmannLessEqual[e, #, s["Assumptions"]] &]], None]];
    If[e0 === None, Message[LehmannGreen::ground]; Throw[$Failed, fwFail]];
    ground = If[VectorQ[x, NumericQ], Boole[# - e0 <= s["Tolerance"]] & /@ x, Boole[lehmannZeroQ[Simplify[# - e0, s["Assumptions"]]]] & /@ x];
    ground/(g . ground)]];
(* Tr P_i A for every level i of a sector *)
levelTraces[d_, a_] := If[d["Numeric"], With[{v = Total[Conjugate[d["Vectors"]] (d["Vectors"] . Transpose[a]), {2}]}, Total[v[[#]]] & /@ d["Groups"]],
   Simplify[Tr[lehmannProjector[d, #] . a]] & /@ Range[Length[d["Energies"]]]];

ThermalExpectation[expr_, H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := ThermalExpectation[expr, H, sp, temp, 0, opts];
ThermalExpectation[expr_, H_, sp_FockSpace, temp_, mu_List, opts : OptionsPattern[]] := With[{r = ThermalExpectation[expr, H, sp, temp, #, opts] & /@ mu}, If[ListQ[temp], Transpose[r], r]];
ThermalExpectation[expr_, H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  Module[{s = thermalStates[ThermalExpectation, H, sp, mu, {opts}], traces, at},
   traces = Table[Join @@ Table[With[{sector = s["Sector"][k]}, levelTraces[s["States"][k], FockMatrix[e, {sector, sector}]]], {k, s["Keys"]}], {e, Flatten[{expr}]}];
   at[t_] := With[{r = Chop[traces . thermalWeights[s, t], 10^-13]}, If[ListQ[expr], r, First[r]]];
   If[ListQ[temp], at /@ temp, at[temp]]];

StructureFactor::momentum = "The positions of the sites, as `1`, and the momentum `2` do not have the same number of components.";
(* the static structure factor, from the correlations between all the pairs of sites; the average is that of a state, of an ensemble or of a Gaussian state *)
Options[StructureFactor] = Join[{"Positions" -> Identity, "Connected" -> False, "ChemicalPotential" -> 0}, Options[ThermalExpectation]];
(* in a vector: the states O[r]|v>, one for each site, and their products *)
StructureFactor[O_, v_?VectorQ, target : (_FockSpace | _FockSector), q_, opts : OptionsPattern[]] := Module[{s = toSector[target], sites = spaceOf[target]["Sites"], x, w},
   If[Length[v] =!= s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; Return[$Failed]];
   x = unfolded[v, s]; s = parentOf[s]; w = Table[FockMatrix[O[r], s], {r, sites}]; If[! FreeQ[w, $Failed], Return[$Failed]];
   w = If[Length[#] == 0, 0 {1}, # . x] & /@ w;                         (* no state: the operator annihilates the sector *)
   structureFactor[sites, With[{n = Max[Length /@ w]}, lehmannConjugateOne[PadRight[w, {Length[w], n}]] . Transpose[PadRight[w, {Length[w], n}]]],
    Table[With[{terms = fockTerms[s["Space"], O[r]]}, If[AllTrue[terms, targetSector[s, #[[2]]] === s &], FockExpectation[O[r], x, s], 0]], {r, sites}], q, OptionValue["Positions"], OptionValue["Connected"]]];
(* elsewhere: the averages of the products of two sites, and those of the operators if the connected part is wanted *)
StructureFactor[O_, f_FockState, q_, opts : OptionsPattern[]] := pairAverages[O, First[f]["Sector"]["Space"]["Sites"], FockExpectation[#, f] & /@ # &, q, opts];
StructureFactor[O_, g_GaussianState, sites_List, q_, opts : OptionsPattern[]] := pairAverages[O, sites, WickVEV[#, g] & /@ # &, q, opts];
StructureFactor[O_, H_, sp_FockSpace, temp_, mu_List, q : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] := With[{r = StructureFactor[O, H, sp, temp, q, "ChemicalPotential" -> #, opts] & /@ mu}, If[ListQ[temp], Transpose[r], r]];
StructureFactor[O_, H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], q : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] := StructureFactor[O, H, sp, temp, q, "ChemicalPotential" -> mu, opts];
StructureFactor[O_, H_, sp_FockSpace, temp_, q_, opts : OptionsPattern[]] := pairAverages[O, sp["Sites"], ThermalExpectation[#, H, sp, temp, OptionValue["ChemicalPotential"], Sequence @@ FilterRules[{opts}, Options[ThermalExpectation]]] &, q, opts];
StructureFactor[O_, H_, s_FockSector, temp_, q_, opts : OptionsPattern[]] := pairAverages[O, s["Space"]["Sites"], ThermalExpectation[#, H, s, temp, Sequence @@ FilterRules[{opts}, Options[ThermalExpectation]]] &, q, opts];
pairAverages[O_, sites_, averages_, q_, opts : OptionsPattern[StructureFactor]] := Module[{n = Length[sites], pairs, a, one, connected = TrueQ[OptionValue[StructureFactor, {opts}, "Connected"]]},
   pairs = Subsets[Range[n], {2}];
   a = averages[Join[Table[Dagger[O[r]] ** O[r], {r, sites}], Dagger[O[sites[[#1]]]] ** O[sites[[#2]]] & @@@ pairs, If[connected, O /@ sites, {}]]]; If[! FreeQ[a, $Failed], Return[$Failed]];
   one[c_] := With[{p = Thread[pairs -> c[[n + 1 ;; n + Length[pairs]]]]}, structureFactor[sites, Normal[SparseArray[Join[Table[{i, i} -> c[[i]], {i, n}], p, Reverse[#1] -> lehmannConjugateOne[#2] & @@@ p], {n, n}]],
      If[connected, c[[-n ;;]], 0 sites], q, OptionValue[StructureFactor, {opts}, "Positions"], connected]];
   If[MatchQ[a, {__List}], one /@ a, one[a]]];                       (* a list of temperatures gives a list *)
(* c: the matrix <O[r]^+ O[r']>; its Fourier transform, one momentum or many *)
structureFactor[sites_, c0_List, mean_, q_, position_, connected_] := Module[{n = Length[sites], x = position /@ sites, c = c0, one, many},
   If[TrueQ[connected], c = c - Outer[Times, lehmannConjugateOne[mean], mean]];
   many = If[ListQ[First[x]], MatchQ[q, {__List}], ListQ[q]];
   With[{k = If[many, First[q], q]}, If[ListQ[k] =!= ListQ[First[x]] || (ListQ[k] && Length[k] =!= Length[First[x]]), Message[StructureFactor::momentum, First[x], q]; Return[$Failed]]];
   one[k_] := With[{phase = Exp[I (k . # & /@ x)] /. Dot[a_, b_] :> a b}, With[{s = phase . c . (Exp[-I (k . # & /@ x)] /. Dot[a_, b_] :> a b)/n}, If[NumericQ[s], Chop[N[Re[s]], 10^-13], Simplify[s]]]];
   If[many, one /@ q, one[q]]];
lehmannConjugateOne[x_] := If[NumericQ[x] || ArrayQ[x, _, NumericQ], Conjugate[x], lehmannConj[x]];

(* chi_ab(z) = Sum_nm (w_n - w_m) <m|A_a|n>^* <m|A_b|n> / (z - (E_m - E_n)), and for a constant field also -(1/T) Sum over E_n = E_m of w_n <m|A_a|n>^* <m|A_b|n>, minus the product of the averages *)
Options[LehmannResponse] = Options[LehmannGreen];
LehmannResponse[H_, target_, operators_List, a___, "Temperature" -> temps_List, b___] := LehmannResponse[H, target, operators, a, "Temperature" -> #, b] & /@ temps;
LehmannResponse[H_, sector_FockSector, operators_List, opts : OptionsPattern[]] := Module[{r, sp = sector["Space"], tol = relative[OptionValue["Tolerance"], H, sector], mu = OptionValue["ChemicalPotential"], change, shift, inside},
   If[! PossibleZeroQ[OptionValue["Temperature"]], Message[LehmannGreen::sector]; Return[$Failed]];
   r = excitations[LehmannResponse, H, sector, {fockTerms[sp, #] & /@ operators, fockTerms[sp, Dagger[#]] & /@ operators}, operators, OptionValue["Steps"], tol, OptionValue["ResidueCutoff"]];
   If[r === $Failed, Return[$Failed]];
   (* every level is reached by operators that change N by the same number *)
   change = If[# === {}, 0, opDeltaN[#[[1, 2]]]] & /@ (fockTerms[sp, #] & /@ operators); shift[a_] := mu change[[First[Ordering[Abs[a], -1]]]];
   (* a degenerate ground level: the connected elements of the operators inside it *)
   inside = If[r["Degeneracy"] == 1, 0, Module[{here = AllTrue[fockTerms[sp, #], Function[x, targetSector[parentOf[sector], x[[2]]] === parentOf[sector]]] & /@ operators, states = groundStates[H, sector], means},
      means = MapThread[If[#2, Mean[Table[FockExpectation[#1, v, sector], {v, states}]], 0] &, {operators, here}];
      (Total[Outer[Times, Conjugate[#], #] & /@ Pick[r["Amplitudes"][[1]], UnitStep[tol - Abs[r["Levels"][[1]]]], 1]] - Outer[Times, Conjugate[means], means]) Outer[Times, Boole[here], Boole[here]]]];
   withStatic[lehmannResult[sector, operators, r, r["Energy"] - mu Replace[sector["Constraints"]["N"], All -> 0], Join[r["Levels"][[1]] - shift /@ r["Amplitudes"][[1]], -r["Levels"][[2]] - shift /@ r["Amplitudes"][[2]]],
     Join[Outer[Times, Conjugate[#], #] & /@ r["Amplitudes"][[1]], -Outer[Times, #, Conjugate[#]] & /@ r["Amplitudes"][[2]]], tol, OptionValue["ResidueCutoff"]], tol, 0, inside]];
LehmannResponse::empty = LehmannGreen::empty;
LehmannResponse::mixed = "The operator `1` leads to several sectors. On a space give \"UseSz\" -> False, if it mixes the spins as Sx; in place of a sector with fixed \"Sz\" take the one without.";
(* The poles at zero cancel when an operator acts inside a level, and are dropped; one is left when it leads to another state of the same energy, as S^- in a doublet. At T = 0 the response to a constant
   field is then infinite, and so it is when the operators have connected matrix elements inside the ground level (curie), where at a temperature there is a term 1/T. *)
withStatic[g_, tol_, elastic_, curie_] := Module[{n = Length[g["Modes"]], scale, zero, keep, p, r, infinite},
   scale = If[ArrayQ[g["Residues"], 3, NumericQ], 10^-9 Max[1, Abs[Flatten[g["Residues"]]]], 0];
   zero = If[NumericQ[#], Abs[#] <= tol, PossibleZeroQ[#]] & /@ g["Poles"];
   keep = Flatten[Position[MapThread[#1 && If[MatrixQ[#2, NumericQ], Max[Abs[#2]] <= scale, AllTrue[Flatten[#2], PossibleZeroQ]] &, {zero, g["Residues"]}], False, {1}, Heads -> False]];
   {p, r, zero} = {g["Poles"], g["Residues"], zero}[[All, keep]];
   infinite = Chop[curie + ConstantArray[0, {n, n}], 10^-9] + If[Or @@ zero, Total[Abs[Pick[r, zero]]], 0];
   If[! AllTrue[Flatten[infinite], PossibleZeroQ], Message[LehmannResponse::curie]];
   <|g, "Poles" -> p, "Residues" -> r, "Static" -> MapThread[If[PossibleZeroQ[#2], #1, If[NumericQ[#2], -Sign[#2] Infinity, ComplexInfinity]] &, {elastic + ConstantArray[0, {n, n}] - Total[Pick[r, zero, False]/Pick[p, zero, False]], infinite}, 2]|>];
LehmannResponse::curie = "The operators act inside the ground level, which is degenerate: at zero temperature the response to a constant field is infinite. At a temperature it is finite.";

LehmannResponse[H_, sp_FockSpace, operators_List, opts : OptionsPattern[]] :=
  Module[{temp = OptionValue["Temperature"], mu = OptionValue["ChemicalPotential"], tol = relative[OptionValue["Tolerance"], H, sp], cutoff = OptionValue["ResidueCutoff"], assum = OptionValue["Assumptions"], s, weights, weight, ends,
    terms = fockTerms[sp, #] & /@ operators, shifts, n = Length[operators], poles = {}, residues = {}, elastic, curie, means, zeroT, valid, g},
   s = thermalStates[LehmannResponse, H, sp, mu, FilterRules[{opts}, Options[PartitionFunction]]]; weights = thermalWeights[s, temp]; zeroT = PossibleZeroQ[temp];
   ends = Prepend[Accumulate[Length[s["States"][#]["Energies"]] & /@ s["Keys"]], 0];
   weight = AssociationThread[s["Keys"] -> Table[weights[[ends[[i]] + 1 ;; ends[[i + 1]]]], {i, Length[s["Keys"]]}]];
   shifts = MapThread[With[{x = Union[{opDeltaN[#], If[s["UseSz"], opDeltaSz[sp, #], 0]} & /@ #2[[All, 2]]]}, If[Length[x] > 1, Message[LehmannResponse::mixed, #1]; Throw[$Failed, fwFail], If[x === {}, {0, 0}, First[x]]]] &, {operators, terms}];
   elastic = curie = ConstantArray[0, {n, n}]; means = ConstantArray[0, n];
   valid[k_] := KeyExistsQ[weight, k] || (0 <= k[[1]] <= sp["Count"] && (k[[2]] === All || Abs[k[[2]]] <= Min[k[[1]], sp["Count"] - k[[1]]]/2) && s["Sector"][k]["Dimension"] > 0);
   (* the pairs of states n -> A n: at least one of the two in the ensemble, which with "N" -> n has not all the sectors *)
   Do[Module[{to = {k[[1]] + shift[[1]], If[s["UseSz"], k[[2]] + shift[[2]], All]}, members = Flatten[Position[shifts, shift, {1}, Heads -> False]], from = s["Sector"][k], target, d0, d1, w0, w1, m, r},
      If[valid[to] && (KeyExistsQ[weight, k] || KeyExistsQ[weight, to]),
       target = s["Sector"][to]; d0 = s["States"][k]; d1 = s["States"][to]; w0 = Lookup[weight, Key[k], ConstantArray[0, Length[d0["Energies"]]]]; w1 = Lookup[weight, Key[to], ConstantArray[0, Length[d1["Energies"]]]];
       m = Table[If[terms[[i]] === {}, SparseArray[{}, {target["Dimension"], from["Dimension"]}], fockOperator[{from, target}, terms[[i]]]], {i, members}];
       If[d0["Numeric"] && d1["Numeric"] && VectorQ[Join[w0, w1, d0["Energies"], d1["Energies"]], NumericQ],
        (* all the pairs of states at once: the energies and the weights of the states, not of the levels *)
        Module[{e0 = Join @@ MapThread[ConstantArray, {d0["Energies"], d0["Mult"]}], e1 = Join @@ MapThread[ConstantArray, {d1["Energies"], d1["Mult"]}], x0, x1, difference, w, same, amplitudes, keep},
         x0 = Join @@ MapThread[ConstantArray, {w0, d0["Mult"]}]; x1 = Join @@ MapThread[ConstantArray, {w1, d1["Mult"]}];
         amplitudes = Flatten[Conjugate[d1["Vectors"]] . (# . Transpose[d0["Vectors"]])] & /@ m;
         difference = Flatten[Outer[Subtract, e1, e0]]; w = Flatten[Outer[Subtract, -x1, -x0]]; same = UnitStep[tol - Abs[difference]];
         With[{x = If[KeyExistsQ[weight, k] && KeyExistsQ[weight, to], same, 0] Flatten[ConstantArray[x0, Length[e1]]]}, With[{inside = Outer[Total[x Conjugate[#1] #2] &, amplitudes, amplitudes, 1]}, If[zeroT, curie[[members, members]] += inside, elastic[[members, members]] -= inside/temp]];
          If[to === k, means[[members]] += Total[(x0 # &) /@ (Diagonal[ArrayReshape[#, {Length[e1], Length[e0]}]] & /@ amplitudes), {2}]]];
         keep = Pick[Range[Length[w]], UnitStep[10^-5 cutoff - Abs[w] Total[Abs[amplitudes]^2]], 0];
         If[keep =!= {}, r = ConstantArray[0. I, {Length[keep], n, n}];
          Do[r[[All, members[[i]], members[[j]]]] = w[[keep]] Conjugate[amplitudes[[i, keep]]] amplitudes[[j, keep]], {i, Length[members]}, {j, Length[members]}];
          poles = Join[poles, difference[[keep]]]; residues = Join[residues, r]]],
        m = Normal /@ m;
        Do[r = Table[Tr[lehmannProjector[d0, i] . lehmannConj[Transpose[x]] . lehmannProjector[d1, j] . y], {x, m}, {y, m}];
         If[KeyExistsQ[weight, k] && KeyExistsQ[weight, to] && lehmannZeroQ[Simplify[d1["Energies"][[j]] - d0["Energies"][[i]], assum]], If[zeroT, curie[[members, members]] += w0[[i]] r, elastic[[members, members]] -= w0[[i]] r/temp],
          If[! AllTrue[Flatten[r], PossibleZeroQ], AppendTo[poles, d1["Energies"][[j]] - d0["Energies"][[i]]]; AppendTo[residues, ReplacePart[ConstantArray[0, {n, n}], Flatten[Table[{members[[a]], members[[b]]} -> (w0[[i]] - w1[[j]]) r[[a, b]], {a, Length[members]}, {b, Length[members]}]]]]]],
         {i, Length[d0["Energies"]]}, {j, Length[d1["Energies"]]}];
        If[to === k, means[[members]] += (w0 . levelTraces[d0, #] &) /@ m]]]], {shift, Union[shifts]}, {k, Union[s["Keys"], Select[If[s["UseSz"], # - shift, {#[[1]] - shift[[1]], All}] & /@ s["Keys"], valid]]}];
   {poles, residues} = gatheredPoles[poles, residues, assum, tol, cutoff];
   g = <|"Temperature" -> temp, If[zeroT, With[{ground = Select[s["Keys"], AnyTrue[weight[#], ! PossibleZeroQ[#] &] &]}, {"GroundEnergy" -> First[Pick[s["Energies"], PossibleZeroQ /@ weights, False]], "GroundSectors" -> ground,
        "Degeneracy" -> Total[Pick[s["Mult"], PossibleZeroQ /@ weights, False]]}], Nothing], "Modes" -> operators, "Poles" -> poles, "Residues" -> residues|>;
   With[{product = Outer[Times, lehmannConjugate[means], means]}, If[zeroT, withStatic[g, tol, 0, Simplify[curie - product, assum]], withStatic[g, tol, elastic + product/temp, 0]]]];
lehmannConjugate[x_] := If[VectorQ[x, NumericQ], Conjugate[x], lehmannConj[x]];
(* one pole for each energy, with the sum of the residues *)
gatheredPoles[{}, _, __] := {{}, {}};
gatheredPoles[poles_, residues_, assum_, tol_, cutoff_] := Module[{o, p, r, ends, sums, sizes, keep, groups},
   If[VectorQ[poles, NumericQ] && ArrayQ[residues, 3, NumericQ],
    o = Ordering[poles]; p = N[poles[[o]]]; r = N[residues[[o]]]; ends = Append[Flatten[Position[UnitStep[Differences[p] - tol], 1]], Length[p]]; sizes = Differences[Prepend[ends, 0]];
    p = Differences[Prepend[Accumulate[p][[ends]], 0]]/sizes; r = MapThread[Total[r[[#1 ;; #2]]] &, {ends - sizes + 1, ends}];
    keep = Flatten[Position[Max[Abs[#]] & /@ r, x_ /; x > cutoff, {1}, Heads -> False]]; r = r[[keep]]; If[Max[Abs[Im[r]], 0] < 10^-12, r = Re[r]]; {p[[keep]], r},
    groups = Gather[Range[Length[poles]], lehmannZeroQ[Simplify[poles[[#1]] - poles[[#2]], assum]] &];
    {p, r} = {Simplify[poles[[First[#]]], assum] & /@ groups, Simplify[Total[residues[[#]]], assum] & /@ groups}; keep = Flatten[Position[! AllTrue[Flatten[#], PossibleZeroQ] & /@ r, True, {1}, Heads -> False]]; {p[[keep]], r[[keep]]}]];

(* sigma(z) = (I/z) K(z), K = chi_JJ + <dJ/dA>: with chi = Sum_p R_p/(z - p) it is I (D/z + Sum_p (R_p/p)/(z - p)), D = K(0) = <dJ/dA> - Sum_p R_p/p, with the response of an isolated system *)
Options[Conductivity] = Join[Options[LehmannResponse], {"Period" -> Automatic, "Volume" -> Automatic}];
Conductivity[H_, target_, x_, a___, "Temperature" -> temps_List, b___] := Conductivity[H, target, x, a, "Temperature" -> #, b] & /@ temps;
Conductivity[H_, target : (_FockSpace | _FockSector), x : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  Module[{directions = Flatten[{x}], periods = OptionValue["Period"], sp = spaceOf[target], volume = OptionValue["Volume"], currents, mass, response, p, r, d, states, n, scale},
   n = Length[directions]; If[! ListQ[periods], periods = ConstantArray[periods, n]]; If[volume === Automatic, volume = Length[sp["Sites"]]];
   currents = Table[CurrentOperator[H, directions[[i]], "Period" -> periods[[i]]], {i, n}]; periods = periods /. Automatic -> None; mass = Table[CurrentOperator[H, directions[[{i, j}]], "Period" -> periods[[{i, j}]]], {i, n}, {j, n}];
   If[! FreeQ[{currents, mass}, $Failed], Return[$Failed]];
   scale = scaleOf[H, target];                                      (* the residues go as its square: the cutoff is for operators of order one *)
   response = LehmannResponse[H, target, currents/scale, Sequence @@ FilterRules[{opts}, Options[LehmannResponse]]]; If[response === $Failed, Return[$Failed]];
   mass = If[Head[target] === FockSpace, ArrayReshape[ThermalExpectation[Flatten[mass], H, sp, OptionValue["Temperature"], OptionValue["ChemicalPotential"], Sequence @@ FilterRules[{opts}, Options[ThermalExpectation]]], {n, n}],
     states = groundStates[H, target]; Map[Mean[Table[FockExpectation[#, v, target], {v, states}]] &, mass, {2}]];
   p = response["Poles"]; r = scale^2 response["Residues"]/volume; d = mass/volume - Total[r/p]; d = If[MatrixQ[d, NumericQ], scale Chop[d/scale], Simplify[d, OptionValue["Assumptions"]]];
   <|KeyTake[response, {"Temperature", "GroundEnergy", "GroundSectors", "Degeneracy"}], "Modes" -> directions, "DrudeWeight" -> If[ListQ[x], d, d[[1, 1]]],
    If[n == 2, "HallConductivity" -> With[{q = Total[(r[[All, 1, 2]] - r[[All, 2, 1]])/p^2]}, If[NumericQ[q], Chop[N[-I Pi q]], Simplify[-I Pi q]]], Nothing],
    "Poles" -> Prepend[p, 0], "Residues" -> Prepend[r/p, d]|>];
groundStates[H_, sector_] := If[sector["Dimension"] > $FockDenseLimit || largeQ[sector], LowestStates[H, sector, 1][[2]],
   With[{l = LowestStates[numericMatrix[H, sector], sector["Dimension"]]}, Pick[l[[2]], UnitStep[l[[1]] - First[l[[1]]] - relative[10^-9, H, sector]], 0]]];

(* ================================================================= effective Hamiltonians ================================================ *)
(* H = U h + V, with h diagonal in the occupations. P: the states of the lowest level e0 of h, among those with the given number of electrons; Q: the others.
   The wave operator Omega = P + w, with w from P to Q, solves the equation of Bloch, [Omega, U h] = V Omega - Omega P V Omega, order by order in V:
       w_k = -(U (h - e0))^-1 (V_QP delta_k1 + V_QQ w_(k-1) - Sum_(j<k) w_j v_(k-j)),   v_1 = V_PP,  v_m = V_PQ w_(m-1).
   P H Omega is not Hermitian; with M = Omega^+ Omega = 1 + w^+ w, the Hermitian form M^(1/2) (P H Omega) M^(-1/2) (des Cloizeaux) is that of the
   canonical transformation e^S with S between P and Q only. Everything is exact. U counts the orders: the term of order k has 1/U^(k-1). *)
Options[SchriefferWolff] = {"N" -> Automatic, "Matrix" -> False};
SchriefferWolff[H : Except[_List], U_ /; ! NumericQ[U] && ! ListQ[U], order : (_Integer?Positive | {_Integer?Positive}), opts : OptionsPattern[]] :=
  Module[{space = clusterOf[{H}], terms, large, small, electrons, n = First[Flatten[{order}]], spinRotations, sector, h, low, high, scale, blocks, orders, total},
   terms = fockTerms[space, H];
   If[AnyTrue[terms, opDeltaN[#[[2]]] =!= 0 &], Message[SchriefferWolff::number]; Return[$Failed]];
   If[! FreeQ[terms[[All, 1]], _Real], Message[SchriefferWolff::exact]; Return[$Failed]];
   large = DeleteCases[{Coefficient[#1, U, 1], #2} & @@@ terms, {0, _}];
   small = DeleteCases[{#1 /. U -> 0, #2} & @@@ terms, {0, _}];
   If[large === {} || small === {} || ! VectorQ[large[[All, 1]], NumericQ] || ! AllTrue[terms, PossibleZeroQ[Expand[#[[1]] - (#[[1]] /. U -> 0) - U Coefficient[#[[1]], U, 1]]] &],
    Message[SchriefferWolff::large, U]; Return[$Failed]];
   electrons = Replace[OptionValue["N"], Automatic -> space["Shape"][[1]]];
   (* with the symmetry under spin rotations, the states with the smallest S^z are enough: every multiplet has one *)
   spinRotations = space["Shape"][[2 ;;]] === {1, 2} && spinRotationsQ[space, electrons, small] && spinRotationsQ[space, electrons, large];
   sector = If[spinRotations, FockSector[space, "N" -> electrons, "Sz" -> Mod[electrons, 2]/2], FockSector[space, "N" -> electrons]];
   If[! FockSectorQ[sector] || sector["Dimension"] == 0, Message[SchriefferWolff::electrons, electrons, space["Count"]]; Return[$Failed]];
   h = fockOperator[{sector, sector}, large];
   If[! AllTrue[h["NonzeroPositions"], #[[1]] == #[[2]] &], Message[SchriefferWolff::diagonal, U]; Return[$Failed]];
   h = Normal[Diagonal[h]]; low = Flatten[Position[h, Min[h]]]; high = Complement[Range[Length[h]], low];
   (* a single symbol in front of all the hopping is taken out: the matrices are then of numbers *)
   scale = commonFactor[small[[All, 1]]];
   blocks = fockOperator[{sector, sector}, {#1/scale, #2} & @@@ small];
   orders = blochOrders[Normal[blocks[[low, low]]], blocks[[high, high]], Normal[blocks[[high, low]]], Normal[blocks[[low, high]]], 1/(h[[high]] - Min[h]), n];
   orders = MapIndexed[scale^First[#2]/U^(First[#2] - 1) #1 &, orders];
   If[ListQ[order], orders = {Last[orders]}, orders[[1]] = orders[[1]] + U Min[h] IdentityMatrix[Length[low]]];
   total = Total[orders];
   Which[
    TrueQ[OptionValue["Matrix"]], {Map[effectiveCoefficient, total, {2}], OccupationBasis[sector][[low]]},
    ! AllTrue[OccupationBasis[sector][[low]], AllTrue[Total[Partition[#, space["Count"]/space["Shape"][[1]]], {2}], # == 1 &] &], Message[SchriefferWolff::spins, U]; $Failed,
    spinRotations, spinInvariants[total, sector, low, space["Sites"], 1 + n (Max[Length[Union[Ceiling[Abs[#[[2]]]/2]]] & /@ small] - 1)],
    True, localStrings[total, OccupationBasis[sector][[low]], space]]];

(* The general case: a large part H0 diagonal in the occupations, a perturbation V, and the states at low energy, those on which the projector is 1, all with
   the same energy of H0. The whole Fock space of the cluster is used, so that the result holds for every number of electrons that the projector allows; the
   other states count only if V, applied any number of times, reaches them from those chosen. *)
SchriefferWolff[{H0_, V_}, projector_, order : (_Integer?Positive | {_Integer?Positive}), opts : OptionsPattern[]] :=
  Module[{space = If[FockSectorQ[projector], projector["Space"], clusterOf[{H0, V, projector}]], sector, h, p, low, high, e0, gaps, v, orders, total, states, n = First[Flatten[{order}]]},
   sector = FockSector[space]; If[! FockSectorQ[sector], Return[$Failed]];
   {h, p} = fockOperator[{sector, sector}, fockTerms[space, #]] & /@ {H0, If[FockSectorQ[projector], 0, projector]};
   If[! AllTrue[Join[h["NonzeroPositions"], p["NonzeroPositions"]], #[[1]] == #[[2]] &], Message[SchriefferWolff::diagonal, "{H0, projector}"]; Return[$Failed]];
   {h, p} = Normal[Diagonal[#]] & /@ {h, p}; low = If[FockSectorQ[projector], projector["Indices"] + 1, Flatten[Position[p, 1]]];
   If[low === {} || ! SubsetQ[{0, 1}, Union[p]], Message[SchriefferWolff::projector]; Return[$Failed]];
   v = fockOperator[{sector, sector}, fockTerms[space, V]];
   high = Complement[reachedStates[v, low], low];
   e0 = h[[First[low]]];
   If[! AllTrue[h[[low]] - e0, PossibleZeroQ], Message[SchriefferWolff::level]; Return[$Failed]];
   gaps = Expand[h[[high]] - e0];
   If[AnyTrue[gaps, PossibleZeroQ], Message[SchriefferWolff::gap]; Return[$Failed]];
   orders = blochOrders[Normal[v[[low, low]]], v[[high, high]], Normal[v[[high, low]]], Normal[v[[low, high]]], 1/gaps, n];
   total = If[ListQ[order], Last[orders], Total[orders] + e0 IdentityMatrix[Length[low]]]; states = OccupationBasis[sector][[low]];
   If[TrueQ[OptionValue["Matrix"]], {Map[effectiveCoefficient, total, {2}], states}, localStrings[total, states, space]]];

(* the space of the modes on which the operators act, each of them read by itself: c[i, s] with spin 1/2, c[i], c[i, f] with any flavours, c[i, o, s] *)
clusterOf[list_List] := Module[{modes, labels},
   modes = Union[Cases[ToLadderBasis /@ Union[Cases[list, FermiWick`Private`$opPattern, {0, Infinity}]], (c | cDag)[l__] :> {l}, {0, Infinity}]];
   labels = If[SameQ @@ Length /@ modes && modes =!= {}, Union /@ Transpose[modes], {}];
   Switch[Length[labels],
    1, FockSpace[labels[[1]], "Spins" -> None],
    2, FockSpace[labels[[1]], "Spins" -> If[SubsetQ[$Spins, labels[[2]]], $Spins, labels[[2]]]],
    3, FockSpace[labels[[1]], "Orbitals" -> labels[[2]], "Spins" -> If[SubsetQ[$Spins, labels[[3]]], $Spins, labels[[3]]]],
    _, Message[SchriefferWolff::modes]; Throw[$Failed, fwFail]]];
(* the states that V joins to those chosen, in any number of steps *)
reachedStates[v_, low_] := With[{step = SparseArray[Join[v["NonzeroPositions"], Reverse /@ v["NonzeroPositions"], Transpose[{low, low}]] -> 1, Dimensions[v]]},
   Flatten[Position[FixedPoint[Unitize[# + step . #] &, Normal[SparseArray[List /@ low -> 1, Length[v]]]], 1]]];
(* does a Hermitian operator commute with the spin rotations? With S^z, and with S^+ from every S^z >= 0 (or -1/2) to the next one *)
spinRotationsQ[space_, electrons_, terms_] := AllTrue[terms, opDeltaSz[space, #[[2]]] == 0 &] &&
   AllTrue[Range[-Mod[electrons, 2]/2, Min[electrons, space["Count"] - electrons]/2 - 1], Function[sz,
     Module[{from = FockSector[space, "N" -> electrons, "Sz" -> sz], to = FockSector[space, "N" -> electrons, "Sz" -> sz + 1], raise},
      raise = fockOperator[{from, to}, Table[{1, {a, -(a + 1)}}, {a, 1, space["Count"], 2}]];
      AllTrue[(fockOperator[{to, to}, terms] . raise - raise . fockOperator[{from, from}, terms])["NonzeroValues"], PossibleZeroQ[Expand[#]] &]]]];
commonFactor[coefficients_] := With[{f = DeleteDuplicates[Replace[coefficients, {_?NumericQ x_ :> x, _?NumericQ -> 1}, {1}]]}, If[Length[f] == 1, First[f], 1]];

(* the orders 1 ... n of the effective Hamiltonian, from the blocks of V and the vector 1/(h - e0) of the states of Q *)
blochOrders[vpp_, _, _, _, {}, n_] := PadRight[{vpp}, n, {0 vpp}];                        (* no other states: nothing to eliminate *)
blochOrders[vpp_, vqq_, vqp_, vpq_, inverse_, n_] := Module[{w, v, norm, root, inverseRoot, one = IdentityMatrix[Length[vpp]], none = 0 vpp},
   v[1] = vpp; v[m_] := v[m] = Expand[vpq . w[m - 1]];
   w[1] = -inverse vqp;
   Do[w[k] = Expand[-inverse (vqq . w[k - 1] - Sum[w[j] . v[k - j], {j, k - 1}])], {k, 2, n - 1}];
   norm[k_] := norm[k] = If[k < 2, none, Expand[Sum[Transpose[lehmannConj[w[j]]] . w[k - j], {j, k - 1}]]];
   root[0] = inverseRoot[0] = one;                                                      (* M^(1/2) and M^(-1/2), order by order *)
   Do[root[k] = Expand[(norm[k] - Sum[root[j] . root[k - j], {j, k - 1}])/2];
    inverseRoot[k] = Expand[-Sum[root[j] . inverseRoot[k - j], {j, k}]], {k, n - 1}];
   Table[Expand[Sum[root[i] . v[k - i - l] . inverseRoot[l], {i, 0, k - 1}, {l, 0, k - 1 - i}]], {k, n}]];

(* A matrix on the spin states that commutes with the spin rotations is a combination of products of S_i.S_j on disjoint pairs, times S_i.(S_j x S_k) if it
   is not real. No term has more than `most` spins. *)
spinInvariants[matrix_, sector_, low_, sites_, most_] := Module[{pair, triple, products, operators, columns, rows, solution, size = Min[Length[sites], most]},
   pair[a_, b_] := pair[a, b] = Normal[FockMatrix[SdotS[a, b], {sector, sector}][[low, low]]];
   triple[a_, b_, d_] := triple[a, b, d] = Normal[FockMatrix[SdotScrossS[a, b, d], {sector, sector}][[low, low]]];
   products = {#, matchings[#]} & /@ Subsets[sites, {2, size, 2}];
   operators = Join[{{}}, Join @@ products[[All, 2]]];
   If[! FreeQ[matrix, _Complex],
    operators = Join[operators, Join @@ Table[Join @@ (Function[t, Prepend[#, t] & /@ matchings[Complement[s, t]]] /@ Subsets[s, {3}]), {s, Subsets[sites, {3, size, 2}]}]]];
   columns = Table[Flatten[Fold[Dot, IdentityMatrix[Length[low]], If[Length[#] == 3, triple @@ #, pair @@ #] & /@ o]], {o, operators}];
   (* among more than four spins with a triple product (and more than six without) the products are not independent: the first ones are kept *)
   With[{independent = independentRows[columns]}, columns = columns[[independent]]; operators = operators[[independent]]];
   rows = independentRows[Transpose[columns]];
   solution = Inverse[Transpose[columns][[rows]]] . Flatten[matrix][[rows]];
   If[! AllTrue[Flatten[matrix] - solution . columns, PossibleZeroQ[Expand[#]] &], Message[SchriefferWolff::form]; Return[$Failed]];
   gathered[effectiveCoefficient /@ solution, Map[If[Length[#] == 3, SdotScrossS @@ #, SdotS @@ #] &, operators, {2}]]];
matchings[{}] = {{}};
matchings[{a_, rest__}] := Join @@ Table[Prepend[#, {a, b}] & /@ matchings[DeleteCases[{rest}, b]], {b, {rest}}];
independentRows[m_] := With[{r = RowReduce[Transpose[m]]}, Flatten[FirstPosition[#, 1, Nothing] & /@ r]];

(* A matrix between states that are all the combinations of some local ones is a sum of products of local operators. Each site has a basis of them, as many as the
   matrices on its states; the coefficients are found one site at a time, from the last one. An operator that changes the parity of the number of electrons
   on a site takes a sign from the electrons of the sites before it: O_1 ** O_2 acts as (O_1 (-1)^N_1) x O_2. *)
localBasis[i_] := With[{oneSpin = Function[s, {1, nOp[i, s], cDag[i, s], c[i, s]}], up = SpinUp, dn = SpinDown}, {      (* for spin 1/2: {states of the site, operators}; a state is {n_up, n_down} *)
   {{{0, 1}, {1, 0}}, {1, SzOp[i], SpOp[i], SmOp[i]}},
   {{{0, 0}, {1, 1}}, {1, nTotOp[i], Bdag[i], B[i]}},
   {{{0, 0}, {1, 0}}, oneSpin[up]}, {{{0, 1}, {1, 1}}, oneSpin[up]}, {{{0, 0}, {0, 1}}, oneSpin[dn]}, {{{1, 0}, {1, 1}}, oneSpin[dn]},
   {{{0, 0}, {0, 1}, {1, 0}}, {1, nTotOp[i], SzOp[i], SpOp[i], SmOp[i], cDag[i, up], cDag[i, dn], c[i, up], c[i, dn]}},
   {{{0, 1}, {1, 0}, {1, 1}}, {1, nTotOp[i], SzOp[i], SpOp[i], SmOp[i], cDag[i, up] ** nOp[i, dn], cDag[i, dn] ** nOp[i, up], nOp[i, dn] ** c[i, up], nOp[i, up] ** c[i, dn]}},
   {{{0, 0}, {0, 1}, {1, 0}, {1, 1}}, {1, nTotOp[i], SzOp[i], DOp[i], SpOp[i], SmOp[i], Bdag[i], B[i], cDag[i, up], cDag[i, dn], c[i, up], c[i, dn],
     cDag[i, up] ** nOp[i, dn], cDag[i, dn] ** nOp[i, up], nOp[i, dn] ** c[i, up], nOp[i, up] ** c[i, dn]}}}];
(* for any other site, and any states: the products that create one of the states and annihilate one of them, independent because each has its own matrix element, and the
   others that it has are between states with more electrons *)
localOperators[single_, states_] := Which[
   Length[states] == 1, {1},                                                            (* one state only: nothing acts on this site *)
   single["Shape"][[2 ;;]] === {1, 2}, SelectFirst[localBasis[single["Sites"][[1]]], First[#] === states &][[2]],
   True, Flatten[Table[productOf[Join[cDag @@@ Pick[single["Modes"], s, 1], Reverse[Pick[single["Modes"], r, 1]]]], {s, states}, {r, states}]]];
oddQ[operator_] := OddQ[Count[operator, _c | _cDag, {0, Infinity}]];
localStrings[matrix_, states_, space_] := Module[{sites = space["Sites"], local, found, bases, terms},
   local = Transpose[Partition[#, space["Count"]/Length[sites]] & /@ states]; found = Union /@ local;
   If[Length[states] != Times @@ (Length /@ found), Message[SchriefferWolff::product]; Return[$Failed]];
   (* the rows of the inverse give the coefficients from the elements of a matrix on the states of a site *)
   bases = Table[With[{single = FockSpace[{sites[[k]]}, "Orbitals" -> space["Orbitals"], "Spins" -> space["Spins"]], positions = 1 + FromDigits[#, 2] & /@ found[[k]]},
      With[{operators = localOperators[single, found[[k]]]},
       {operators, Inverse[Transpose[Flatten[Normal[If[# === 1, IdentityMatrix[single["Dimension"]], FockMatrix[#, {FockSector[single], FockSector[single]}]]][[positions, positions]]] & /@ operators]],
        Total[found[[k]], {2}]}]], {k, Length[sites]}];
   terms = exchanges[{effectiveCoefficient[First[#]], Last[#]} & /@ (creatorsFirst /@ stringsOf[matrix, bases])];
   gathered[terms[[All, 1]], terms[[All, 2]]]];
(* the operators that change the parity stand on different sites and anticommute: those that create go first, as one writes a hopping *)
creatorsFirst[{coefficient_, string_}] := Module[{at = Flatten[Position[string, _?oddQ, {1}, Heads -> False]], order, new = string},
   order = Ordering[Boole[FreeQ[#, _cDag]] & /@ string[[at]]];
   new[[at]] = string[[at[[order]]]];
   at = Flatten[Position[new, _B | _Bdag, {1}, Heads -> False]]; new[[at]] = SortBy[new[[at]], Head[#] === B &];        (* the pairs commute *)
   {coefficient Signature[order], new}];
(* S^z S^z on two sites, with S^+ S^- and S^- S^+ on the same sites, half its coefficient and the same other operators, is an exchange S.S *)
exchanges[terms_] := Module[{all = AssociationThread[terms[[All, 2]], terms[[All, 1]]], flipped, list},
   flipped[string_, {p_, q_}] := {ReplacePart[string, {p -> SpOp @@ string[[p]], q -> SmOp @@ string[[q]]}], ReplacePart[string, {p -> SmOp @@ string[[p]], q -> SpOp @@ string[[q]]}]};
   Do[If[KeyExistsQ[all, string] && AllTrue[flipped[string, at], KeyExistsQ[all, #] && PossibleZeroQ[Expand[2 all[#] - all[string]]] &],
      all[Delete[ReplacePart[string, First[at] -> SdotS @@ (First /@ string[[at]])], Last[at]]] = all[string];
      KeyDropFrom[all, Append[flipped[string, at], string]]],
    {string, Keys[all]}, {at, Subsets[Flatten[Position[string, _SzOp, {1}, Heads -> False]], {2}]}];
   list = KeyValueMap[{#2, #1} &, all];
   If[Length[list] < Length[terms], exchanges[list], list]];                        (* once more: a product of two exchanges *)
stringsOf[m_, {}] := {{m[[1, 1]], {}}};
stringsOf[m_, {before___, {operators_, inverse_, _}}] := Module[{d = Sqrt[Length[operators]], big, parts, sign},
   big = Length[m]/d;
   (* the elements between the states of the last site, for every pair of states of the others *)
   parts = inverse . Table[m[[r ;; ;; d, s ;; ;; d]], {r, d}, {s, d}] ~Flatten~ 1;
   sign = If[{before} === {}, {1}, (-1)^Flatten[Outer[Plus, Sequence @@ ({before}[[All, 3]])]]];
   Join @@ MapThread[Function[{o, part}, With[{rest = Expand[If[oddQ[o], # sign & /@ part, part]]},
       If[AllTrue[Flatten[rest], PossibleZeroQ], {}, {#[[1]], If[o === 1, #[[2]], Append[#[[2]], o]]} & /@ stringsOf[rest, {before}]]]], {operators, parts}]];

(* the sum of the products of operators, those with the same coefficient written together: J (S_1.S_2 + S_2.S_3 + ...) *)
gathered[coefficients_, products_] := With[{terms = Select[Transpose[{coefficients, productOf /@ products}], ! PossibleZeroQ[First[#]] &]},
   Total[#[[1, 1]] Total[#[[All, 2]]] & /@ GatherBy[terms, First]]];
productOf[{}] = 1; productOf[{x_}] := x; productOf[l_List] := NonCommutativeMultiply @@ l;
effectiveCoefficient[x_] := If[FreeQ[x, Complex], Expand[x], Simplify[ExpToTrig[Expand[x]]]];
SchriefferWolff::modes = "The ladder operators must all have the same number of labels: c[i, s], c[i], or c[i, o, s].";
SchriefferWolff::number = "The Hamiltonian must conserve the number of electrons.";
SchriefferWolff::exact = "The Hamiltonian has approximate numbers: write them as fractions, or as symbols to be given a value afterwards.";
SchriefferWolff::large = "The Hamiltonian must be the sum of a part proportional to `1`, with numbers as its other coefficients, and of a part without it.";
SchriefferWolff::electrons = "There are no states with `1` electrons in `2` modes.";
SchriefferWolff::diagonal = "The terms proportional to `1` must be diagonal in the occupations of the modes.";
SchriefferWolff::spins = "The lowest level of the terms proportional to `1` has empty or doubly occupied sites: the effective Hamiltonian is not one of spins. \"Matrix\" -> True gives its matrix.";
SchriefferWolff::projector = "The projector must have the values 0 and 1 on the states of the occupations, and 1 at least on one.";
SchriefferWolff::level = "The states chosen do not have the same energy in the large part of the Hamiltonian: put what splits them in the perturbation.";
SchriefferWolff::gap = "Some of the other states, with the same number of electrons, have the same energy as those chosen in the large part of the Hamiltonian.";
SchriefferWolff::product = "The states chosen are not all the combinations of some states of each site: \"Matrix\" -> True gives the matrix.";
SchriefferWolff::form = "The effective Hamiltonian could not be written with products of spin operators.";

(* ================================================================= large sectors ========================================================== *)
(* A sector with N_1 electrons of one spin and N_2 of the other, when H conserves both numbers. A state is a matrix psi[[d, r]]: d runs over the configurations of the second spin, r over those of the
   first, one for each orbit of the group of the symmetries (all of them without symmetries). With h u = r the other components follow (see "the symmetries of a sector"),
       psi(u, d) = chi_h s_h(u) s_h(d) psi(r, h d),
   and so does the same state with the two spins exchanged, a matrix with all the configurations of the first and one for each orbit of the second (turned). The hopping of each spin is then a small sparse
   matrix on the left of one of the two, and an interaction between densities a product element by element. Nothing as large as the matrix of H is ever built: on 16 sites at half filling, with the
   translations, a state has 12870 x 822 elements. The columns carry the square root of the length of their orbit: the scalar product is the ordinary one. *)
LowestStates::large = "In a sector with `1` states only the ground state is computed: LowestStates[H, sector, 1].";
LowestStates::spins = "The Hamiltonian does not conserve the number of electrons of each spin: in a sector with `1` states this is needed.";
LowestStates::steps = "The ground state has not converged in `1` steps: the residual is `2`.";
LehmannGreen::spins = LehmannCorrelation::spins = "In a sector with `1` states the modes must have one spin, and each operator must lead to a sector of its own, as c_k does; got `2`.";

SetAttributes[cached, HoldRest];
cached[key_, value_] := If[KeyExistsQ[$sectorCache, key], $sectorCache[key], $sectorCache[key] = value];
(* The configurations of n electrons with one spin on l orbitals, and what the group does to them: the representatives of the orbits, their places and the lengths of their orbits; for every configuration the
   number of an element h that leads to its representative ("Which"), the sign s_h ("Sign") and the number of the representative ("Column"); for every h the places of the images and the signs ("Moves") *)
configurations[l_, n_, permutations_] := cached[{"configurations", l, n, permutations}, Module[{k = combinations[l, n], smallest, which, sign, r, image, s}, {smallest, which, sign} = orbits[l, k, permutations]; r = Union[smallest];
    <|"States" -> k, "Representatives" -> r, "Places" -> combRank[l, r] + 1, "Length" -> N[Lookup[Counts[smallest], r]], "Which" -> which, "Sign" -> N[sign], "Column" -> Lookup[AssociationThread[r, Range[Length[r]]], smallest],
     "Classes" -> Table[Flatten[Position[which, h, {1}, Heads -> False]], {h, Length[permutations]}],
     "Moves" -> Table[{image, s} = permuteStates[l, g, k]; {Developer`ToPackedArray[combRank[l, image] + 1], Developer`ToPackedArray[N[s]]}, {g, permutations}]|>]];

(* the sector as seen with a given spin (1 or 2) as the first *)
matrixSector[s_FockSector, first_] := matrixSector[s, first, If[symmetricQ[s], s["Group"], {{Range[s["Space"]["Count"]], 1}}]];
matrixSector[s_FockSector, first_, group_] := Module[{l = s["Space"]["Count"]/2, n, permutations, one, two, short},
   n = s["Constraints"]["N"]/2 + {1, -1} s["Constraints"]["Sz"]; If[first == 2, n = Reverse[n]];
   permutations = (#[[;; ;; 2]] + 1)/2 & /@ group[[All, 1]];                      (* of the orbitals: the two spins move together *)
   {one, two} = configurations[l, #, permutations] & /@ n; short = Flatten[Position[one["Length"], x_ /; x < Length[group], {1}, Heads -> False]];
   <|"Orbitals" -> l, "Characters" -> machine[group[[All, 2]]], "First" -> one, "Second" -> two, "Dimensions" -> {Length[two["States"]], Length[one["Representatives"]]},
     (* the columns that some element of the group leaves where they are must have the symmetry themselves *)
     "Short" -> If[short === {}, {}, Transpose[{short, stabilisers[l, one["Representatives"][[short]], Transpose[{permutations, N[group[[All, 2]]]}]]}]]|>];
machine[x_] := With[{y = N[x]}, Developer`ToPackedArray[If[Max[Abs[Im[y]]] < 10.^-13, Re[y], y + 0. I]]];
symmetrise[m_, psi_] := Module[{p = psi, moves = m["Second"]["Moves"]}, Do[p[[All, x[[1]]]] = Sum[h[[2]] moves[[h[[1]], 2]] psi[[moves[[h[[1]], 1]], x[[1]]]], {h, x[[2]]}]/Length[x[[2]]], {x, m["Short"]}]; p];
(* the matrix psi[[all the configurations of b, representatives of a]] -> the same state as [[all the configurations of a, representatives of b]] *)
turned[psi_, characters_, a_, b_] := Module[{column = Sqrt[b["Length"]], order = Ordering[Join @@ a["Classes"]], places, signs},
   (Join @@ Table[If[a["Classes"][[h]] === {}, {}, With[{u = a["Classes"][[h]]}, {places, signs} = b["Moves"][[h]][[All, b["Places"]]];
        characters[[h]] a["Sign"][[u]]/Sqrt[a["Length"][[a["Column"][[u]]]]] Transpose[signs column psi[[places, a["Column"][[u]]]]]]], {h, Length[characters]}])[[order]]];

(* The strings of an operator {coefficient, ladder operators} -> {coefficient, operators of the first spin, operators of the second}, on orbitals: those of the first are brought to the left *)
splitStrings[terms_, first_] := Module[{of = Table[2 - Mod[Abs[o], 2], {o, #}] &, one, two, spins, crossings},
   Table[spins = of[x[[2]]]; one = Pick[x[[2]], spins, first]; two = Pick[x[[2]], spins, 3 - first];
    crossings = Total[Table[Count[spins[[;; i - 1]], 3 - first], {i, Flatten[Position[spins, first]]}]];
    {(-1)^crossings x[[1]], Sign[one] Quotient[Abs[one] + 1, 2], Sign[two] Quotient[Abs[two] + 1, 2]}, {x, terms}]];
conservingQ[split_] := AllTrue[split, Total[Sign[#[[2]]]] == 0 && Total[Sign[#[[3]]]] == 0 &];
(* a sum of strings of one spin on its configurations k, as a sparse matrix (with n rows, if the strings change the number of electrons); a string that is diagonal, as a vector *)
spinMatrix[l_, k_, strings_] := spinMatrix[l, k, strings, Length[k]];
spinMatrix[l_, k_, strings_, n_] := Module[{e, d = Length[k]},
   e = Table[With[{r = applyString[l, x[[2]], k, Range[d]]}, {combRank[l, r[[2]]] + 1, r[[1]], N[x[[1]]] r[[3]]}], {x, strings}];
   summedSparse[Transpose[{Join @@ e[[All, 1]], Join @@ e[[All, 2]]}], machine[Join @@ e[[All, 3]]], {n, d}]];
diagonalVector[l_, k_, string_] := Module[{v = ConstantArray[0., Length[k]], r = applyString[l, string, k, Range[Length[k]]]}, v[[r[[1]]]] = N[r[[3]]]; v];
(* A sum of strings of the first spin from the states of "from" to those of "to": for every h a sparse matrix {column of to, column of from}. The matrix elements <r|A|u> are those of A^+ on r *)
firstPieces[from_, to_, strings_] := Module[{l = from["Orbitals"], r = to["First"]["Representatives"], f = from["First"], e, rows, u, v, column, h},
   e = Table[With[{q = applyString[l, -Reverse[x[[2]]], r, Range[Length[r]]]}, {q[[1]], q[[2]], N[x[[1]]] q[[3]]}], {x, strings}];
   {rows, u, v} = Table[Join @@ e[[All, i]], {i, 3}]; If[rows === {}, Return[{}]];
   u = combRank[l, u] + 1; h = f["Which"][[u]]; column = f["Column"][[u]];
   v = v f["Sign"][[u]] from["Characters"][[h]] Sqrt[to["First"]["Length"][[rows]]/f["Length"][[column]]];
   Table[With[{keep = Pick[Range[Length[h]], h, g]}, {g, summedSparse[Transpose[{rows[[keep]], column[[keep]]}], machine[v[[keep]]], {Length[r], Length[f["Representatives"]]}]}], {g, Union[h]}]];
actFirst[from_, pieces_, psi_] := Module[{sum = 0., places, signs},
   Do[{places, signs} = from["Second"]["Moves"][[x[[1]]]]; sum = sum + x[[2]] . Transpose[signs psi[[places]]], {x, pieces}]; Transpose[sum]];

(* The operator as a function psi -> A psi. Its strings are those of the first spin, those of the second, products of densities, and other products (an exchange, a correlated hopping). The sum has the symmetries
   of the sector, and so have the sums of the first two kinds; a single product has not, and is applied on the representatives alone. *)
matrixOperator[m_, split_] := Module[{l = m["Orbitals"], one = m["First"], two = m["Second"], r, k, chi = m["Characters"], first, second, both, others, vector, diagonal, up, down, products},
   {r, k} = {one["Representatives"], two["States"]};
   first = Cases[split, {x_, a : {__}, {}} :> {x, a}]; second = Cases[split, {x_, {}, b : {__}} :> {x, b}]; both = Cases[split, {_, {__}, {__}}];
   (* everything that is diagonal in the occupations in one matrix, of the size of a state *)
   vector[states_, strings_] := Total[Table[N[x[[1]]] diagonalVector[l, states, x[[2]]], {x, Select[strings, diagonalStringQ[#[[2]]] &]}]] + ConstantArray[0., Length[states]];
   diagonal = Outer[Plus, vector[k, second] + Total[Cases[split, {x_, {}, {}} :> N[x]]], vector[r, first]];
   With[{densities = Select[both, diagonalStringQ[#[[2]]] && diagonalStringQ[#[[3]]] &]}, others = Complement[both, densities];
    If[densities =!= {}, diagonal = diagonal + Transpose[Table[N[x[[1]]] diagonalVector[l, k, x[[3]]], {x, densities}]] . Table[diagonalVector[l, r, x[[2]]], {x, densities}]]];
   diagonal = machine[diagonal];
   {up, down} = MapThread[With[{strings = Select[#2, ! diagonalStringQ[#[[2]]] &]}, If[strings === {}, None, spinMatrix[l, #1["States"], strings]]] &, {{one, two}, {first, second}}];
   products = KeyValueMap[{firstPieces[m, m, {{1, #1}}], spinMatrix[l, k, #2]} &, GroupBy[others, #[[2]] &, Function[g, g[[All, {1, 3}]]]]];
   Function[psi, Module[{sum = diagonal psi}, If[down =!= None, sum = sum + down . psi]; If[up =!= None, sum = sum + turned[up . turned[psi, chi, one, two], chi, two, one]];
     Do[If[x[[1]] =!= {}, sum = sum + x[[2]] . actFirst[m, x[[1]], psi]], {x, products}]; sum]]];

scalarProduct[a_, b_] := If[Developer`PackedArrayQ[a, Real], Total[a b, 2], Total[Conjugate[a] b, 2]];
size[a_] := Norm[a, "Frobenius"];
(* the Lanczos recursion from a state: {diagonal, off-diagonal} of the tridiagonal matrix. It stops after some steps, or when the lowest state has a residual below the tolerance; given the components of an
   eigenvector it repeats the recursion and sums the state, so that three states are in memory and not all of them *)
lanczosRecursion[h_, m_, start_, steps_, tolerance_, components_ : None] := Module[{q = start/size[start], old = 0., w, a = {}, b = {}, beta = 0., n = 0, state = 0., low, done = False, residual = Infinity},
   If[components =!= None, state = components[[1]] q];
   While[! done, n++;
    w = h[q] - beta old; AppendTo[a, Re[scalarProduct[q, w]]]; w = symmetrise[m, w - Last[a] q]; beta = size[w];
    If[tolerance > 0 && (Mod[n, 5] == 0 || beta < 10.^-10), low = lowestTridiagonal[a, b]; residual = beta Abs[Last[low[[2]]]]; done = residual < tolerance];
    If[n >= steps || beta < 10.^-10, done = True];
    If[! done, AppendTo[b, beta]; old = q; q = w/beta; If[components =!= None, state = state + components[[n + 1]] q]]];
   {a, b, state, residual}];
$groundSteps = 1000;
groundMatrix[h_, m_, real_] := Module[{start, a, b, low, state, residual, scale},
   start = BlockRandom[SeedRandom[1]; RandomReal[{-1, 1}, m["Dimensions"]]]; If[! real, start = start + 0. I]; start = symmetrise[m, start];
   {a, b} = lanczosRecursion[h, m, start, 12, 0][[;; 2]]; scale = Max[Abs[a]] + 2 Max[b, 0.];
   {a, b, state, residual} = lanczosRecursion[h, m, start, $groundSteps, 10.^-9 scale];
   If[residual > 10.^-9 scale && Last[Append[b, 1.]] > 10.^-9, Message[LowestStates::steps, Length[a], residual]];
   low = lowestTridiagonal[a, b]; state = lanczosRecursion[h, m, start, Length[a], 0, low[[2]]][[3]]; {low[[1]], state/size[state]}];

(* {energy, state} of the ground state of a sector, with the given spin as the first; the last one is kept: a loop over the momenta asks for it every time *)
groundState[s_, first_, split_] := Module[{key = {s["Space"], s["Constraints"], first, split}, m = matrixSector[s, first]},
   If[Lookup[$lastGround, "Key", None] =!= key, $lastGround = <||>; $lastGround = <|"Key" -> key, "State" -> groundMatrix[matrixOperator[m, split], m, realQ[m, split]]|>]; $lastGround["State"]];
realQ[m_, split_] := AllTrue[m["Characters"], Im[#] == 0 &] && AllTrue[split[[All, 1]], Im[N[#]] == 0 &];
(* the strings of H separated by spin, or None where the methods of this section do not apply *)
separated[H_, s_, first_] := Module[{sp = s["Space"], cs = s["Constraints"], split},
   If[MatrixQ[H] || MatchQ[H, _Function | _Symbol] || sp["Shape"][[3]] =!= 2 || cs["N"] === All || cs["Sz"] === All || cs["Counts"] =!= {}, Return[None]];
   split = splitStrings[fockTerms[sp, H], first]; If[conservingQ[split] && AllTrue[split[[All, 1]], NumericQ], split, None]];
(* the dimension of a sector with symmetries that is not listed: a full column for the orbits that are complete, the trace of the projector for the others *)
symmetricDimension[parent_, group_] := Module[{m = matrixSector[parent, 1, group], moves, places}, moves = m["Second"]["Moves"]; places = Range[First[m["Dimensions"]]];
   (Length[m["First"]["Representatives"]] - Length[m["Short"]]) Length[places] +
    Total[Table[Round[Re[Total[Table[h[[2]] Total[Pick[moves[[h[[1]], 2]], moves[[h[[1]], 1]] - places, 0]], {h, x[[2]]}]]/Length[x[[2]]]]], {x, m["Short"]}]]];

FockState /: MakeBoxes[s : FockState[a_Association], fmt_] := BoxForm`ArrangeSummaryBox[FockState, s, None, {BoxForm`SummaryItem[{"Components: ", Times @@ Dimensions[a["Matrix"]]}]},
   {BoxForm`SummaryItem[{"Constraints: ", shownConstraints[a["Sector"]]}]}, fmt];
(* the vector of a state on the sector with the list of its states: the electrons of the first spin are brought to the left of the others, with a sign *)
vectorOf[state_, s_] := Module[{m = matrixSector[s, 1], l = s["Space"]["Count"]/2, k = s["Indices"], u, d, sign, h, column, places},
   u = Total[Table[bitsOf[2 l, k, 2 a - 1] 2^(l - a), {a, l}]]; d = Total[Table[bitsOf[2 l, k, 2 a] 2^(l - a), {a, l}]];
   sign = 1 - 2 BitAnd[Total[Table[bitsOf[2 l, k, 2 a - 1] countIn[2 l, k, 2 Range[a - 1]], {a, l}]], 1];
   {u, d} = combRank[l, #] + 1 & /@ {u, d}; h = m["First"]["Which"][[u]]; column = m["First"]["Column"][[u]];
   places = Table[With[{of = m["Second"]["Moves"][[g]]}, {of[[1]], of[[2]]}], {g, Length[m["Characters"]]}];
   sign m["Characters"][[h]] m["First"]["Sign"][[u]] Extract[places[[All, 2]], Transpose[{h, d}]] Extract[state, Transpose[{Extract[places[[All, 1]], Transpose[{h, d}]], column}]]/
      Sqrt[m["First"]["Length"][[column]]] If[symmetricQ[s], Sqrt[N[s["Lengths"]]], 1]];
LowestStates[H_ /; ! MatrixQ[H], s_FockSector, k_Integer?Positive] := Module[{split = None, m, e, v},
   checkHamiltonian[H, s]; checkInvariant[H, s];
   If[k == 1 && s["Dimension"] > $FockDenseLimit || largeQ[s], split = separated[H, s, 1]];
   Which[
    split =!= None && k == 1, {e, v} = groundState[s, 1, split];
     {{e}, {If[largeQ[s], FockState[<|"Sector" -> s, "Matrix" -> v|>], vectorOf[v, s]]}},
    largeQ[s], If[split === None, Message[LowestStates::spins, s["Dimension"]], Message[LowestStates::large, s["Dimension"]]]; $Failed,
    True, m = numericMatrix[H, s]; If[m === $Failed, $Failed, LowestStates[m, k]]]];
(* The expectation value in a state of a large sector. An operator and its images under the group have the same one: their mean has the symmetries; the strings that change the number of electrons of a spin
   have none *)
FockExpectation[expr_, FockState[a_Association]] := Module[{s = a["Sector"], terms, group, split, psi = a["Matrix"]}, terms = fockTerms[s["Space"], expr];
   group = If[symmetricQ[s], s["Group"][[All, 1]], {Range[s["Space"]["Count"]]}];
   split = Select[splitStrings[Join @@ Table[{#1/Length[group], Sign[#2] g[[Abs[#2]]]} & @@@ terms, {g, group}], 1], conservingQ[{#}] &];
   split = KeyValueMap[Prepend, GroupBy[split, Rest -> First, Total]];
   If[split === {}, 0., scalarProduct[psi, matrixOperator[matrixSector[s, 1], split][psi]]]];

(* A sum of strings, separated by spin, on a state: from one sector to another. For every string of the first spin, the sum of those of the second that stand with it *)
applySeparated[from_, to_, split_, psi_] := Module[{l = from["Orbitals"], k = from["Second"]["States"], n = Length[to["Second"]["States"]], sum = 0., pieces, right},
   KeyValueMap[Function[{one, others},
     pieces = firstPieces[from, to, {{1, one}}];
     If[pieces =!= {}, right = actFirst[from, pieces, psi];
      sum = sum + If[others[[All, 2]] === {{}}, N[others[[1, 1]]] right, spinMatrix[l, k, others, n] . right]]],
    GroupBy[split, #[[2]] &, Function[g, g[[All, {1, 3}]]]]]; sum];

(* The same as excitations, without the matrix of H and with a recursion for each operator; the columns are those of the spin that the operators change. None where this does not apply *)
excitationsWithoutMatrix[head_, H_, s_, strings_, targets_, names_, steps_, cutoff_] := Module[{spins, spin, split, parts, m, e0, psi, to, phi, norm, a, b, values, vectors, result, levels, amplitudes},
   spins = Union[2 - Mod[Abs[Flatten[Select[Flatten[strings, 2][[All, 2]], OddQ[Length[#]] &]]], 2]]; spin = If[spins === {}, 1, First[spins]];
   split = separated[H, s, spin]; parts = Map[splitStrings[#, spin] &, strings, {2}];
   (* every string of an operator must change the numbers of electrons of the two spins in the same way, and nothing may be left to do for the second spin alone where it is odd *)
   If[Length[spins] > 1 || ! AllTrue[targets, DuplicateFreeQ] || split === None || AnyTrue[Flatten[parts, 1], Length[Union[Total[Sign[#[[2]]]] & /@ #]] > 1 &],
    If[! largeQ[s], Return[None]]; If[split === None, Message[LowestStates::spins, s["Dimension"]], Message[MessageName[head, "spins"], s["Dimension"], names]]; Throw[$Failed, fwFail]];
   m = matrixSector[s, spin]; {e0, psi} = groundState[s, spin, split];
   result = Table[levels = {}; amplitudes = {};
     Do[If[targets[[j, i]]["Dimension"] > 0 && parts[[j, i]] =!= {}, to = matrixSector[targets[[j, i]], spin];
       phi = applySeparated[m, to, parts[[j, i]], psi]; norm = If[MatrixQ[phi], size[phi]^2, 0.];
       If[norm > cutoff, phi = symmetrise[to, phi]; {a, b} = lanczosRecursion[matrixOperator[to, split], to, phi, steps, 0][[;; 2]];
        {values, vectors} = Eigensystem[If[b === {}, {a}, DiagonalMatrix[a] + DiagonalMatrix[b, 1] + DiagonalMatrix[b, -1]]];
        levels = Join[levels, values - e0]; amplitudes = Join[amplitudes, Sqrt[norm] Abs[vectors[[All, {1}]]] . {UnitVector[Length[names], i]}]]], {i, Length[names]}];
     {levels, amplitudes}, {j, Length[strings]}];
   <|"Energy" -> e0, "Degeneracy" -> 1, "Levels" -> result[[All, 1]], "Amplitudes" -> result[[All, 2]]|>];

(* An operator has a symmetry if its strings, in normal order, are those of the operator with the modes exchanged. In normal order the creators come first, both in the order of the modes. *)
normalStrings[terms_] := Module[{done = {}, left = terms, x, ops, i}, While[left =!= {}, {x, ops} = First[left]; left = Rest[left];
    i = SelectFirst[Range[Length[ops] - 1], ! inOrderQ[ops[[#]], ops[[# + 1]]] &];
    Which[MissingQ[i], AppendTo[done, ops -> x],
     ops[[i]] == ops[[i + 1]], Null,
     True, PrependTo[left, {-x, ReplacePart[ops, {i -> ops[[i + 1]], i + 1 -> ops[[i]]}]}]; If[ops[[i]] == -ops[[i + 1]], PrependTo[left, {x, Delete[ops, {{i}, {i + 1}}]}]]]]; Merge[done, Total]];
inOrderQ[a_, b_] := If[a > 0, b < 0 || a < b, b < 0 && a > b];
(* The tolerance on the energies follows the unit of H: it is in units of its smallest coefficient, below an exchange 4 t^2/U, but above the rounding, 10^-13 of the largest one. Coefficients that are only rounding are left out *)
coefficients[H_, target_] := With[{x = Which[MatrixQ[H], Flatten[N[Normal[H]]], MatchQ[H, _Function | _Symbol], {}, True, N[Cases[fockTerms[spaceOf[target], H], {k_, {__}} :> k]]]}, With[{a = Abs[Select[x, NumericQ]]}, Select[a, # > 10^-12 Max[a] &]]];
scaleOf[H_, target_] := Max[Replace[coefficients[H, target], {} -> {1}]];
relative[tolerance_, H_, target_] := With[{a = Replace[coefficients[H, target], {} -> {1}]}, Max[tolerance Min[a], 10^-13 Max[a]]];
(* A Hamiltonian given as an expression: is it Hermitian, and does it keep the constraints of the sector? A term that led out of it would be dropped without a word. The strings of its two halves are compared
   in normal order, with the symbols real. *)
checkHamiltonian[H_, target_] := If[! MatrixQ[H] && ! MatchQ[H, _Function | _Symbol], Module[{sp = spaceOf[target], terms, strings, zeroQ, cs, complex, conjugate, marked},
    terms = fockTerms[sp, H]; strings = nonzero[normalStrings[terms]]; zeroQ = If[NumericQ[#], Abs[N[#]] < 10.^-9, PossibleZeroQ[#]] &;
    (* a symbol is real, unless H has its conjugate too *)
    complex = Union[Cases[terms[[All, 1]], Conjugate[a_] :> a, {0, Infinity}]];
    conjugate[x_] := lehmannConj[x] /. Join[Conjugate[#] -> marked[#] & /@ complex, # -> Conjugate[#] & /@ complex] /. marked[a_] :> a;
    If[! AllTrue[Merge[{strings, -normalStrings[{conjugate[#1], -Reverse[#2]} & @@@ terms]}, Total], zeroQ], Message[FockSector::hermitian]; Throw[$Failed, fwFail]];
    If[! FockSectorQ[target] && ! AllTrue[Keys[strings], opDeltaN[#] == 0 &], Message[FockSpace::number]; Throw[$Failed, fwFail]];
    If[FockSectorQ[target], cs = target["Constraints"];
     If[! AllTrue[Keys[strings], (cs["N"] === All || opDeltaN[#] == 0) && (cs["Sz"] === All || opDeltaSz[sp, #] == 0) && AllTrue[cs["Counts"], Function[k, Total[Sign[Select[#, Function[o, MemberQ[k[[1]], Abs[o]]]]]] == 0]] &],
      Message[FockSector::leaves]; Throw[$Failed, fwFail]]]]];
FockSpace::number = "The Hamiltonian does not conserve the number of electrons, as this function needs. For a quadratic one with pairing there are BdGMatrix and GaussianState.";
FockSector::hermitian = "The Hamiltonian is not Hermitian: a hopping, for instance, needs its conjugate, as PlusHC gives.";
FockSector::leaves = "The Hamiltonian leads out of the sector: some of its terms change \"N\", \"Sz\" or the \"Counts\". Take a sector without that constraint.";
checkInvariant[H_, s_] := If[symmetricQ[s] && ! MatrixQ[H] && ! MatchQ[H, _Function | _Symbol], Module[{sp = s["Space"], terms, block, p, reference},
    terms = fockTerms[sp, H]; block = sp["Count"]/Length[sp["Sites"]]; reference = normalStrings[terms];
    Do[p = Flatten[Table[block (i - 1) + j, {i, g[[1]]}, {j, block}]];
     If[! AllTrue[Merge[{reference, -normalStrings[{#1, Sign[#2] p[[Abs[#2]]]} & @@@ terms]}, Total], If[NumericQ[#], Abs[N[#]] < 10.^-9, PossibleZeroQ[#]] &], Message[FockSector::invariant]; Throw[$Failed, fwFail]], {g, symmetryKey[s]}]]];

(* ================================================================= argument guards ======================================================== *)
(* Every public function: a failure deep inside (e.g. a sector that cannot be built, a mode that is not in the space) returns
   $Failed from the outermost call, and a call that matches no definition gives a message and $Failed instead of staying
   unevaluated. *)
General::args = "Invalid arguments in `1`. The forms accepted are given by ?`2`.";
abbreviated[x_] := If[LeafCount[x] > 20, Skeleton[Head[x]], x];                       (* a Hamiltonian or a space would fill the screen *)
FockSpace[args___] /; ! MatchQ[{args}, {_Association} | {_List, OptionsPattern[]}] := (Message[FockSpace::args, {args}]; $Failed);
$fockPublic = {ModeIndex, OccupationBasis, BasisState, StateToKet, FockMatrix, FockExpectation, ReducedDensityMatrix, EntanglementEntropy, ToPauliStrings, FromPauliStrings, SpinSquared, ParticleHoleOperator, TimeReversal, SectorBlock, LowestStates, LehmannGreen, LehmannCorrelation, GreenMatrix, PartitionFunction, GrandPotential, SchriefferWolff, SpectralFunction, LehmannSelfEnergy, Thermodynamics, ThermalExpectation, StructureFactor, LehmannResponse, Conductivity};
Scan[Function[f,
   f[args___] := (Message[f::args, HoldForm[f][##] & @@ (abbreviated /@ {args}), f]; $Failed);
   DownValues[f] = Prepend[DownValues[f], HoldPattern[f[args___]] :> Block[{$fwInside = True}, Catch[f[args], fwFail]] /; ! TrueQ[$fwInside]]],
  $fockPublic];

End[];
EndPackage[];
