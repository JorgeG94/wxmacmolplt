/*
 * Whether a mode of a transition state connects a reactant and a product
 * (TransitionStateCheck.h).
 *
 * Usage: core_transition_state_test <MacMolPlt.Prefs.xml> <directory of the GAMESS logs>
 */

#include "FileReader.h"
#include "Frame.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "TestPrefs.h"
#include "TransitionStateCheck.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

bool Refused(const std::function<void()> & call) {
	try {
		call();
	} catch (const std::invalid_argument &) {
		return true;
	}
	return false;
}

/*
 * Computed with PySCF at HF/3-21G: the transition state, its imaginary mode as the
 * displacements of the atoms, and the minima reached from both sides of it. Angstrom.
 */
struct Reaction {
	std::vector<int> elements;
	std::vector<double> reactant, transition, product, mode;
};
/// HNC to HCN, 1216i.
const Reaction kIsocyanide = {
	{6, 7, 1},
	{0.0545, -0.5961, -0.0018, 0.5973, 0.4287, -0.0005, 1.0575, 1.2975, 0.0006},
	{0.0019, 0.0005, -0.0024, 1.1845, -0.0062, 0.0020, 0.3849, 1.1520, -0.0018},
	{0.4588, 0.4094, -0.0010, 1.1992, -0.4537, 0.0024, -0.2248, 1.2067, -0.0041},
	{0.0497, 0.0691, 0.0001, 0.0229, -0.0661, 0.0001, -0.9103, 0.0951, -0.0034}};
/// Ammonia turned inside out, 616i.
const Reaction kInversion = {{7, 1, 1, 1},
							 {0.0277, -0.0004, 0.1120, 0.9897, -0.0009, -0.1705, -0.4531, 0.8326,
							  -0.1711, -0.4535, -0.8336, -0.1696},
							 {0.0277, -0.0005, 0.0046, 1.0190, -0.0007, 0.0045, -0.4676, 0.8581,
							  0.0039, -0.4681, -0.8588, 0.0054},
							 {0.0277, -0.0006, -0.1028, 0.9897, -0.0006, 0.1795, -0.4530, 0.8329,
							  0.1789, -0.4535, -0.8333, 0.1804},
							 {-0.0000, -0.0001, -0.1126, 0.0001, 0.0005, 0.5215, 0.0000, 0.0005,
							  0.5215, 0.0000, 0.0005, 0.5215}};
/// Acetaldehyde to vinyl alcohol, 2513i.
const Reaction kTautomers = {
	{6, 6, 8, 1, 1, 1, 1},
	{0.0703,  0.0946,  -0.0325, 1.5731, -0.0158, -0.0432, 2.3337, 0.9215,  0.0138,  1.9462, -1.0343,
	 -0.1081, -0.3342, -0.4548, 0.8119, -0.2229, 1.1323,  0.0333, -0.3385, -0.3452, -0.9369},
	{0.0267, -0.1122, 0.0809,  1.4453, -0.1382, -0.0010, 1.8542,  1.0480,  -0.2660, 2.1495, -0.9327,
	 0.1480, -0.5095, -0.7938, 0.7147, 0.6238,  1.3096,  -0.0726, -0.4220, -0.0048, -0.9015},
	{-0.0083, -0.3900, 0.0254,  1.2735, -0.1087, 0.0870, 1.8856,  1.0670,  -0.2844, 2.0002, -0.8038,
	 0.4504,  -0.3678, -1.3454, 0.3456, 1.2612,  1.7244, -0.6171, -0.7363, 0.3096,  -0.3400},
	{0.0125, -0.0482, 0.0077,  -0.0421, -0.0330, 0.0165, -0.0288, 0.0317,  -0.0049, 0.0127, 0.0295,
	 0.0564, 0.0187,  -0.1076, -0.0650, 0.8047,  0.3455, -0.2558, -0.0254, 0.1970,  0.0538}};

std::unique_ptr<MoleculeData> Molecule(const std::vector<int> & elements,
									   const std::vector<double> & x) {
	auto molecule = std::make_unique<MoleculeData>(nullptr);
	Frame & frame = *molecule->GetCurrentFramePtr();
	for (std::size_t i = 0; i < elements.size(); i++)
		frame.AddAtom(elements[i],
					  CPoint3D(static_cast<float>(x[3 * i]), static_cast<float>(x[3 * i + 1]),
							   static_cast<float>(x[3 * i + 2])));
	Progress progress;
	molecule->AtomAdded();
	frame.SetBonds(gPreferences, false, &progress);
	return molecule;
}

struct Mode {
	std::string frequency;
	std::vector<double> moves; ///< of the atoms, not mass-weighted
};

void SetModes(Frame & frame, const std::vector<Mode> & modes) {
	VibRec vibrations(static_cast<long>(modes.size()), frame.GetNumAtoms());
	vibrations.Frequencies.clear();
	std::size_t at = 0;
	for (const Mode & mode : modes) {
		vibrations.Frequencies.push_back(mode.frequency);
		for (long i = 0; i < frame.GetNumAtoms(); i++) {
			const float root = gPreferences->GetSqrtAtomMass(frame.GetAtomType(i) - 1);
			const std::size_t j = 3 * static_cast<std::size_t>(i);
			vibrations.NormMode[at++] = CPoint3D(static_cast<float>(mode.moves[j]) * root,
												 static_cast<float>(mode.moves[j + 1]) * root,
												 static_cast<float>(mode.moves[j + 2]) * root);
		}
	}
	frame.SetFrequencies(vibrations);
}

std::vector<double> Opposite(std::vector<double> moves) {
	for (double & value : moves) value = -value;
	return moves;
}

/// The molecules of a reaction, the transition state with these modes.
struct Case {
	std::unique_ptr<MoleculeData> reactant, transition, product;

	Case(const Reaction & reaction, const std::vector<Mode> & modes)
		: reactant(Molecule(reaction.elements, reaction.reactant)),
		  transition(Molecule(reaction.elements, reaction.transition)),
		  product(Molecule(reaction.elements, reaction.product)) {
		SetModes(*transition->GetCurrentFramePtr(), modes);
	}
	mmp::ModeCheck Compare(long mode) const {
		return mmp::CheckMode(*reactant->GetCurrentFramePtr(), *product->GetCurrentFramePtr(),
							  *transition->GetCurrentFramePtr(), mode, *gPreferences);
	}
};

/// The molecule turned, with its modes.
void Turn(MoleculeData & molecule) {
	Matrix4D turn;
	RotateAroundAxis(turn, CPoint3D(0.36f, -0.48f, 0.8f), 137.0f);
	const auto target = std::make_unique<MoleculeData>(nullptr);
	Frame & turned = *target->GetCurrentFramePtr();
	for (const mpAtom & atom : molecule.GetCurrentFramePtr()->GetAtoms()) {
		CPoint3D place;
		Rotate3DPt(turn, atom.Position, &place);
		turned.AddAtom(atom.GetType(), place + CPoint3D(3.0f, -2.0f, 7.0f));
	}
	molecule.SuperimposeCurrentFrame(turned);
}

void TestBonds() {
	for (const Reaction * reaction : {&kIsocyanide, &kTautomers}) {
		const Case made(*reaction,
						{{"1000.0i", reaction->mode}, {"900.0i", Opposite(reaction->mode)}});
		const mmp::ModeCheck one = made.Compare(0), other = made.Compare(1);
		Check(one.match == mmp::ModeMatch::Connects && other.match == mmp::ModeMatch::Connects,
			  "a hydrogen shift connects its two sides");
		Check(one.forward != other.forward, "the sign of the mode says which side is which");
		Check(one.bonds.size() == 2, "one bond breaks and one forms");
		for (const mmp::ModeCheck & check : {one, other})
			for (const mmp::ModeBond & bond : check.bonds)
				Check(bond.moves && (bond.rate > 0.0) != bond.change.forms &&
						  (bond.product > bond.transition) != bond.change.forms &&
						  (bond.transition > bond.reactant) != bond.change.forms,
					  "towards the product a breaking bond grows and a forming one shrinks");
		Turn(*made.transition);
		const mmp::ModeCheck turned = made.Compare(0);
		Check(turned.match == one.match && turned.forward == one.forward &&
				  std::fabs(turned.bonds[0].rate - one.bonds[0].rate) < 1.0e-3,
			  "a turned transition state gives the same");
	}
}

void TestOtherModes() {
	const std::vector<double> & x = kIsocyanide.transition;
	std::vector<double> away(9, 0.0);
	for (std::size_t k = 0; k < 3; k++) away[6 + k] = x[6 + k] - 0.5 * (x[k] + x[3 + k]);
	const Case hydrogen(kIsocyanide, {{"500.0i", away}});
	const mmp::ModeCheck leaves = hydrogen.Compare(0);
	Check(leaves.match == mmp::ModeMatch::Unrelated && leaves.bonds[0].moves,
		  "a hydrogen that leaves both atoms does not go from one to the other");

	std::vector<double> bend(21, 0.0);
	bend[11] = 1.0; // the hydrogen that stays on its carbon, out of the plane
	const Case tautomers(kTautomers, {{"100.0i", bend}});
	const mmp::ModeCheck still = tautomers.Compare(0);
	Check(still.match == mmp::ModeMatch::Unrelated && !still.bonds[0].moves &&
			  !still.bonds[1].moves,
		  "a bend elsewhere has nothing to do with the reaction");

	std::vector<double> along(21, 0.0); // the hydrogen towards the oxygen
	for (std::size_t k = 0; k < 3; k++) {
		const std::vector<double> & t = kTautomers.transition;
		// Across its bond to the carbon, which so keeps its length
		const double direction[3] = {t[15] - t[0], t[16] - t[1], t[17] - t[2]};
		const double wanted[3] = {t[6] - t[15], t[7] - t[16], t[8] - t[17]};
		double dot = 0.0, square = 0.0;
		for (std::size_t j = 0; j < 3; j++) {
			dot += direction[j] * wanted[j];
			square += direction[j] * direction[j];
		}
		along[15 + k] = wanted[k] - direction[k] * dot / square;
	}
	const Case half(kTautomers, {{"100.0i", along}});
	const mmp::ModeCheck partly = half.Compare(0);
	Check(partly.match == mmp::ModeMatch::Partly && partly.bonds[0].moves != partly.bonds[1].moves,
		  "one that changes only one of the bonds does so partly");
}

void TestWithoutBonds() {
	const Case made(kInversion, {{"615.7i", kInversion.mode},
								 {"300.0i", {0, 0, 0, 1, 0, 0, -0.5, 0.866, 0, -0.5, -0.866, 0}}});
	const mmp::ModeCheck inversion = made.Compare(0);
	std::printf("      to the product %.2f, to the reactant %.2f\n", inversion.toProduct,
				inversion.toReactant);
	Check(inversion.bonds.empty() && inversion.match == mmp::ModeMatch::Connects &&
			  inversion.forward,
		  "the inversion of ammonia connects its two forms, without a bond that changes");
	Check(inversion.toProduct > 0.4 && inversion.toReactant < -0.4,
		  "one way goes to the product, the other to the reactant");
	Check(made.Compare(1).match == mmp::ModeMatch::Unrelated,
		  "a breathing mode does not, though it goes some way to both");
}

void TestImaginaryModes() {
	const std::size_t atoms = kTautomers.elements.size();
	std::vector<double> shift, turn;
	for (std::size_t i = 0; i < atoms; i++) {
		shift.insert(shift.end(), {0.0, 1.0, 0.5});
		turn.insert(turn.end(),
					{-kTautomers.transition[3 * i + 1], kTautomers.transition[3 * i], 0.0});
	}
	const Case made(kTautomers, {{"3000.0i", shift},
								 {"50.0i", turn},
								 {"30.0i", kTautomers.mode},
								 {"2512.7i", kTautomers.mode},
								 {"618.0", kTautomers.mode}});
	Check(mmp::ImaginaryModes(*made.transition->GetCurrentFramePtr(), *gPreferences) ==
			  std::vector<long>({3, 2}),
		  "translations and rotations are no modes, and the largest comes first");
	Check(mmp::ImaginaryModes(*made.reactant->GetCurrentFramePtr(), *gPreferences).empty(),
		  "a frame without modes has none");
}

/// How many imaginary modes a GAMESS log has.
std::size_t ImaginaryInLog(const std::string & path) {
	MoleculeData molecule(nullptr);
	Progress progress;
	WinPrefs prefs(*gPreferences);
	FileReader reader(&molecule, &prefs, &progress);
	if (reader.ReadFile(path) <= 0) return 999;
	return mmp::ImaginaryModes(*molecule.GetCurrentFramePtr(), prefs).size();
}

void TestInsert() {
	const Case made(kTautomers, {{"2512.7i", kTautomers.mode}});
	MoleculeData & document = *made.reactant;
	const float before = document.GetFrame(0)->GetAtom(3).Position.x;
	const mmp::ModeCheck expected = made.Compare(0);
	Turn(*made.transition);
	const Frame * const added =
		mmp::InsertStructure(document, 0, *made.transition->GetCurrentFramePtr());
	Check(document.GetNumFrames() == 2 && document.GetFrame(1) == added &&
			  document.GetCurrentFramePtr() == added,
		  "a structure is added after the frame and shown");
	Check(document.GetFrame(0)->GetAtom(3).Position.x == before, "the frame before is not moved");
	Check((added->GetAtom(0).Position - document.GetFrame(0)->GetAtom(0).Position).Magnitude() <
			  1.0f,
		  "it is laid on that frame");
	const mmp::ModeCheck check = mmp::CheckMode(
		*document.GetFrame(0), *made.product->GetCurrentFramePtr(), *added, 0, *gPreferences);
	Check(check.match == expected.match && check.forward == expected.forward &&
			  std::fabs(check.bonds[1].rate - expected.bonds[1].rate) < 1.0e-3,
		  "its modes come along and are turned with it");

	const auto other = Molecule(kIsocyanide.elements, kIsocyanide.product);
	Check(Refused([&] { mmp::InsertStructure(document, 0, *other->GetCurrentFramePtr()); }) &&
			  Refused([&] { mmp::InsertStructure(document, 7, *added); }) &&
			  document.GetNumFrames() == 2,
		  "other atoms and frames that do not exist are refused");
	Check(Refused([&] {
			  mmp::CheckMode(*document.GetFrame(0), *other->GetCurrentFramePtr(), *added, 0,
							 *gPreferences);
		  }) &&
			  Refused([&] {
				  mmp::CheckMode(*document.GetFrame(0), *document.GetFrame(0), *added, 1,
								 *gPreferences);
			  }),
		  "so are they, and modes that do not exist, in a comparison");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: core_transition_state_test <MacMolPlt.Prefs.xml> <logs>\n");
		return 2;
	}
	TestBonds();
	TestOtherModes();
	TestWithoutBonds();
	TestImaginaryModes();
	const std::string logs = argv[2];
	Check(ImaginaryInLog(logs + "/exam36.log") == 1, "exam36 is a transition state");
	Check(ImaginaryInLog(logs + "/exam21.log") == 3, "exam21 has three imaginary modes");
	Check(ImaginaryInLog(logs + "/exam01.log") == 0, "exam01 has no modes");
	TestInsert();
	std::printf("%d failures\n", gFailures);
	return gFailures ? 1 : 0;
}
