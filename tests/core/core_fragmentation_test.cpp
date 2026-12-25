/*
 * The fragments of a fragmented calculation: what the metalquicha reader takes
 * from a deck, its output and its optimization record, what it refuses, the
 * questions asked about them, and how they follow edits of the atoms.
 *
 * Usage: core_fragmentation_test <MacMolPlt.Prefs.xml> <tests/golden/inputs>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Fragmentation.h"
#include "Frame.h"
#include "Internals.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Camera.h"
#include "Math3D.h"
#include "Scene.h"
#include "ScenePicker.h"
#include "TestPrefs.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

namespace fs = std::filesystem;
using mmp::AtomPair;
using mmp::Fragmentation;

namespace {

int failures = 0;
fs::path scratch;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

std::string Write(const std::string & name, const std::string & content) {
	const fs::path path = scratch / name;
	std::ofstream out(path, std::ios::binary);
	out << content;
	return path.string();
}

struct Loaded {
	MoleculeData data{NULL};
	Progress progress;
	FileReader reader{&data, gPreferences, &progress};
	long result = 0;

	explicit Loaded(const std::string & path) { result = reader.ReadFile(path); }
	Frame & frame() { return *data.GetCurrentFramePtr(); }
	const Fragmentation & Fragments() { return frame().GetFrameFragmentation(); }
	bool Refused(const std::string & text) const {
		const std::string message = reader.AbortMessage() ? reader.AbortMessage() : "";
		const bool refused = result == 0 && message.find(text) != std::string::npos;
		if (!refused) std::printf("      got result %ld, \"%s\"\n", result, message.c_str());
		return refused;
	}
};

/// A chain C0-C1-C2-C3, each carbon with one hydrogen (atoms 4 to 7).
std::string Deck(const std::string & extra) {
	return R"({"model": {"method": "xtb-gfn1"}, "molecules": [{
  "symbols": ["C", "C", "C", "C", "H", "H", "H", "H"],
  "geometry": [0,0,0, 1.5,0,0, 3,0,0, 4.5,0,0, 0,1.1,0, 1.5,1.1,0, 3,1.1,0, 4.5,1.1,0],
  "connectivity": [[0, 1, 1], [2, 1, 1], [2, 3, 1]])" +
		   extra + "}]}";
}

const char * const kPair = R"(, "fragments": [[0, 4, 1, 5], [7, 6, 3, 2]],
  "fragment_charges": [1, -1], "fragment_multiplicities": [2, 1])";

std::vector<long> List(std::initializer_list<long> values) { return values; }

bool SameCaps(const std::vector<mmp::FragmentCap> & caps, const std::vector<AtomPair> & expected) {
	std::vector<AtomPair> got;
	for (const mmp::FragmentCap & cap : caps) got.emplace_back(cap.kept, cap.gone);
	return got == expected;
}

void TestDeck() {
	Loaded file(Write("pair.json", Deck(kPair)));
	CHECK(file.result > 0);
	const Fragmentation & f = file.Fragments();
	CHECK(f.fragments.size() == 2 && f.hydrogenCaps);
	if (f.fragments.size() != 2) return;
	CHECK(f.fragments[0].atoms == List({0, 1, 4, 5}));
	CHECK(f.fragments[1].atoms == List({2, 3, 6, 7}));
	CHECK(f.fragments[0].charge == 1 && f.fragments[1].charge == -1);
	CHECK(f.fragments[0].multiplicity == 2 && f.fragments[1].multiplicity == 1);
	CHECK(f.listedBonds == (std::vector<AtomPair>{{0, 1}, {1, 2}, {2, 3}}));
	CHECK(file.data.HasFragmentation());

	const mmp::FragmentMembership membership = mmp::MembershipOf(f, 8);
	CHECK(mmp::IsCutBond(membership, 1, 2));
	CHECK(!mmp::IsCutBond(membership, 0, 1));
	CHECK(!mmp::IsCutBond(membership, 1, 2, BondOrder::kHydrogenBond));
	CHECK(!mmp::IsCutBond(membership, 1, 8));
	CHECK(mmp::CutBondCounts(f, membership, file.frame().GetBonds()) == List({1, 1}));
	CHECK(mmp::UnlistedCutBonds(f, membership, file.frame().GetBonds()).empty());

	CHECK(SameCaps(mmp::HydrogenCaps(f, membership, {0}), {{1, 2}}));
	CHECK(SameCaps(mmp::HydrogenCaps(f, membership, {1}), {{2, 1}}));
	// The pair keeps the bond between its fragments.
	CHECK(mmp::HydrogenCaps(f, membership, {0, 1}).empty());
	CHECK(mmp::HydrogenCaps(f, membership, {}).empty());
	CHECK(mmp::HydrogenCaps(f, membership, {-1, 7}).empty());

	std::vector<int> elements;
	for (long atom : f.fragments[0].atoms) elements.push_back(file.frame().GetAtomType(atom));
	CHECK(mmp::HillFormula(elements) == "C2H2");
	CHECK(mmp::HillFormula({8, 1, 1}) == "H2O");
	CHECK(mmp::HillFormula({1, 17}) == "ClH");
	CHECK(mmp::HillFormula({17, 6, 1, 8}) == "CHClO");
}

void TestOverlapAndUnlisted() {
	// Atom 1 (and its hydrogen) is in both fragments.
	Loaded file(Write("overlap.json", Deck(R"(, "fragments": [[0, 1, 4, 5], [1, 2, 5, 6]])")));
	CHECK(file.result > 0);
	const Fragmentation & f = file.Fragments();
	const mmp::FragmentMembership membership = mmp::MembershipOf(f, 8);
	CHECK(membership[1] == List({0, 1}) && membership[3].empty());
	CHECK(mmp::IsCutBond(membership, 0, 1) && mmp::IsCutBond(membership, 1, 2));
	CHECK(mmp::IsCutBond(membership, 2, 3));
	// Atom 2 is cut from atom 3, which is in no fragment, and from its hydrogen
	// nothing is cut.
	CHECK(!mmp::IsCutBond(membership, 1, 5));
	CHECK(SameCaps(mmp::HydrogenCaps(f, membership, {0}), {{1, 2}}));
	CHECK(SameCaps(mmp::HydrogenCaps(f, membership, {1}), {{1, 0}, {2, 3}}));
	CHECK(SameCaps(mmp::HydrogenCaps(f, membership, {0, 1}), {{2, 3}}));
	CHECK(f.fragments[0].charge == 0 && f.fragments[0].multiplicity == 1);

	// A cut bond the deck does not list gets no cap.
	Loaded unlisted(Write("unlisted.json",
						  R"({"model": {}, "molecules": [{"symbols": ["C", "C"],
		"geometry": [0,0,0, 1.5,0,0], "fragments": [[0], [1]]}]})"));
	CHECK(unlisted.result > 0);
	const mmp::FragmentMembership two = mmp::MembershipOf(unlisted.Fragments(), 2);
	CHECK(mmp::UnlistedCutBonds(unlisted.Fragments(), two, unlisted.frame().GetBonds()) ==
		  (std::vector<AtomPair>{{0, 1}}));
	CHECK(mmp::HydrogenCaps(unlisted.Fragments(), two, {0}).empty());
}

void TestGoldenInputs(const fs::path & inputs) {
	Loaded gly10((inputs / "metalquicha/gly10.json").string());
	CHECK(gly10.result > 0);
	CHECK(gly10.Fragments().fragments.size() == 10);
	const mmp::FragmentMembership membership =
		mmp::MembershipOf(gly10.Fragments(), static_cast<std::size_t>(gly10.frame().GetNumAtoms()));
	long cut = 0;
	for (const Bond & bond : gly10.frame().GetBonds())
		cut += mmp::IsCutBond(membership, bond.Atom1, bond.Atom2, bond.Order);
	CHECK(cut == 9);

	Loaded gly3((inputs / "metalquicha/overlapping_gly3.json").string());
	CHECK(gly3.result > 0);
	CHECK(gly3.Fragments().fragments.size() == 3);

	Loaded water((inputs / "metalquicha/water.xyz").string());
	CHECK(water.result > 0 && !water.data.HasFragmentation());

	// An FMO deck with detached bonds lists no connectivity: the cuts come
	// from the bonds found, and nothing is capped.
	Loaded afo((inputs / "metalquicha/afo3_gly3.json").string());
	CHECK(afo.result > 0);
	const Fragmentation & f = afo.Fragments();
	CHECK(f.fragments.size() == 3 && !f.hydrogenCaps && f.listedBonds.empty());
	const mmp::FragmentMembership cuts =
		mmp::MembershipOf(f, static_cast<std::size_t>(afo.frame().GetNumAtoms()));
	int severed = 0;
	for (const Bond & bond : afo.frame().GetBonds())
		if (mmp::IsCutBond(cuts, bond.Atom1, bond.Atom2, bond.Order)) severed++;
	CHECK(severed == 2);
	CHECK(mmp::UnlistedCutBonds(f, cuts, afo.frame().GetBonds()).empty());
	CHECK(mmp::HydrogenCaps(f, cuts, {1}).empty());
}

/// Which decks have their cut bonds capped with hydrogen.
void TestCapKeywords() {
	const std::pair<const char *, bool> cases[] = {
		{"{}", true},
		{R"({"fragmentation": {"method": "MBE"}})", true},
		{R"({"fragmentation": {"method": "gmbe", "bond_breaking": "caps"}})", true},
		{R"({"fragmentation": {"bond_breaking": "none"}})", true},
		{R"({"fragmentation": {"bond_breaking": "afo"}})", false},
		{R"({"fragmentation": {"method": "mbe", "bond_breaking": "AFO"}})", false},
		{R"({"fragmentation": {"method": "fmo"}})", false},
		{R"({"fragmentation": {"method": "FMO", "bond_breaking": "none"}})", false},
		{R"({"fragmentation": {"method": "efmo"}})", false},
		{R"({"fragmentation": {"method": "ee-mbe"}})", false},
		{R"({"fragmentation": {"method": "EE_MBE"}})", false},
		{R"({"fragmentation": {"method": "eembe"}})", false},
		// Odd values do not make a deck unreadable.
		{R"({"fragmentation": {"method": 3, "bond_breaking": {}}})", true},
		{R"({"fragmentation": []})", true},
		{"5", true}};
	for (const auto & [keywords, caps] : cases) {
		// kPair ends inside the molecule, so the keywords close the deck here.
		Loaded file(Write("caps.json", std::string(R"({"model": {}, "keywords": )") + keywords +
										   R"(, "molecules": [{"symbols": ["C", "C"],
			"geometry": [0,0,0, 1.5,0,0], "fragments": [[0], [1]]}]})"));
		CHECK(file.result > 0);
		const Fragmentation & f = file.Fragments();
		CHECK(f.fragments.size() == 2 && f.hydrogenCaps == caps);
		// Nothing lists the bond: only a deck with caps has something to warn of.
		const mmp::FragmentMembership membership = mmp::MembershipOf(f, 2);
		CHECK(mmp::UnlistedCutBonds(f, membership, file.frame().GetBonds()).size() ==
			  (caps ? 1u : 0u));
	}
}

void TestRefused() {
	const std::pair<const char *, const char *> cases[] = {
		{R"(, "fragments": 3)", "fragments is not a list"},
		{R"(, "fragments": [[]])", "Fragment 1 is not a list"},
		{R"(, "fragments": [[0], 1])", "Fragment 2 is not a list"},
		{R"(, "fragments": [[0, 8]])", "Fragment 1 holds 8"},
		{R"(, "fragments": [[-1]])", "Fragment 1 holds -1"},
		{R"(, "fragments": [[0.5]])", "Fragment 1 holds 0.5"},
		{R"(, "fragments": [["a"]])", "Fragment 1 holds"},
	};
	for (const auto & [extra, message] : cases) {
		Loaded file(Write("bad.json", Deck(extra)));
		CHECK(file.Refused(message));
	}
}

/// Decks metalquicha runs although a list is empty, short, long or odd.
void TestLenient() {
	for (const char * extra : {R"(, "fragments": [])", R"(, "fragments": null)"}) {
		Loaded file(Write("none.json", Deck(extra)));
		CHECK(file.result > 0 && file.Fragments().Empty());
	}
	struct Case {
		const char * values;
		long charge0, charge1, multiplicity0, multiplicity1;
	};
	const Case cases[] = {
		{R"("fragment_charges": [2], "fragment_multiplicities": [3])", 2, 0, 3, 1},
		{R"("fragment_charges": [1, -1, 5], "fragment_multiplicities": [2, 2, 7])", 1, -1, 2, 2},
		{R"("fragment_charges": ["x", -1], "fragment_multiplicities": [2.5, 3])", 0, -1, 1, 3},
		{R"("fragment_charges": 1, "fragment_multiplicities": null)", 0, 0, 1, 1},
		{R"("fragment_charges": [], "fragment_multiplicities": {})", 0, 0, 1, 1}};
	for (const Case & c : cases) {
		Loaded file(
			Write("values.json", Deck(std::string(R"(, "fragments": [[0], [1]], )") + c.values)));
		CHECK(file.result > 0);
		const Fragmentation & f = file.Fragments();
		CHECK(f.fragments.size() == 2);
		if (f.fragments.size() != 2) continue;
		CHECK(f.fragments[0].charge == c.charge0 && f.fragments[1].charge == c.charge1);
		CHECK(f.fragments[0].multiplicity == c.multiplicity0 &&
			  f.fragments[1].multiplicity == c.multiplicity1);
	}
}

/// The output and the optimization record get the fragments of their deck.
void TestOutputs() {
	Write("run.json", R"({"driver": "Optimize", "model": {"method": "xtb-gfn1"}, "molecules": [{
		"symbols": ["C", "C"], "geometry": [0,0,0, 1.5,0,0], "connectivity": [[0,1,1]],
		"fragments": [[0], [1]]}]})");
	const std::string record = R"({"optimization": {"final_energy": -1.0,
		"trajectory": [{"coordinates": [0,0,0, 1.4,0,0], "energy": -0.9}],
		"final_geometry": {"symbols": ["C", "C"], "coordinates": [0,0,0, 1.45,0,0]}}})";
	const std::string recordPath = Write("output_run_optimization.json", record);

	Loaded output(Write("output_run.json", R"({"run": {"total_energy": -1.0}})"));
	CHECK(output.result > 0 && output.Fragments().fragments.size() == 2);

	Loaded trajectory(recordPath);
	CHECK(trajectory.result > 0 && trajectory.data.GetNumFrames() == 2);
	for (long i = 0; i < trajectory.data.GetNumFrames(); i++)
		CHECK(trajectory.data.GetFrame(i)->GetFrameFragmentation().fragments.size() == 2);

	// A deck of other elements, or a damaged one, is not used.
	Write("run.json", "{ damaged");
	Loaded without(recordPath);
	CHECK(without.result > 0 && without.Fragments().Empty());
	Write("run.json", R"({"model": {}, "molecules": [{"symbols": ["C", "O"],
		"geometry": [0,0,0, 1.5,0,0], "fragments": [[0], [1]]}]})");
	Loaded other(recordPath);
	CHECK(other.result > 0 && other.Fragments().Empty());
}

void TestEdits() {
	const std::string deck = Write("edits.json", Deck(kPair));
	{ // Deleting shifts the indices and drops the bonds of the atom.
		Loaded file(deck);
		file.data.DeleteAtom(1);
		const Fragmentation & f = file.Fragments();
		CHECK(f.fragments[0].atoms == List({0, 3, 4}));
		CHECK(f.fragments[1].atoms == List({1, 2, 5, 6}));
		CHECK(f.listedBonds == (std::vector<AtomPair>{{1, 2}}));
		CHECK(f.FitsAtoms(7));
	}
	{ // A fragment whose atoms are all gone is gone.
		Loaded file(deck);
		for (long atom : {5L, 4L, 1L, 0L}) file.data.DeleteAtom(atom);
		CHECK(file.Fragments().fragments.size() == 1);
		CHECK(file.Fragments().listedBonds == (std::vector<AtomPair>{{0, 1}}));
		CHECK(file.Fragments().FitsAtoms(4));
	}
	{ // An added atom is in no fragment, appended or inserted.
		Loaded file(deck);
		file.data.NewAtom(8, CPoint3D(9.0f, 0.0f, 0.0f));
		CHECK(mmp::MembershipOf(file.Fragments(), 9)[8].empty());
		file.data.NewAtom(8, CPoint3D(8.0f, 0.0f, 0.0f), true, 1);
		const mmp::FragmentMembership membership = mmp::MembershipOf(file.Fragments(), 10);
		CHECK(membership[1].empty());
		CHECK(file.Fragments().fragments[0].atoms == List({0, 2, 5, 6}));
		CHECK(file.Fragments().listedBonds == (std::vector<AtomPair>{{0, 2}, {2, 3}, {3, 4}}));
	}
	{ // Reordering moves the indices with their atoms.
		Loaded file(deck);
		file.data.ReorderAtomList(0, 3);
		CHECK(file.Fragments().fragments[0].atoms == List({0, 3, 4, 5}));
		CHECK(file.Fragments().fragments[1].atoms == List({1, 2, 6, 7}));
		CHECK(file.Fragments().listedBonds == (std::vector<AtomPair>{{0, 1}, {0, 3}, {1, 2}}));
		file.data.ReorderAtomList(3, 0);
		CHECK(file.Fragments().fragments[0].atoms == List({0, 1, 4, 5}));
		CHECK(file.Fragments().listedBonds == (std::vector<AtomPair>{{0, 1}, {1, 2}, {2, 3}}));
	}
	{ // Undo puts back what the snapshot held.
		Loaded file(deck);
		Frame & frame = file.frame();
		const std::vector<mpAtom> atoms = frame.GetAtoms();
		const std::vector<Bond> bonds = frame.GetBonds();
		const Fragmentation before = frame.GetFrameFragmentation();
		file.data.DeleteAtom(0);
		frame.RestoreAtomsAndBonds(atoms, bonds, frame.GetSpecialAtomOffsets(), before);
		CHECK(file.Fragments().fragments[0].atoms == List({0, 1, 4, 5}));
		CHECK(file.Fragments().listedBonds.size() == 3);
	}
	{ // A frame refuses fragments that do not fit it.
		Loaded file(deck);
		Fragmentation wrong;
		wrong.fragments.push_back({{8}, 0, 1});
		CHECK(!file.frame().SetFragmentation(wrong));
		wrong.fragments[0].atoms = {1, 1};
		CHECK(!file.frame().SetFragmentation(wrong));
		wrong.fragments[0].atoms = {};
		CHECK(!file.frame().SetFragmentation(wrong));
		CHECK(file.Fragments().fragments.size() == 2);
	}
}

/// The frames of a linear least motion path have the atoms of the first, and
/// its fragments.
void TestInterpolation() {
	for (bool internal : {false, true}) {
		Loaded file(Write("path.json", Deck(kPair)));
		Frame * first = file.data.GetCurrentFramePtr();
		Frame * second = file.data.AddFrame(8, 0);
		for (long i = 0; i < 8; i++) {
			const CPoint3D moved = first->GetAtom(i).Position + CPoint3D(0.0f, 0.0f, 0.3f);
			second->AddAtom(first->GetAtom(i), -1, &moved);
		}
		file.data.SetCurrentFrame(1);
		if (internal) {
			file.data.InitializeInternals();
			file.data.GetInternalCoordinates()->CreateMOPacInternals(3 * 8);
			file.data.GetInternalCoordinates()->GetMOPacStyle()->GuessInit(&file.data);
			file.data.CreateInternalLLM(2, gPreferences);
		} else {
			file.data.CreateLLM(2, gPreferences);
		}
		CHECK(file.data.GetNumFrames() == 4);
		for (long frame = 2; frame <= 3; frame++) {
			file.data.SetCurrentFrame(frame);
			CHECK(file.Fragments().fragments.size() == 2);
		}
	}
}

bool SameColor(const SceneColor & a, const SceneColor & b) {
	return a.r == b.r && a.g == b.g && a.b == b.b && a.a == b.a;
}

void TestColors(const fs::path & inputs) {
	// A chain goes through the palette, and neighbours never share a colour
	// even when there are only two.
	Loaded gly10((inputs / "metalquicha/gly10.json").string());
	const std::size_t atoms = static_cast<std::size_t>(gly10.frame().GetNumAtoms());
	const mmp::FragmentMembership membership = mmp::MembershipOf(gly10.Fragments(), atoms);
	const auto ten =
		mmp::FragmentColorIndices(gly10.Fragments(), membership, gly10.frame().GetBonds(), 10);
	const auto two =
		mmp::FragmentColorIndices(gly10.Fragments(), membership, gly10.frame().GetBonds(), 2);
	for (std::size_t i = 0; i < ten.size(); i++) CHECK(ten[i] == i);
	for (std::size_t i = 1; i < two.size(); i++) CHECK(two[i] != two[i - 1]);

	// The whole fragment takes its colour, whatever the element; an atom in no
	// fragment keeps its element colour.
	Loaded file(Write("colors.json", Deck(R"(, "fragments": [[0, 4, 1, 5], [1, 2, 5, 6]])")));
	const Scene plain = SceneBuilder::BuildForDisplay(file.data, *gPreferences);
	SceneDisplayState state;
	state.colorByFragment = true;
	const std::vector<SceneColor> colors = SceneBuilder::FragmentColors(file.data);
	const Scene all = SceneBuilder::BuildForDisplay(file.data, *gPreferences, state);
	CHECK(colors.size() == 2 && all.atoms.size() == 8);
	CHECK(SameColor(all.atoms[0].color, colors[0]) && SameColor(all.atoms[4].color, colors[0]));
	CHECK(SameColor(all.atoms[2].color, colors[1]) && SameColor(all.atoms[6].color, colors[1]));
	CHECK(SameColor(all.atoms[1].color, all.atoms[5].color));
	CHECK(!SameColor(all.atoms[1].color, colors[0]) && !SameColor(all.atoms[1].color, colors[1]));
	CHECK(SameColor(all.atoms[3].color, plain.atoms[3].color));
	CHECK(all.fragmentCaps.empty());

	// Picked: shared atoms take the picked colour, the rest is grey, and the
	// bonds inside the picked union are whole.
	state.pickedFragments = {1};
	const Scene one = SceneBuilder::BuildForDisplay(file.data, *gPreferences, state);
	CHECK(SameColor(one.atoms[1].color, colors[1]) && SameColor(one.atoms[2].color, colors[1]));
	CHECK(SameColor(one.atoms[0].color, one.atoms[3].color));
	CHECK(one.fragmentCaps.size() == 2);
	for (const SceneBond & bond : one.bonds) {
		const bool cut = (bond.atom1 == 0 || bond.atom2 == 0 || bond.atom1 == 3 || bond.atom2 == 3);
		if (bond.atom1 < 4 && bond.atom2 < 4) CHECK(bond.cut == cut);
	}
	state.pickedFragments = {0, 1};
	const Scene both = SceneBuilder::BuildForDisplay(file.data, *gPreferences, state);
	CHECK(both.fragmentCaps.size() == 1); // only the bond to the uncovered atom 3
}

/// With "color bond halves" off the renderers draw a bond in one colour, so a
/// bond between two colours has to say so.
void TestTwoColorBonds() {
	Loaded file(Write("halves.json", Deck(R"(, "fragments": [[0, 4, 1, 5], [2, 6, 3, 7]])")));
	WinPrefs prefs = *gPreferences;
	for (bool halves : {false, true}) {
		prefs.ColorBondHalves(halves);
		SceneDisplayState state;
		const Scene plain = SceneBuilder::BuildForDisplay(file.data, prefs, state);
		for (const SceneBond & bond : plain.bonds) CHECK(!bond.twoColors);
		state.colorByFragment = true;
		state.pickedFragments = {0, 1};
		const Scene both = SceneBuilder::BuildForDisplay(file.data, prefs, state);
		const auto first = [](long atom) { return atom % 4 < 2; }; // fragment 0
		int joined = 0;
		for (const SceneBond & bond : both.bonds) {
			const bool joins = first(bond.atom1) != first(bond.atom2);
			CHECK(bond.twoColors == joins);
			CHECK(!bond.cut);
			if (joins) joined++;
		}
		CHECK(joined == 1);
	}
}

/// The gap of a cut bond is not the bond: a click there picks nothing.
void TestPicking() {
	Loaded file(Write("pick.json", R"({"model": {}, "molecules": [{"symbols": ["C", "C"],
		"geometry": [-0.75,0,0, 0.75,0,0], "connectivity": [[0,1,1]],
		"fragments": [[0], [1]]}]})"));
	Camera camera;
	camera.SetViewSize(4.0f / 3.0f, 5.0f, 25.0f);
	Matrix4D identity;
	InitRotationMatrix(identity);
	camera.SetView(identity, CPoint3D(0.0f, 0.0f, 0.0f), 5.0f);
	const Viewport viewport{0, 0, 800, 600};
	SceneDisplayState state;
	const Scene whole = SceneBuilder::BuildForDisplay(file.data, *gPreferences, state);
	state.colorByFragment = true;
	const Scene cut = SceneBuilder::BuildForDisplay(file.data, *gPreferences, state);
	CHECK(cut.bonds.size() == 1 && cut.bonds[0].cut);
	CHECK(ScenePicker::Pick(whole, camera, viewport, 400.0f, 300.0f).id == whole.bonds[0].PickId());
	CHECK(!ScenePicker::Pick(cut, camera, viewport, 400.0f, 300.0f).IsHit());
	// Left of the gap is the first stub.
	bool stub = false;
	for (float x = 400.0f; x > 300.0f && !stub; x -= 1.0f)
		stub = ScenePicker::Pick(cut, camera, viewport, x, 300.0f).id == cut.bonds[0].PickId();
	CHECK(stub);
}

/// A water trimer with the given $FMO group.
std::string FmoDeck(const std::string & fmo) {
	return " $CONTRL SCFTYP=RHF RUNTYP=ENERGY $END\n $BASIS GBASIS=MINI $END\n" + fmo +
		   " $DATA\nWaters\nC1\nO 8\nH 1\n $END\n $FMOXYZ\n"
		   "O 8.0 0.0 0.0 0.0\nH 1.0 0.0 0.76 -0.59\nH 1.0 0.0 -0.76 -0.59\n"
		   "O 8.0 3.0 0.0 0.0\nH 1.0 3.0 0.76 -0.59\nH 1.0 3.0 -0.76 -0.59\n"
		   "O 8.0 6.0 0.0 0.0\nH 1.0 6.0 0.76 -0.59\nH 1.0 6.0 -0.76 -0.59\n $END\n";
}

std::vector<long> IdsOf(const std::string & indat) {
	Loaded file(Write("fmo.inp", FmoDeck(" $FMO NFRAG=3 " + indat + "\n $END\n")));
	CHECK(file.result > 0);
	return file.data.GetFMOFragmentIds();
}

/// GAMESS takes INDAT as one id per atom, or (after a 0) as the atoms of each
/// fragment, ranges written as -last, each fragment ended by 0.
void TestIndat() {
	const std::vector<long> byThree = {1, 1, 1, 2, 2, 2, 3, 3, 3};
	for (const char * indat :
		 {"INDAT(1)=1,1,1,2,2,2,3,3,3", "INDAT(1)= 1, 1, 1, 2, 2, 2, 3, 3, 3",
		  "INDAT(1)=1 1 1 2 2 2 3 3 3", "INDAT(1)=1,1 1 , 2,2,\n   2\n  ,3 3,3,",
		  "INDAT(1)=0, 1,-3,0, 4,5,6,0, 7,-9,0", "INDAT(1)= 0,\n 1 -3 0\n 4,-6,0\n 7 8 9 0",
		  "INDAT(1)=0,1,2,3,0,4,-6,0,7,-9,0"})
		CHECK(IdsOf(indat) == byThree);
	CHECK(IdsOf("INDAT(1)=0, 1,4,-6,0, 2,3,0, 7,-9,0") == List({1, 2, 2, 1, 1, 1, 3, 3, 3}));

	// Damaged arrays: the file still opens, and what cannot be read is left out.
	CHECK(IdsOf("INDAT(1)=1,1,x,2") == List({1, 1, 0, 0, 0, 0, 0, 0, 0}));
	CHECK(IdsOf("INDAT(1)=1,1,1,2,2,2,3,3,9") == List({1, 1, 1, 2, 2, 2, 3, 3, 0}));
	CHECK(IdsOf("INDAT(1)=0, 1,-3,0, 4,-6") == List({1, 1, 1, 2, 2, 2, 0, 0, 0}));
	CHECK(IdsOf("INDAT(1)=0, -3,0") == List({0, 0, 0, 0, 0, 0, 0, 0, 0}));
	CHECK(IdsOf("INDAT(1)=0, 1,99,0, 4,-2,0, 7,-99,0") == List({1, 0, 0, 2, 0, 0, 3, 0, 0}));
	CHECK(IdsOf("INDAT(1)=") == List({0, 0, 0, 0, 0, 0, 0, 0, 0}));
}

/// What the deck writer writes reads back, in both forms of INDAT.
void TestIndatRoundTrip() {
	const std::vector<long> ids = {1, 1, 1, 1, 2, 2, 1, 3, 3};
	for (bool grouped : {false, true}) {
		Loaded source(Write("source.inp", FmoDeck(" $FMO NFRAG=3 INDAT(1)=1,1,1,2,2,2,3,3,3\n"
												  " $END\n")));
		source.data.SetFMOFragmentIds(ids);
		source.data.GetInputData()->FMO.UseFragmentINDAT(grouped);
		const std::string path = (scratch / "written.inp").string();
		CHECK(source.data.GetInputData()->WriteInputFile(path, &source.data, gPreferences) == 1);
		Loaded written(path);
		CHECK(written.result > 0);
		CHECK(written.data.GetFMOFragmentIds() == ids);
		CHECK(written.data.GetInputData()->FMO.UseFragmentINDAT() == grouped);
		CHECK(written.data.GetFragmentation().fragments.size() == 3);
	}
}

void TestFmoIds() {
	const Fragmentation f = mmp::FragmentationFromIds({2, 2, 5, 0, 5});
	CHECK(f.fragments.size() == 2 && !f.hydrogenCaps);
	CHECK(f.fragments[0].atoms == List({0, 1}) && f.fragments[1].atoms == List({2, 4}));
	CHECK(mmp::HydrogenCaps(f, mmp::MembershipOf(f, 5), {0}).empty());

	// The molecule gives the FMO ids once an FMO calculation is set up, and they
	// follow a reordering of the atoms.
	Loaded file(Write("fmo.json", Deck("")));
	CHECK(!file.data.HasFragmentation() && file.data.GetFragmentation().Empty());
	file.data.SetFMOFragmentIds({1, 1, 2, 2, 1, 1, 2, 2});
	CHECK(!file.data.HasFragmentation());
	file.data.GetInputData()->FMO.FMOActive(true);
	CHECK(file.data.HasFragmentation() && file.data.GetFragmentation().fragments.size() == 2);
	file.data.ReorderAtomList(0, 3);
	CHECK(file.data.GetFragmentation().fragments[0].atoms == List({0, 3, 4, 5}));
}

std::string WriteCML(MoleculeData & data) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(std::tmpfile(), std::fclose);
	if (!file) return std::string();
	{
		BufferFile buffer(file.get(), true);
		data.WriteCMLFile(&buffer, gPreferences, NULL, true, true);
	}
	std::fflush(file.get());
	const long size = std::ftell(file.get());
	if (size <= 0) return std::string();
	std::rewind(file.get());
	std::string text(static_cast<size_t>(size), '\0');
	if (std::fread(&text[0], 1, text.size(), file.get()) != text.size()) return std::string();
	return text;
}

bool Same(const Fragmentation & a, const Fragmentation & b) {
	if (a.hydrogenCaps != b.hydrogenCaps || a.listedBonds != b.listedBonds ||
		a.fragments.size() != b.fragments.size())
		return false;
	for (std::size_t i = 0; i < a.fragments.size(); i++)
		if (a.fragments[i].atoms != b.fragments[i].atoms ||
			a.fragments[i].charge != b.fragments[i].charge ||
			a.fragments[i].multiplicity != b.fragments[i].multiplicity)
			return false;
	return true;
}

/// The fragments of the first frame after text is read as CML.
Fragmentation ReadBack(std::string text) {
	MoleculeData copy(NULL);
	BufferFile buffer(text.data(), static_cast<long>(text.size()));
	Progress progress;
	CHECK(copy.OpenCMLFile(&buffer, gPreferences, NULL, &progress, false) > 0);
	copy.SetCurrentFrame(1);
	return copy.GetCurrentFramePtr()->GetFrameFragmentation();
}

std::string Replaced(std::string text, const std::string & what, const std::string & with) {
	const std::size_t at = text.find(what);
	CHECK(at != std::string::npos);
	if (at != std::string::npos) text.replace(at, what.size(), with);
	return text;
}

void TestCML() {
	Loaded file(Write("cml.json", Deck(kPair)));
	// A second frame without fragments: nothing may leak into it.
	file.data.AddFrame(1, 0)->AddAtom(2, CPoint3D(0.0f, 0.0f, 0.0f));
	file.data.SetCurrentFrame(1);
	const Fragmentation original = file.Fragments();
	const std::string text = WriteCML(file.data);
	CHECK(Same(ReadBack(text), original));

	MoleculeData copy(NULL);
	std::string buffered = text;
	BufferFile buffer(buffered.data(), static_cast<long>(buffered.size()));
	Progress progress;
	CHECK(copy.OpenCMLFile(&buffer, gPreferences, NULL, &progress, false) > 0);
	CHECK(copy.GetNumFrames() == 2);
	copy.SetCurrentFrame(2);
	CHECK(copy.GetCurrentFramePtr()->GetFrameFragmentation().Empty());
	copy.SetCurrentFrame(1);
	// Saved again, the fragments are written as they were.
	const auto block = [](const std::string & cml) {
		const std::size_t from = cml.find("<Fragments"), to = cml.find("</Fragments>");
		return from == std::string::npos || to == std::string::npos ? std::string()
																	: cml.substr(from, to - from);
	};
	CHECK(!block(text).empty() && block(WriteCML(copy)) == block(text));

	// Damaged data is dropped, the molecule is read.
	CHECK(ReadBack(Replaced(text, "0 1 4 5<", "0 1 4 x<")).Empty());
	CHECK(ReadBack(Replaced(text, "0 1 4 5<", "0 1 4 80<")).Empty());
	CHECK(ReadBack(Replaced(text, "0 1 4 5<", "4 1 0 5<")).Empty());
	CHECK(ReadBack(Replaced(text, "0 1 1 2 2 3<", "0 1 1<")).Empty());

	Loaded plain(Write("plain.json", Deck("")));
	CHECK(WriteCML(plain.data).find("<Fragments") == std::string::npos);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <golden inputs>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	scratch = fs::temp_directory_path() / ("mmp_fragments_" + std::to_string(MMP_GETPID()));
	fs::create_directories(scratch);
	TestDeck();
	TestOverlapAndUnlisted();
	TestGoldenInputs(argv[2]);
	TestCapKeywords();
	TestRefused();
	TestLenient();
	TestOutputs();
	TestEdits();
	TestInterpolation();
	TestTwoColorBonds();
	TestFmoIds();
	TestIndat();
	TestIndatRoundTrip();
	TestCML();
	TestColors(argv[2]);
	TestPicking();
	std::error_code ec;
	fs::remove_all(scratch, ec);
	if (failures) std::printf("%d check(s) failed\n", failures);
	return failures ? 1 : 0;
}
