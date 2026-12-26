/*
 * The fragmenter applied to a frame (FrameFragmenter.h): which frames it takes,
 * that the fragments are those of the same structure in a file and are stored
 * in the frame, the notes for the user, and the text of stated charges.
 *
 * Usage: core_frame_fragmenter_test <MacMolPlt.Prefs.xml> <tests/golden/inputs>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "FrameFragmenter.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

using namespace mmp;

namespace {

int failures = 0;
std::string inputs;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

struct Document {
	MoleculeData data{NULL};
	Progress progress;

	explicit Document(const std::string & name) {
		FileReader reader{&data, gPreferences, &progress};
		CHECK(reader.ReadFile(inputs + "/fragmenter/" + name) > 0);
	}
	Frame & Current() { return *data.GetCurrentFramePtr(); }
};

bool Noted(const FragmenterResult & result, const std::string & words) {
	const std::vector<std::string> notes = FragmenterNotes(result);
	return std::any_of(notes.begin(), notes.end(), [&words](const std::string & note) {
		return note.find(words) != std::string::npos;
	});
}

FragmenterOptions AtMost(long atoms) {
	FragmenterOptions options;
	options.maxAtoms = atoms;
	return options;
}

void TestWhichFrames() {
	Frame frame(nullptr);
	CHECK(!CanFragment(frame));
	frame.AddAtom(8, CPoint3D(0.0f, 0.0f, 0.0f));
	CHECK(CanFragment(frame));
	frame.GetAtom(0).IsEffectiveFragment(true);
	CHECK(!CanFragment(frame));
	frame.GetAtom(0).IsEffectiveFragment(false);
	frame.GetAtom(0).IsSIMOMMAtom(true);
	CHECK(!CanFragment(frame));
}

void TestMolecules() {
	Document document("water10.xyz");
	FragmenterResult result = FragmentFrame(document.Current(), {});
	CHECK(result.fragmentation.fragments.size() == 10);
	CHECK(result.fragmentation.hydrogenCaps);
	CHECK(FragmenterNotes(result).empty());
	CHECK(!document.data.HasFragmentation());
	CHECK(document.Current().SetFragmentation(result.fragmentation));
	CHECK(document.data.HasFragmentation());

	// Nothing is cut, so the fragments also suit an expansion with caps.
	FragmenterOptions frozen;
	frozen.frozenOrbitals = true;
	CHECK(FragmentFrame(document.Current(), frozen).fragmentation.hydrogenCaps);
}

void TestCuts() {
	Document document("gly3.xyz");
	// The cuts of tests/golden/fragmenter_expected/gly3-backbone-cuts.ref.
	const FragmenterResult capped = FragmentFrame(document.Current(), AtMost(15));
	CHECK(capped.fragmentation.fragments.size() == 2);
	CHECK(capped.fragmentation.listedBonds == (std::vector<AtomPair>{{9, 10}}));
	CHECK(capped.fragmentation.hydrogenCaps);
	CHECK(
		capped.fragmentation.FitsAtoms(static_cast<std::size_t>(document.Current().GetNumAtoms())));
	CHECK(Noted(capped, "Bonds cut: 1 "));

	FragmenterOptions options = AtMost(15);
	options.frozenOrbitals = true;
	const FragmenterResult frozen = FragmentFrame(document.Current(), options);
	CHECK(!frozen.fragmentation.listedBonds.empty());
	CHECK(!frozen.fragmentation.hydrogenCaps);
}

void TestNotes() {
	Document glycine("gly3.xyz");
	CHECK(Noted(FragmentFrame(glycine.Current(), AtMost(2)), "larger than the bound of 2 atoms"));

	Document apart("water_apart.xyz");
	FragmenterOptions one;
	one.fragmentCount = 1;
	CHECK(Noted(FragmentFrame(apart.Current(), one), "1 fragment asked for"));

	Document iron("iron_water.xyz");
	bool refused = false;
	try {
		FragmentFrame(iron.Current(), {});
	} catch (const FragmenterError & error) {
		refused = error.Refusal() == FragmenterRefusal::ChargeNotGiven;
	}
	CHECK(refused);
	FragmenterOptions charged;
	charged.totalCharge = 2;
	const FragmenterResult result = FragmentFrame(iron.Current(), charged);
	CHECK(Noted(result, "cannot be told from the geometry. It was given 2"));
	CHECK(Noted(result, "taken as singlets"));
}

void TestStatedValues() {
	const auto none = ParseStatedValues("  ");
	CHECK(none && none->empty());
	const auto two = ParseStatedValues("12:2, 40 : -1");
	CHECK(two && two->size() == 2);
	if (two && two->size() == 2) {
		CHECK((*two)[0].atom == 11 && (*two)[0].value == 2);
		CHECK((*two)[1].atom == 39 && (*two)[1].value == -1);
	}
	const auto plus = ParseStatedValues("1:+3");
	CHECK(plus && plus->size() == 1 && plus->front().value == 3);
	for (const char * wrong : {"12", "12:", ":2", "0:1", "-1:1", "1:2,", ",", "a:1", "1:2 3:4",
							   "1:1.5", "1:+-2", "1:99999999999999999999999"})
		CHECK(!ParseStatedValues(wrong));
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: %s <preferences> <tests/golden/inputs>\n", argv[0]);
		return 2;
	}
	inputs = argv[2];
	TestWhichFrames();
	TestMolecules();
	TestCuts();
	TestNotes();
	TestStatedValues();
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
