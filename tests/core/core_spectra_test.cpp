/*
 * The excited states and NMR data of a frame: what changes of the atom list do
 * to them, and that CML keeps them.
 *
 * Usage: core_spectra_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "BFiles.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"

#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

mmp::SpectrumData Sample() {
	mmp::SpectrumData data;
	data.states = {{1, 3.2034430884903701, 0.0, "triplet"},
				   {3, 9.7, 0.12345678901234567, "singlet"},
				   {4, 10.5, 1.0e-12, ""}};
	data.shieldings = {{189.65603367194527, -22.71142488392897}, {-3.5, 0.0}, {31.25, 7.0}};
	data.isotopes = {"13C", "", "1H"};
	data.couplings = {0.0,  1.5, 125.123456789012345, 1.5, 0.0, -2.0, 125.123456789012345,
					  -2.0, 0.0};
	return data;
}

bool Same(const mmp::SpectrumData & a, const mmp::SpectrumData & b) {
	if (a.states.size() != b.states.size() || a.shieldings.size() != b.shieldings.size())
		return false;
	for (std::size_t i = 0; i < a.states.size(); i++)
		if (a.states[i].number != b.states[i].number || a.states[i].spin != b.states[i].spin ||
			a.states[i].energyEv != b.states[i].energyEv ||
			a.states[i].oscillatorStrength != b.states[i].oscillatorStrength)
			return false;
	for (std::size_t i = 0; i < a.shieldings.size(); i++)
		if (a.shieldings[i].isotropic != b.shieldings[i].isotropic ||
			a.shieldings[i].anisotropy != b.shieldings[i].anisotropy)
			return false;
	return a.couplings == b.couplings && a.isotopes == b.isotopes;
}

/// Three atoms in one frame, holding Sample().
void Fill(MoleculeData & data) {
	CHECK(data.SetupFrameMemory(3, 0));
	Frame * frame = data.GetCurrentFramePtr();
	frame->AddAtom(8, CPoint3D(0.0f, 0.0f, 0.1f));
	frame->AddAtom(1, CPoint3D(0.0f, 0.8f, -0.4f));
	frame->AddAtom(1, CPoint3D(0.0f, -0.8f, -0.4f));
	CHECK(frame->AddBond(1, 0));
	CHECK(frame->AddBond(2, 0));
	CHECK(frame->SetSpectrumData(Sample()));
}

void TestSizes() {
	MoleculeData data(NULL);
	Fill(data);
	Frame * frame = data.GetCurrentFramePtr();
	mmp::SpectrumData wrong = Sample();
	wrong.shieldings.pop_back();
	CHECK(!frame->SetSpectrumData(wrong));
	wrong = Sample();
	wrong.couplings.resize(6);
	CHECK(!frame->SetSpectrumData(wrong));
	wrong = Sample();
	wrong.isotopes.push_back("2H");
	CHECK(!frame->SetSpectrumData(wrong));
	CHECK(Same(frame->GetSpectrumData(), Sample()));
}

template <class Change> bool Discards(Change change) {
	MoleculeData data(NULL);
	Fill(data);
	change(data, *data.GetCurrentFramePtr());
	return data.GetCurrentFramePtr()->GetSpectrumData().Empty();
}

void TestAtomChanges() {
	CHECK(Discards([](MoleculeData &, Frame & f) { f.AddAtom(1, CPoint3D(1.0f, 1.0f, 1.0f)); }));
	CHECK(Discards([](MoleculeData &, Frame & f) { f.AddAtom(1, CPoint3D(1.0f, 1.0f, 1.0f), 1); }));
	CHECK(Discards([](MoleculeData &, Frame & f) { f.DeleteAtom(2); }));
	CHECK(Discards([](MoleculeData & d, Frame &) { d.DeleteAtom(0, true); }));
	CHECK(Discards([](MoleculeData & d, Frame &) { d.ReorderAtomList(0, 2); }));
	CHECK(Discards([](MoleculeData &, Frame & f) { f.SetAtomType(1, 9); }));
	CHECK(Discards([](MoleculeData &, Frame & f) {
		std::vector<mpAtom> atoms = f.GetAtoms();
		atoms.pop_back();
		f.RestoreAtomsAndBonds(atoms, f.GetBonds(), f.GetSpecialAtomOffsets());
	}));

	// What leaves the atom list alone keeps the data.
	CHECK(!Discards([](MoleculeData &, Frame & f) { f.SetAtomType(1, 1); }));
	CHECK(!Discards(
		[](MoleculeData &, Frame & f) { f.SetAtomPosition(1, CPoint3D(2.0f, 0.0f, 0.0f)); }));
	CHECK(!Discards([](MoleculeData &, Frame & f) { f.DeleteAtom(7); }));
	CHECK(!Discards([](MoleculeData & d, Frame &) { d.ReorderAtomList(1, 1); }));
	CHECK(!Discards([](MoleculeData &, Frame & f) {
		const std::vector<mpAtom> atoms = f.GetAtoms();
		f.RestoreAtomsAndBonds(atoms, f.GetBonds(), f.GetSpecialAtomOffsets());
	}));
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

bool ReadCML(std::string text, MoleculeData & data) {
	BufferFile buffer(text.data(), static_cast<long>(text.size()));
	Progress progress;
	return data.OpenCMLFile(&buffer, gPreferences, NULL, &progress, false) > 0;
}

/// The spectrum data of the first frame after text is read.
mmp::SpectrumData ReadBack(const std::string & text) {
	MoleculeData copy(NULL);
	CHECK(ReadCML(text, copy));
	copy.SetCurrentFrame(1);
	return copy.GetCurrentFramePtr()->GetSpectrumData();
}

std::string Without(std::string text, const std::string & what) {
	const std::size_t at = text.find(what);
	CHECK(at != std::string::npos);
	if (at != std::string::npos) text.erase(at, what.size());
	return text;
}

void TestCML() {
	MoleculeData data(NULL);
	Fill(data);
	// A second frame without any: nothing may leak into it.
	data.AddFrame(1, 0)->AddAtom(2, CPoint3D(0.0f, 0.0f, 0.0f));
	data.SetCurrentFrame(1);
	const std::string text = WriteCML(data);
	CHECK(text.find("<Spectra>") != std::string::npos);

	MoleculeData copy(NULL);
	CHECK(ReadCML(text, copy));
	CHECK(copy.GetNumFrames() == 2);
	copy.SetCurrentFrame(1);
	CHECK(Same(copy.GetCurrentFramePtr()->GetSpectrumData(), Sample()));
	copy.SetCurrentFrame(2);
	CHECK(copy.GetCurrentFramePtr()->GetSpectrumData().Empty());
	copy.SetCurrentFrame(1);
	CHECK(WriteCML(copy) == text);

	// Damaged data is dropped, the molecule is read.
	CHECK(ReadBack(Without(text, "<isotope>13C</isotope>")).Empty());
	std::string garbled = text;
	garbled.replace(garbled.find("-3.5 0"), 4, "abcd");
	CHECK(ReadBack(garbled).Empty());

	// A frame without the data writes no element.
	MoleculeData plain(NULL);
	CHECK(plain.SetupFrameMemory(1, 0));
	plain.GetCurrentFramePtr()->AddAtom(2, CPoint3D(0.0f, 0.0f, 0.0f));
	CHECK(WriteCML(plain).find("Spectra") == std::string::npos);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2 || !InitCorePreferences(argv[1])) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	TestSizes();
	TestAtomChanges();
	TestCML();
	if (failures) std::printf("%d failed\n", failures);
	return failures ? 1 : 0;
}
