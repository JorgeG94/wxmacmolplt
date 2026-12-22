/*
 * The excited states and NMR data of a frame: what changes of the atom list do
 * to them, that CML keeps them, and what Spectrum.h makes of them, with numbers
 * worked out by hand.
 *
 * Usage: core_spectra_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "BFiles.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Spectrum.h"

#include <cmath>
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

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

void TestUnits() {
	CHECK(Near(mmp::ElectronVoltsToNanometres(1.0), 1239.841984, 1e-9));
	CHECK(Near(mmp::ElectronVoltsToNanometres(4.0), 309.960496, 1e-9));
	CHECK(Near(mmp::NanometresToElectronVolts(309.960496), 4.0, 1e-9));
	CHECK(mmp::ElectronVoltsToNanometres(0.0) == 0.0);
	CHECK(mmp::ElectronVoltsToNanometres(-2.0) == 0.0);
	CHECK(mmp::NanometresToElectronVolts(0.0) == 0.0);
}

void TestAbsorptivity() {
	// FWHM 0.4 eV = 3226.2175748 cm^-1; sigma = FWHM / (2 sqrt(ln 2))
	// = 3226.2175748 / 1.6651092223 = 1937.541 cm^-1, so f = 1 peaks at
	// 1.3062974e8 / 1937.541 = 67420.4 L/(mol cm).
	CHECK(Near(mmp::PeakAbsorptivity(1.0, 0.4), 67420.4, 0.1));
	const std::vector<mmp::ElectronicState> one = {{1, 5.0, 0.25, "singlet"}};
	const double peak = 0.25 * 67420.4;
	CHECK(Near(mmp::MolarAbsorptivity(one, 5.0, 0.4), peak, 0.1));
	// Half the maximum half a width away.
	CHECK(Near(mmp::MolarAbsorptivity(one, 5.2, 0.4), 0.5 * peak, 0.1));
	CHECK(Near(mmp::MolarAbsorptivity(one, 4.8, 0.4), 0.5 * peak, 0.1));

	// The integral over the wavenumber is f / 4.319e-9.
	double integral = 0.0;
	const double step = 0.001;
	for (int i = -3000; i <= 3000; i++)
		integral +=
			mmp::MolarAbsorptivity(one, 5.0 + i * step, 0.4) * step * mmp::kWavenumbersPerEv;
	CHECK(Near(integral / (0.25 / 4.319e-9), 1.0, 1e-4));

	// Two states add up; dark, non-positive and negative ones count nothing.
	std::vector<mmp::ElectronicState> many = one;
	many.push_back({2, 5.0, 0.25, "singlet"});
	many.push_back({3, 5.0, 0.0, "triplet"});
	many.push_back({4, 0.0, 1.0, ""});
	many.push_back({5, -1.0, 1.0, ""});
	many.push_back({6, 5.0, -1.0, ""});
	CHECK(Near(mmp::MolarAbsorptivity(many, 5.0, 0.4), 2.0 * peak, 0.2));
	CHECK(mmp::MolarAbsorptivity({}, 5.0, 0.4) == 0.0);
	CHECK(mmp::MolarAbsorptivity(one, 5.0, 0.0) == 0.0);
	CHECK(mmp::MolarAbsorptivity(one, 5.0, -0.4) == 0.0);
	CHECK(mmp::PeakAbsorptivity(0.0, 0.4) == 0.0);
}

/// The highest point of a curve.
mmp::PlotPoint Top(const std::vector<mmp::PlotPoint> & curve) {
	mmp::PlotPoint top = {0.0, -1.0};
	for (const mmp::PlotPoint & point : curve)
		if (point.y > top.y) top = point;
	return top;
}

bool Ascending(const std::vector<mmp::PlotPoint> & curve) {
	for (std::size_t i = 1; i < curve.size(); i++)
		if (curve[i].x < curve[i - 1].x) return false;
	return true;
}

void TestAbsorptionCurve() {
	const std::vector<mmp::ElectronicState> states = {{1, 4.0, 0.0, "triplet"},
													  {2, 8.0, 0.1, "singlet"}};
	const mmp::PlotRange range = mmp::AbsorptionRange(states, 0.4);
	CHECK(Near(range.from, 2.8, 1e-12) && Near(range.to, 9.2, 1e-12));
	// A wide band does not take the range to zero energy.
	CHECK(Near(mmp::AbsorptionRange(states, 3.0).from, 2.0, 1e-12));

	const auto ev = mmp::AbsorptionCurve(states, 0.4, mmp::EnergyAxis::ElectronVolts, 50);
	CHECK(Ascending(ev));
	CHECK(Near(ev.front().x, 2.8, 1e-12) && Near(ev.back().x, 9.2, 1e-9));
	// The maximum is a point of the curve however coarse the sampling.
	CHECK(Near(Top(ev).x, 8.0, 1e-12));
	CHECK(Near(Top(ev).y, mmp::PeakAbsorptivity(0.1, 0.4), 1e-6));

	const auto nm = mmp::AbsorptionCurve(states, 0.4, mmp::EnergyAxis::Nanometres, 50);
	CHECK(Ascending(nm));
	CHECK(Near(nm.front().x, 1239.841984 / 9.2, 1e-9));
	CHECK(Near(nm.back().x, 1239.841984 / 2.8, 1e-9));
	CHECK(Near(Top(nm).x, 154.980248, 1e-9));
	CHECK(Near(Top(nm).y, Top(ev).y, 1e-6)); // not rescaled

	CHECK(mmp::AbsorptionCurve({}, 0.4, mmp::EnergyAxis::Nanometres, 50).empty());
	CHECK(mmp::AbsorptionCurve(states, 0.0, mmp::EnergyAxis::ElectronVolts, 50).empty());
	CHECK(
		mmp::AbsorptionCurve({{1, 0.0, 1.0, ""}}, 0.4, mmp::EnergyAxis::ElectronVolts, 50).empty());
}

void TestNmr() {
	// Two methyl-like hydrogens, one apart, a carbon, and a chain whose ends are
	// further apart than the tolerance.
	const std::vector<mmp::NmrShielding> shieldings = {
		{31.0, 0}, {100.0, 0}, {30.0, 0}, {31.008, 0}, {20.0, 0}, {20.008, 0}, {20.016, 0}};
	const std::vector<int> elements = {1, 6, 1, 1, 1, 1, 1};
	const auto lines = mmp::NmrLines(shieldings, elements, 1);
	CHECK(lines.size() == 4);
	if (lines.size() == 4) {
		CHECK(Near(lines[0].shielding, 20.004, 1e-9));
		CHECK((lines[0].atoms == std::vector<long>{4, 5}));
		CHECK((lines[1].atoms == std::vector<long>{6}));
		CHECK((lines[2].atoms == std::vector<long>{2}));
		CHECK(Near(lines[3].shielding, 31.004, 1e-9));
		CHECK((lines[3].atoms == std::vector<long>{0, 3}));
	}
	CHECK(mmp::NmrLines(shieldings, elements, 6).size() == 1);
	CHECK(mmp::NmrLines(shieldings, elements, 8).empty());
	CHECK(mmp::NmrLines(shieldings, {1, 1}, 1).empty());

	// Less shielded than the reference is a positive shift.
	CHECK(Near(mmp::ChemicalShift(205.33, 189.66), 15.67, 1e-9));

	const auto curve = mmp::LorentzianCurve({{10.0, 3.0}}, 2.0, {0.0, 30.0}, 4);
	CHECK(Ascending(curve));
	CHECK(curve.size() == 5); // 0, 10 (equally spaced), 10 (the stick), 20, 30
	CHECK(Near(Top(curve).x, 10.0, 1e-12) && Near(Top(curve).y, 3.0, 1e-12));
	// 1 / (1 + 10^2) of the height, ten half widths away.
	CHECK(Near(curve.front().y, 3.0 / 101.0, 1e-12));
	const auto pair = mmp::LorentzianCurve({{10.0, 1.0}, {12.0, 1.0}}, 2.0, {11.0, 13.0}, 3);
	CHECK(Near(pair.front().y, 1.0, 1e-12)); // two halves
	CHECK(mmp::LorentzianCurve({{10.0, 1.0}}, 0.0, {0.0, 30.0}, 4).empty());
	CHECK(mmp::LorentzianCurve({{10.0, 1.0}}, 1.0, {30.0, 30.0}, 4).empty());
	CHECK(mmp::LorentzianCurve({{10.0, 1.0}}, 1.0, {0.0, 30.0}, 1).empty());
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
	TestUnits();
	TestAbsorptivity();
	TestAbsorptionCurve();
	TestNmr();
	if (failures) std::printf("%d failed\n", failures);
	return failures ? 1 : 0;
}
