/*
 * The operations over a molecule's series of frames: fitting the frames onto
 * each other (LinearLeastSquaresFit) and making a path between two of them
 * (CreateLLM, and CreateInternalLLM without internal coordinates).
 *
 * Usage: core_frame_path_test <MacMolPlt.Prefs.xml>
 */

#include "Frame.h"
#include "Log.h"
#include "Messages.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// Never cancels, and keeps the percentages it was given.
class RecordingProgress : public Progress {
public:
	std::vector<int> percents;

protected:
	bool Report(int percentDone, const std::string & /*label*/) override {
		percents.push_back(percentDone);
		return true;
	}
};

/// Cancels at the first report of at least cancelAt percent.
class CancellingProgress : public Progress {
public:
	explicit CancellingProgress(int cancelAt) : mCancelAt(cancelAt) {}

protected:
	bool Report(int percentDone, const std::string & /*label*/) override {
		return percentDone < mCancelAt;
	}

private:
	int mCancelAt;
};

struct Atom {
	int type;
	float x, y, z;
};

// No symmetry, so only one rotation brings a copy back onto it.
const std::vector<Atom> kMolecule = {{6, 0.0f, 0.0f, 0.0f},
									 {1, 1.09f, 0.0f, 0.0f},
									 {9, -0.45f, 1.27f, 0.0f},
									 {17, -0.60f, -0.83f, 1.42f},
									 {35, -0.64f, -0.90f, -1.60f}};

/// The molecule rotated by angle (radians) about (1,1,1) and then shifted.
std::vector<CPoint3D> Moved(float angle, float shift) {
	const float c = std::cos(angle), s = std::sin(angle);
	const float a = (1.0f - c) / 3.0f, b = s / std::sqrt(3.0f);
	std::vector<CPoint3D> result;
	for (const Atom & atom : kMolecule) {
		result.emplace_back((c + a) * atom.x + (a - b) * atom.y + (a + b) * atom.z + shift,
							(a + b) * atom.x + (c + a) * atom.y + (a - b) * atom.z - shift,
							(a - b) * atom.x + (a + b) * atom.y + (c + a) * atom.z + shift);
	}
	return result;
}

void Fill(Frame & frame, const std::vector<CPoint3D> & positions) {
	for (std::size_t i = 0; i < positions.size(); i++)
		frame.AddAtom(kMolecule[i].type, positions[i]);
}

/// The largest distance between an atom of the frame and the same atom of kMolecule.
float Deviation(const Frame & frame) {
	float largest = 0.0f;
	const std::vector<CPoint3D> reference = Moved(0.0f, 0.0f);
	for (std::size_t i = 0; i < reference.size(); i++) {
		CPoint3D position;
		frame.GetAtomPosition(static_cast<long>(i), position);
		largest = std::max(largest, (position - reference[i]).Magnitude());
	}
	return largest;
}

/// The fit, with the view centred on the molecule first (as the app does on
/// loading a file) or not: the frames' coordinates come out the same.
void TestFitFrames(bool centred) {
	const std::string label = centred ? "centred view: " : "uncentred view: ";
	MoleculeData data(nullptr);
	const long atoms = static_cast<long>(kMolecule.size());
	data.SetupFrameMemory(atoms, 0);
	Fill(*data.GetCurrentFramePtr(), Moved(0.0f, 0.0f));
	Fill(*data.AddFrame(atoms, 0), Moved(0.7f, 2.0f));
	Fill(*data.AddFrame(atoms, 0), Moved(1.3f, -1.0f));
	const Frame * last = data.GetCurrentFramePtr();
	Check(Deviation(*data.GetFrame(1)) > 1.0f && Deviation(*last) > 1.0f,
		  label + "the frames start out apart");
	if (centred) data.CenterModelWindow();
	CPoint3D centroid = data.GetCentroid();
	if (centred) Check(centroid.Magnitude() > 0.1f, label + "the view centre is off the origin");

	RecordingProgress progress;
	data.LinearLeastSquaresFit(&progress);

	Check(data.GetCurrentFrame() == 3 && data.GetCurrentFramePtr() == last,
		  label + "fitting with the last frame current leaves it current");
	Check(Deviation(*data.GetFrame(0)) == 0.0f, label + "the first frame does not move");
	Check((data.GetCentroid() - centroid).Magnitude() == 0.0f, label + "the view centre is kept");
	for (long i = 1; i < data.GetNumFrames(); i++) {
		const float deviation = Deviation(*data.GetFrame(i));
		std::printf("      frame %ld is within %g of the first\n", i + 1, deviation);
		Check(deviation < 0.01f,
			  label + "frame " + std::to_string(i + 1) + " is fitted onto the first");
	}
	const std::vector<int> & percents = progress.percents;
	Check(!percents.empty() && percents.front() == 0 && percents.back() == 50 &&
			  std::is_sorted(percents.begin(), percents.end()),
		  label + "progress is the share of the two frame pairs done");
}

/// Every atom of the frame is exactly where positions has it.
bool Unmoved(const Frame & frame, const std::vector<CPoint3D> & positions) {
	for (std::size_t i = 0; i < positions.size(); i++) {
		CPoint3D position;
		frame.GetAtomPosition(static_cast<long>(i), position);
		if ((position - positions[i]).Magnitude() != 0.0f) return false;
	}
	return true;
}

/// Cancelling the fit leaves the frames that are not fitted yet as they were.
/// The frames fitted before the cancel stay fitted.
void TestCancelledFit() {
	const long atoms = static_cast<long>(kMolecule.size());
	// The first pair of the two is reported as 0%, the second as 50%.
	for (int cancelAt : {0, 50}) {
		const std::string label = "cancelled at " + std::to_string(cancelAt) + "%: ";
		MoleculeData data(nullptr);
		data.SetupFrameMemory(atoms, 0);
		Fill(*data.GetCurrentFramePtr(), Moved(0.0f, 0.0f));
		Fill(*data.AddFrame(atoms, 0), Moved(0.7f, 2.0f));
		Fill(*data.AddFrame(atoms, 0), Moved(1.3f, -1.0f));

		CancellingProgress progress(cancelAt);
		data.LinearLeastSquaresFit(&progress);

		if (cancelAt == 0)
			Check(Unmoved(*data.GetFrame(1), Moved(0.7f, 2.0f)),
				  label + "the frame being fitted is as it was");
		else
			Check(Deviation(*data.GetFrame(1)) < 0.01f, label + "the fitted frame stays fitted");
		Check(Unmoved(*data.GetFrame(2), Moved(1.3f, -1.0f)),
			  label + "the last frame is as it was");
		Check(data.GetCurrentFrame() == 3, label + "the current frame is current again");
	}
}

/// The offset vector of a special atom turns with its frame's atoms.
void TestFitSpecialOffsets() {
	const long atoms = static_cast<long>(kMolecule.size());
	const std::vector<CPoint3D> start = Moved(0.0f, 0.0f), turned = Moved(0.7f, 2.0f);
	MoleculeData data(nullptr);
	data.SetupFrameMemory(atoms, 0);
	Fill(*data.GetCurrentFramePtr(), start);
	Frame & second = *data.AddFrame(atoms, 0);
	Fill(second, turned);
	second.AddSpecialAtom(turned[1] - turned[0], 0);

	RecordingProgress progress;
	data.LinearLeastSquaresFit(&progress);

	const CPoint3D offset = second.GetSpecialAtomOffsets()[0];
	Check((offset - (start[1] - start[0])).Magnitude() < 0.01f,
		  "a special atom's offset is turned with the fitted frame");
}

/// A path between two frames of a molecule that has no internal coordinates, or
/// an Internals object with no z-matrix in it, is the Cartesian one.
void TestPathWithoutInternals(bool emptyInternals) {
	const std::string label = emptyInternals ? "empty internals: " : "no internals: ";
	MoleculeData data(nullptr);
	const long atoms = static_cast<long>(kMolecule.size());
	data.SetupFrameMemory(atoms, 0);
	Fill(*data.GetCurrentFramePtr(), Moved(0.0f, 0.0f));
	Fill(*data.AddFrame(atoms, 0), Moved(0.0f, 3.0f));
	data.SetCurrentFrame(1);
	if (emptyInternals) data.InitializeInternals();

	int warnings = 0;
	mmp::SetLogSink([&warnings](const mmp::LogRecord & record) {
		if (record.level == mmp::LogLevel::Warning) warnings++;
	});
	data.CreateInternalLLM(2, gPreferences);
	mmp::SetLogSink(mmp::LogSink());

	Check(warnings == 1, label + "a warning is logged");
	Check(data.GetNumFrames() == 4, label + "two frames are made");
	if (data.GetNumFrames() != 4) return;
	const std::vector<CPoint3D> start = Moved(0.0f, 0.0f), end = Moved(0.0f, 3.0f);
	bool between = true;
	for (long frame = 1; frame <= 2; frame++) {
		const float share = static_cast<float>(frame) / 3.0f;
		for (std::size_t i = 0; i < start.size(); i++) {
			CPoint3D position;
			data.GetFrame(frame)->GetAtomPosition(static_cast<long>(i), position);
			const CPoint3D expected = start[i] + (end[i] - start[i]) * share;
			between = between && (position - expected).Magnitude() < 1e-5f;
		}
	}
	Check(between, label + "the frames are evenly spaced on the straight path");
}

/// Frames with different numbers of atoms, or none: the fit and the paths do
/// not read past the atoms of the shorter frame.
void TestUnequalFrames() {
	const long atoms = static_cast<long>(kMolecule.size());
	const std::vector<CPoint3D> whole = Moved(0.0f, 0.0f);
	static int alerts;
	alerts = 0;
	SetMessageSink([](MessageLevel, const char * message) {
		if (std::string(message).find("same number and order of atoms") != std::string::npos)
			alerts++;
	});

	for (long secondCount : {0L, 2L}) {
		const std::string label = std::to_string(secondCount) + " atoms in the second frame: ";
		for (int operation = 0; operation < 3; operation++) {
			MoleculeData data(nullptr);
			data.SetupFrameMemory(atoms, 0);
			Fill(*data.GetCurrentFramePtr(), whole);
			data.AddFrame(secondCount, 0);
			Fill(*data.GetCurrentFramePtr(),
				 std::vector<CPoint3D>(whole.begin(), whole.begin() + secondCount));
			data.SetCurrentFrame(1);
			data.InitializeInternals();
			const int before = alerts;
			RecordingProgress progress;
			if (operation == 0)
				data.LinearLeastSquaresFit(&progress);
			else if (operation == 1)
				data.CreateLLM(2, gPreferences);
			else
				data.CreateInternalLLM(2, gPreferences);
			const char * names[] = {"fit", "Cartesian path", "internal path"};
			Check(alerts == before + 1 && data.GetNumFrames() == 2,
				  label + names[operation] + " refuses with the message");
		}
	}

	MoleculeData empty(nullptr);
	empty.AddFrame(0, 0);
	RecordingProgress progress;
	const int before = alerts;
	empty.LinearLeastSquaresFit(&progress);
	Check(alerts == before && empty.GetNumFrames() == 2,
		  "frames with no atoms are left as they are");
	SetMessageSink(nullptr);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	TestFitFrames(false);
	TestFitFrames(true);
	TestCancelledFit();
	TestFitSpecialOffsets();
	TestUnequalFrames();
	TestPathWithoutInternals(false);
	TestPathWithoutInternals(true);
	if (gFailures) std::printf("%d failures\n", gFailures);
	return gFailures ? 1 : 0;
}
