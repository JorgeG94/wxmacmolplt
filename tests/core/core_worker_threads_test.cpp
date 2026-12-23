/*
 * Checks the ownership of the threads of the parallel grid calculations:
 * WorkerThreadGroup stops and joins the threads still running before the data
 * they read is destroyed, on every way out of a scope, and the 3D orbital,
 * total density and MEP grids (and the per-vertex MEP values) complete, cancel
 * and unwind from an exception raised by the progress callback without leaking
 * a thread or leaving the surface unusable. The thread count is read from
 * MMP_THREADS; CTest runs the test with 1 and with 64. Meant to be run under
 * ASan, UBSan and TSan.
 *
 * Usage: core_worker_threads_test <MacMolPlt.Prefs.xml> <input with orbitals>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "WorkerThread.h"
#include "TestPrefs.h"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// Friend of Surf3DBase: reaches the grid and the per-vertex values.
class CoreAccess {
public:
	static const std::vector<float> & Grid(const Surf3DBase & surf) {return surf.Grid;}
	static const std::vector<float> & Values(const Surf3DBase & surf) {return surf.List;}
	static const std::vector<std::unique_ptr<OrbitalRec>> & Orbitals(const Frame & frame) {
		return frame.Orbs;
	}
};

namespace {

/// Reads its slice of shared data until asked to stop (or, when spins is false, at once), then
/// records that it finished. The data lives in a struct the test destroys right after the group.
struct SharedData {
	std::vector<long> values;
	std::atomic<int> * finished;
};

class SpinThread : public WorkerThread {
public:
	SpinThread(SharedData * d, bool s) : data(d), spins(s) {}
	void * Entry(void) override {
		long sum = 0;
		while (spins && !WorkerThread::This()->TestDestroy()) {
			for (long v : data->values) sum += v;	// reads the shared data all the time
			MilliSleep(1);
		}
		for (long v : data->values) sum += v;
		(*data->finished)++;
		return reinterpret_cast<void *>(static_cast<intptr_t>(sum));
	}
private:
	SharedData * data;
	bool spins;
};

void TestGroupNormalCompletion() {
	std::atomic<int> finished(0);
	{
		SharedData data{std::vector<long>(1000, 1), &finished};
		WorkerThreadGroup group;
		for (int i = 0; i < 8; i++) group.Start(std::make_unique<SpinThread>(&data, false));
		for (size_t i = 0; i < group.Size(); i++) {
			Check(group.Get(i) != NULL, "a started thread is owned");
			group.Finish(i);
			Check(group.Get(i) == NULL, "a finished thread is freed");
		}
		group.Finish(0);	// a freed slot is left alone
	}
	Check(finished == 8, "all threads ran to the end");
}

void TestGroupStopsThreadsBeforeDataIsDestroyed() {
	std::atomic<int> finished(0);
	{
		SharedData data{std::vector<long>(1000, 1), &finished};
		WorkerThreadGroup group;	// declared after the data: destroyed first
		for (int i = 0; i < 8; i++) group.Start(std::make_unique<SpinThread>(&data, true));
		Check(finished == 0, "spinning threads are still running at the end of the scope");
	}
	Check(finished == 8, "leaving the scope stopped and joined every thread");
}

void TestGroupUnwindsOnException() {
	std::atomic<int> finished(0);
	bool caught = false;
	try {
		SharedData data{std::vector<long>(1000, 1), &finished};
		WorkerThreadGroup group;
		for (int i = 0; i < 8; i++) {
			group.Start(std::make_unique<SpinThread>(&data, true));
			if (i == 4) throw std::runtime_error("thread number 5 could not be made");
		}
	} catch (const std::runtime_error &) {
		caught = true;
	}
	Check(caught, "the exception reached the caller");
	Check(finished == 5, "the five threads started before the exception were stopped and joined");
}

void TestGroupCancelOne() {
	std::atomic<int> finished(0);
	SharedData data{std::vector<long>(1000, 1), &finished};
	WorkerThreadGroup group;
	group.Start(std::make_unique<SpinThread>(&data, true));
	group.Start(std::make_unique<SpinThread>(&data, true));
	group.Cancel(0);
	Check(group.Get(0) == NULL && group.Get(1) != NULL, "Cancel frees only its slot");
	Check(finished == 1, "Cancel waited for its thread");
	group.CancelAll();
	Check(finished == 2 && group.Get(1) == NULL, "CancelAll stops the rest");
}

/// A progress that cancels (returns false) or throws on its first report.
class ScriptedProgress : public Progress {
public:
	enum Mode {Cancel, Throw};
	explicit ScriptedProgress(Mode m) : reports(0), mode(m) {}
	int reports;
protected:
	bool Report(int, const std::string &) override {
		reports++;
		if (mode == Throw) throw std::runtime_error("progress callback failed");
		return false;
	}
private:
	Mode mode;
};

/// A calculation on a surface, so the same checks run for every threaded grid.
struct Calculation {
	std::string name;
	std::function<void(Progress *)> run;
	std::function<bool()> hasResult;
};

void CheckCalculation(const Calculation & calc) {
	const bool threaded = WorkerThread::GetCPUCount() > 1;
	{
		Progress progress;
		calc.run(&progress);
		Check(calc.hasResult(), calc.name + ": completes");
	}
	{
		ScriptedProgress progress(ScriptedProgress::Cancel);
		calc.run(&progress);
		if (threaded) Check(!calc.hasResult(), calc.name + ": a cancel frees the result");
	}
	{
		ScriptedProgress progress(ScriptedProgress::Throw);
		bool thrown = false;
		try {
			calc.run(&progress);
		} catch (const std::runtime_error &) {
			thrown = true;
		}
		if (threaded) Check(thrown, calc.name + ": an exception from the progress callback leaves the calculation");
	}
	{
		Progress progress;
		calc.run(&progress);
		Check(calc.hasResult(), calc.name + ": completes again after the cancel and the exception");
	}
}

void TestGrids(const char * input) {
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(input)) <= 0) {
		Check(false, std::string("read ") + input);
		return;
	}
	Frame * frame = data.GetCurrentFramePtr();
	if (CoreAccess::Orbitals(*frame).empty()) {
		Check(false, std::string(input) + " has orbitals");
		return;
	}
	const long homo = CoreAccess::Orbitals(*frame)[0]->NumOccupiedAlphaOrbs - 1;
	const long points = 20;

	Orb3DSurface orbital(gPreferences);
	orbital.SetNumGridPoints(points);
	orbital.SetTargetSet(0);
	orbital.SetTargetOrb(homo);
	CheckCalculation({"orbital grid", [&](Progress * p) {orbital.CalculateMOGrid(&data, p);},
		[&]() {return !CoreAccess::Grid(orbital).empty();}});

	if (data.TotalDensityPossible()) {
		TEDensity3DSurface density(gPreferences);
		density.SetNumGridPoints(points);
		CheckCalculation({"total density grid", [&](Progress * p) {density.CalculateMOGrid(&data, p);},
			[&]() {return !CoreAccess::Grid(density).empty();}});
	}
	if (data.MEPCalculationPossible()) {
		MEP3DSurface mep(gPreferences);
		mep.SetNumGridPoints(points);
		CheckCalculation({"MEP grid", [&](Progress * p) {mep.CalculateMEPGrid(&data, p);},
			[&]() {return !CoreAccess::Grid(mep).empty();}});

		// Per-vertex MEP values on the HOMO surface. A cancelled calculation frees the list.
		Progress contouring;
		orbital.CalculateMOGrid(&data, &contouring);
		orbital.Contour3DGrid(&contouring);
		CheckCalculation({"MEP values of a surface", [&](Progress * p) {orbital.CalculateSurfaceValues(&data, p);},
			[&]() {return !CoreAccess::Values(orbital).empty();}});
	} else {
		Check(false, std::string(input) + " allows an MEP calculation");
	}
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "unable to load preferences\n");
		return 2;
	}
	std::printf("threads: %d\n", WorkerThread::GetCPUCount());
	TestGroupNormalCompletion();
	TestGroupStopsThreadsBeforeDataIsDestroyed();
	TestGroupUnwindsOnException();
	TestGroupCancelOne();
	TestGrids(argv[2]);
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
