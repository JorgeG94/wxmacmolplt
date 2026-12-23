/*
 * Checks that every threaded grid computation gives bit-identical results for
 * any number of threads: the 3D orbital, total density and MEP grids (the raw
 * floats, GridMax and GridMin) and the per-vertex MEP values of a surface.
 *
 * The thread count is read once per process (WorkerThread::GetCPUCount reads
 * MMP_THREADS), so the test starts itself again for each count:
 *
 *   core_grid_thread_invariance_test <MacMolPlt.Prefs.xml> <input> [<input> ...]
 *
 * runs the children
 *
 *   core_grid_thread_invariance_test --child <prefs> <input> <output>
 *
 * with MMP_THREADS set to each count, then compares the files byte by byte.
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

#ifdef _WIN32
#include <stdlib.h>
#endif

/// Friend of Surf3DBase: reaches the grid and the per-vertex values.
class CoreAccess {
public:
	static const std::vector<float> & Grid(const Surf3DBase & surf) {return surf.Grid;}
	static const std::vector<float> & Values(const Surf3DBase & surf) {return surf.List;}
	static const std::vector<std::unique_ptr<OrbitalRec>> & Orbitals(const Frame & frame) {
		return frame.Orbs;
	}
	static long NumVertices(const Surf3DBase & surf) {return surf.NumVertices;}
};

namespace {

const long kGridPoints = 24;
const int kThreadCounts[] = {1, 2, 3, 7, 64};

/// One named block of bytes written by a child.
struct Record {
	std::string name;
	std::string bytes;
};

void AddBytes(std::string & out, const void * data, size_t size) {
	out.append(static_cast<const char *>(data), size);
}

void AddGrid(std::vector<Record> & records, const char * name, const Surf3DBase & surf) {
	Record record;
	record.name = name;
	const std::vector<float> & grid = CoreAccess::Grid(surf);
	const long dims[3] = {surf.GetNumXGridPoints(), surf.GetNumYGridPoints(), surf.GetNumZGridPoints()};
	const float range[2] = {surf.GetGridMax(), surf.GetGridMin()};
	AddBytes(record.bytes, dims, sizeof(dims));
	AddBytes(record.bytes, range, sizeof(range));
	AddBytes(record.bytes, grid.data(), grid.size() * sizeof(float));
	records.push_back(record);
}

int RunChild(const char * prefs, const char * input, const char * output) {
	if (!LoadTestPreferences(prefs)) {
		std::fprintf(stderr, "cannot load preferences\n");
		return 2;
	}
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(input)) <= 0) {
		std::fprintf(stderr, "cannot read %s\n", input);
		return 2;
	}
	Frame * frame = data.GetCurrentFramePtr();
	if (CoreAccess::Orbitals(*frame).empty()) {
		std::fprintf(stderr, "%s has no orbitals\n", input);
		return 2;
	}
	std::vector<Record> records;
	const long homo = CoreAccess::Orbitals(*frame)[0]->NumOccupiedAlphaOrbs - 1;
	for (long orb = homo; orb <= homo + 1; orb++) {
		Orb3DSurface surf(gPreferences);
		surf.SetNumGridPoints(kGridPoints);
		surf.SetTargetSet(0);
		surf.SetTargetOrb(orb);
		std::unique_ptr<Progress> p(new Progress);
		surf.CalculateMOGrid(&data, p.get());
		AddGrid(records, orb == homo ? "orbital-homo" : "orbital-lumo", surf);
		if (orb == homo && data.MEPCalculationPossible()) {
			// Per-vertex MEP values on the HOMO surface.
			p.reset(new Progress);
			surf.Contour3DGrid(p.get());
			surf.CalculateSurfaceValues(&data, p.get());
			Record record;
			record.name = "surface-values";
			const std::vector<float> & values = CoreAccess::Values(surf);
			const long count = CoreAccess::NumVertices(surf);
			AddBytes(record.bytes, &count, sizeof(count));
			AddBytes(record.bytes, values.data(), values.size() * sizeof(float));
			records.push_back(record);
		}
	}
	if (data.TotalDensityPossible()) {
		TEDensity3DSurface surf(gPreferences);
		surf.SetNumGridPoints(kGridPoints);
		std::unique_ptr<Progress> p(new Progress);
		surf.CalculateMOGrid(&data, p.get());
		AddGrid(records, "total-density", surf);
	}
	if (data.MEPCalculationPossible()) {
		MEP3DSurface surf(gPreferences);
		surf.SetNumGridPoints(kGridPoints);
		std::unique_ptr<Progress> p(new Progress);
		surf.CalculateMEPGrid(&data, p.get());
		AddGrid(records, "mep", surf);
	}
	std::ofstream out(output, std::ios::binary);
	for (const Record & record : records) {
		const unsigned long size = record.bytes.size();
		out << record.name << '\n';
		out.write(reinterpret_cast<const char *>(&size), sizeof(size));
		out.write(record.bytes.data(), size);
	}
	return out ? 0 : 3;
}

std::vector<Record> ReadRecords(const std::string & path) {
	std::vector<Record> records;
	std::ifstream in(path, std::ios::binary);
	std::string name;
	while (std::getline(in, name)) {
		unsigned long size = 0;
		in.read(reinterpret_cast<char *>(&size), sizeof(size));
		Record record;
		record.name = name;
		record.bytes.resize(size);
		in.read(&record.bytes[0], size);
		if (!in) break;
		records.push_back(record);
	}
	return records;
}

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

std::string Quote(const std::string & text) {return "\"" + text + "\"";}

void TestInput(const std::string & self, const std::string & prefs, const std::string & input) {
	std::vector<std::vector<Record>> results;
	for (int threads : kThreadCounts) {
		const std::string output = std::string(self) + ".grid." + std::to_string(threads) + ".bin";
		const std::string value = std::to_string(threads);
#ifdef _WIN32
		_putenv_s("MMP_THREADS", value.c_str());
#else
		setenv("MMP_THREADS", value.c_str(), 1);
#endif
		const std::string command = Quote(self) + " --child " + Quote(prefs) + " " + Quote(input) + " " + Quote(output);
		const int status = std::system(command.c_str());
		Check(status == 0, input + ": child with " + value + " threads ran");
		results.push_back(ReadRecords(output));
		std::remove(output.c_str());
	}
	const std::vector<Record> & reference = results[0];
	Check(reference.size() >= 3, input + ": grids were computed");
	for (size_t i = 1; i < results.size(); i++) {
		const std::string threads = std::to_string(kThreadCounts[i]);
		Check(results[i].size() == reference.size(), input + ": same grids with " + threads + " threads");
		for (size_t r = 0; r < reference.size() && r < results[i].size(); r++) {
			const Record & a = reference[r];
			const Record & b = results[i][r];
			const bool same = a.name == b.name && a.bytes.size() == b.bytes.size()
				&& std::memcmp(a.bytes.data(), b.bytes.data(), a.bytes.size()) == 0;
			Check(same, input + ": " + a.name + " identical for 1 and " + threads + " threads");
		}
	}
}

}	// namespace

int main(int argc, char ** argv) {
	if (argc == 5 && std::string(argv[1]) == "--child") return RunChild(argv[2], argv[3], argv[4]);
	if (argc < 3) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <input> [<input> ...]\n", argv[0]);
		return 2;
	}
	for (int i = 2; i < argc; i++) TestInput(argv[0], argv[1], argv[i]);
	std::printf("%d failure(s)\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
