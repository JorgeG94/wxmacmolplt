#include "ProgramData.h"

#include "Globals.h"
#include "HessianModes.h"
#include "Messages.h"
#include "Prefs.h"
#include "StringFormat.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <locale>
#include <numeric>
#include <sstream>

namespace mmp::program {

namespace {

/// 1 Debye^2/amu-Angstrom^2 in km/mol.
const double kKmPerMolPerGamessIntensity = 42.2561;

/// Translations and rotations are projected out by the programs, so they are
/// zero to round-off (metalquicha writes up to 0.05 cm^-1 for water). No
/// vibration comes that close.
const double kRigidMotionWavenumber = 1.0;

/* How far a frequency computed here may be from the file's. We weigh with
 * average atomic masses; a program using isotope masses differs by up to 0.9 %
 * (boron), and a few cm^-1 cover rounding in soft modes.
 */
const double kRelativeTolerance = 0.012;
const double kAbsoluteTolerance = 3.0;

const char * const kSymbols[] = {
	"H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",
	"Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
	"As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
	"In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
	"Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
	"Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm",
	"Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt"};
const int kElements = static_cast<int>(sizeof(kSymbols) / sizeof(kSymbols[0]));

} // namespace

std::string Lowercase(std::string text) {
	for (char & c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	return text;
}

int ElementNumber(const std::string & symbol) {
	if (symbol.empty()) return 0;
	if (symbol.find_first_not_of("0123456789") == std::string::npos) {
		if (symbol.size() > 3) return 0;
		const int number = std::stoi(symbol);
		return number <= kElements ? number : 0;
	}
	const std::string wanted = Lowercase(symbol);
	for (int i = 0; i < kElements; i++)
		if (wanted == Lowercase(kSymbols[i])) return i + 1;
	return 0;
}

std::vector<XyzFrame> ParseXyz(const std::string & text, const std::string & name) {
	std::istringstream in(text);
	std::string line;
	long lineNumber = 0;
	auto next = [&]() {
		if (!std::getline(in, line)) return false;
		if (!line.empty() && line.back() == '\r') line.pop_back();
		lineNumber++;
		return true;
	};
	std::vector<XyzFrame> frames;
	while (next()) {
		if (line.find_first_not_of(" \t") == std::string::npos) continue;
		std::istringstream count(line);
		long atoms = 0;
		if (!(count >> atoms) || atoms <= 0)
			throw Error(
				Format("%s: line %ld should give the number of atoms.", name.c_str(), lineNumber));
		XyzFrame frame;
		if (next()) frame.comment = line;
		for (long i = 0; i < atoms; i++) {
			if (!next())
				throw Error(Format("%s ends after %ld of %ld atoms.", name.c_str(), i, atoms));
			std::istringstream fields(line);
			fields.imbue(std::locale::classic());
			std::string symbol;
			double x = 0.0, y = 0.0, z = 0.0;
			if (!(fields >> symbol >> x >> y >> z))
				throw Error(
					Format("%s: line %ld is not \"element x y z\".", name.c_str(), lineNumber));
			const int element = ElementNumber(symbol);
			if (!element)
				throw Error(Format("%s: unknown element \"%s\" on line %ld.", name.c_str(),
								   symbol.c_str(), lineNumber));
			frame.geometry.elements.push_back(element);
			frame.geometry.coordinates.insert(frame.geometry.coordinates.end(), {x, y, z});
		}
		frames.push_back(std::move(frame));
	}
	if (frames.empty()) throw Error(name + " holds no atoms.");
	return frames;
}

std::string DirectoryOf(const std::string & path) {
	const std::size_t slash = path.find_last_of("/\\");
	return slash == std::string::npos ? std::string() : path.substr(0, slash + 1);
}

std::string FileNameOf(const std::string & path) { return path.substr(DirectoryOf(path).size()); }

bool IsAbsolutePath(const std::string & path) {
	if (path.empty()) return false;
	return path[0] == '/' || path[0] == '\\' || (path.size() > 1 && path[1] == ':');
}

std::string ResolvePath(const std::string & directory, const std::string & relative) {
	return IsAbsolutePath(relative) ? relative : directory + relative;
}

bool ReadTextFile(const std::string & path, std::string & content) {
	std::ifstream in(path, std::ios::binary);
	if (!in) return false;
	std::ostringstream all;
	all << in.rdbuf();
	if (in.bad()) return false;
	content = all.str();
	return true;
}

std::optional<Vibrations> MatchVibrations(const Geometry & geometry,
										  const std::vector<double> & hessian,
										  const FileFrequencies & file, const WinPrefs & prefs) {
	const std::size_t atoms = geometry.Atoms();
	if (file.wavenumbers.empty()) return std::nullopt;
	if (atoms > kMaxHessianModeAtoms) {
		LogMessage("Normal modes skipped: they are not computed for more than %d atoms.",
				   static_cast<int>(kMaxHessianModeAtoms));
		return std::nullopt;
	}
	std::vector<double> masses;
	for (int element : geometry.elements) masses.push_back(prefs.GetAtomMass(element - 1));
	NormalModes computed;
	try {
		computed = ModesFromHessian(hessian, masses, geometry.coordinates);
	} catch (const std::invalid_argument & e) {
		LogMessage("Normal modes skipped: %s.", e.what());
		return std::nullopt;
	}
	const std::size_t count = computed.wavenumbers.size();
	if (count == 0) return std::nullopt;

	// Which entries of the file's list are vibrations, ascending.
	const std::vector<double> & listed = file.wavenumbers;
	std::vector<std::size_t> kept(listed.size());
	std::iota(kept.begin(), kept.end(), std::size_t(0));
	if (listed.size() == 3 * atoms) {
		const std::size_t rigid = 3 * atoms - count;
		std::stable_sort(kept.begin(), kept.end(), [&listed](std::size_t a, std::size_t b) {
			return std::fabs(listed[a]) < std::fabs(listed[b]);
		});
		for (std::size_t i = 0; i < rigid; i++) {
			if (!(std::fabs(listed[kept[i]]) < kRigidMotionWavenumber)) {
				LogMessage(
					"Normal modes skipped: the file lists %d frequencies but fewer than %d of them "
					"are translations or rotations.",
					static_cast<int>(listed.size()), static_cast<int>(rigid));
				return std::nullopt;
			}
		}
		kept.erase(kept.begin(), kept.begin() + static_cast<std::ptrdiff_t>(rigid));
	} else if (listed.size() != count) {
		LogMessage("Normal modes skipped: the file lists %d frequencies where the Hessian gives %d "
				   "vibrations.",
				   static_cast<int>(listed.size()), static_cast<int>(count));
		return std::nullopt;
	}
	std::sort(kept.begin(), kept.end(), [&listed](std::size_t a, std::size_t b) {
		return listed[a] < listed[b] || (listed[a] == listed[b] && a < b);
	});

	Vibrations result;
	for (std::size_t mode = 0; mode < count; mode++) {
		const std::size_t entry = kept[mode];
		const double theirs = listed[entry], ours = computed.wavenumbers[mode];
		const double allowed = std::max(kAbsoluteTolerance, kRelativeTolerance * std::fabs(theirs));
		if (!(std::fabs(ours - theirs) <= allowed)) {
			LogMessage("Normal modes skipped: the file's frequency %.2f cm-1 does not agree with "
					   "%.2f cm-1 "
					   "from its Hessian.",
					   theirs, ours);
			return std::nullopt;
		}
		std::string text = Format("%.2f", std::fabs(theirs));
		if (theirs < 0.0) text += "i";
		result.frequencies.push_back(text);
		if (!file.reducedMasses.empty())
			result.reducedMasses.push_back(file.reducedMasses.at(entry));
		if (!file.irKmPerMol.empty())
			result.irIntensities.push_back(file.irKmPerMol.at(entry) / kKmPerMolPerGamessIntensity);
		if (!file.ramanActivities.empty())
			result.ramanActivities.push_back(file.ramanActivities.at(entry));
		if (!file.depolarizations.empty())
			result.depolarizations.push_back(file.depolarizations.at(entry));
	}
	result.modes = std::move(computed.vectors);
	return result;
}

} // namespace mmp::program
