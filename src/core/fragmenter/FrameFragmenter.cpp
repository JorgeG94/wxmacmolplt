#include "FrameFragmenter.h"

#include "Frame.h"
#include "ProgramInput.h"

#include <algorithm>
#include <charconv>
#include <cstddef>

namespace mmp {

namespace {

/// "1 fragment", "2 fragments".
std::string Counted(long count, const std::string & noun) {
	return std::to_string(count) + " " + noun + (count == 1 ? "" : "s");
}

std::string Trimmed(const std::string & text) {
	const char * const blanks = " \t\r\n";
	const std::size_t first = text.find_first_not_of(blanks);
	if (first == std::string::npos) return std::string();
	return text.substr(first, text.find_last_not_of(blanks) - first + 1);
}

std::optional<long> WholeNumber(const std::string & text) {
	const std::string digits = Trimmed(text);
	// from_chars takes a minus sign and no plus.
	const char * begin = digits.data();
	const char * const end = begin + digits.size();
	if (digits.size() > 1 && digits[0] == '+' && digits[1] != '-') ++begin;
	long value = 0;
	const std::from_chars_result read = std::from_chars(begin, end, value);
	if (read.ec != std::errc() || read.ptr != end) return std::nullopt;
	return value;
}

} // namespace

bool CanFragment(const ::Frame & frame) {
	const std::vector<mpAtom> & atoms = frame.GetAtoms();
	return !atoms.empty() && std::none_of(atoms.begin(), atoms.end(), [](const mpAtom & atom) {
		return atom.IsEffectiveFragment() || atom.IsSIMOMMAtom();
	});
}

FragmenterResult FragmentFrame(const ::Frame & frame, const FragmenterOptions & options) {
	const InputGeometry geometry = InputGeometryOf(frame);
	std::vector<std::array<double, 3>> positions(geometry.Atoms());
	for (std::size_t i = 0; i < positions.size(); i++)
		for (std::size_t k = 0; k < 3; k++) positions[i][k] = geometry.coordinates[3 * i + k];
	FragmenterResult result = FragmentStructure(geometry.elements, positions, options);
	if (result.fragmentation.listedBonds.empty()) result.fragmentation.hydrogenCaps = true;
	return result;
}

std::vector<std::string> FragmenterNotes(const FragmenterResult & result) {
	const FragmenterReport & report = result.report;
	const long fragments = static_cast<long>(result.fragmentation.fragments.size());
	std::vector<std::string> notes;

	std::string cuts;
	for (int c = 0; c < kCutClassCount; c++) {
		const long count = report.cutsByClass[static_cast<std::size_t>(c)];
		if (!count) continue;
		cuts += (cuts.empty() ? "" : ", ") + std::to_string(count) + " " +
				CutClassName(static_cast<CutClass>(c));
	}
	if (!cuts.empty()) notes.push_back("Bonds cut: " + cuts + ".");
	if (report.oversizedFragments > 0)
		notes.push_back(Counted(report.oversizedFragments, "fragment") +
						" larger than the bound of " + Counted(report.maxAtomsUsed, "atom") +
						": no allowed cut makes them smaller.");
	if (report.wantedFragments > 0 && fragments != report.wantedFragments)
		notes.push_back(Counted(report.wantedFragments, "fragment") + " asked for, " +
						std::to_string(fragments) + " made: " +
						(fragments > report.wantedFragments
							 ? "only molecules that touch are grouped."
							 : "no allowed cuts give more without passing it."));
	if (report.assumedSinglets > 0)
		notes.push_back(Counted(report.assumedSinglets, "fragment") +
						" taken as singlets that may not be (a transition metal, or O2). State "
						"the multiplicity if it is another.");
	if (report.chargeByDifference) {
		const std::size_t f = static_cast<std::size_t>(*report.chargeByDifference);
		notes.push_back("The charge of fragment " + std::to_string(f + 1) +
						" cannot be told from the geometry. It was given " +
						std::to_string(result.fragmentation.fragments[f].charge) +
						", what the total charge leaves over.");
	}
	return notes;
}

std::optional<std::vector<StatedValue>> ParseStatedValues(const std::string & text) {
	std::vector<StatedValue> values;
	if (Trimmed(text).empty()) return values;
	std::size_t start = 0;
	while (start <= text.size()) {
		const std::size_t comma = std::min(text.find(',', start), text.size());
		const std::string item = text.substr(start, comma - start);
		const std::size_t colon = item.find(':');
		if (colon == std::string::npos) return std::nullopt;
		const std::optional<long> atom = WholeNumber(item.substr(0, colon));
		const std::optional<long> value = WholeNumber(item.substr(colon + 1));
		if (!atom || !value || *atom < 1) return std::nullopt;
		values.push_back({*atom - 1, *value});
		start = comma + 1;
	}
	return values;
}

} // namespace mmp
