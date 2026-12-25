/*
 * Fragments an xyz file and prints what the Fortran mqc-fragmenter would have
 * written: its deck, and the lines of its summary. For the fragmenter golden
 * tests, which hold the core to the Fortran's answers.
 *
 *   fragment_dump <input.xyz> [the Fortran program's options]
 *
 * Exit status 0 with the deck, a line "--- summary ---" and the summary; or 3
 * with "refusal: <kind>" and the message. The deck names the geometry by the
 * file name alone, and is not meant for metalquicha.
 */

#include "Fragmenter.h"
#include "FragmenterElements.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Request {
	std::string input;
	mmp::FragmenterOptions options;
	std::string method = "gfn2";
	std::string basis;
	std::string embedding = "exact";
	long level = 2;
};

bool ParsePairs(const std::string & text, std::vector<mmp::StatedValue> & values) {
	std::istringstream list(text);
	std::string item;
	while (std::getline(list, item, ',')) {
		const std::size_t colon = item.find(':');
		if (colon == std::string::npos) return false;
		values.push_back({std::stol(item.substr(0, colon)), std::stol(item.substr(colon + 1))});
	}
	return true;
}

bool Parse(int argc, char ** argv, Request & request) {
	mmp::FragmenterOptions & options = request.options;
	bool method = false;
	bool basis = false;
	for (int i = 1; i < argc; ++i) {
		const std::string flag = argv[i];
		if (flag == "--afo") {
			options.frozenOrbitals = true;
		} else if (flag == "--allow-polar-cuts") {
			options.allowPolarCuts = true;
		} else if (flag == "--allow-open-shell") {
			options.allowOpenShell = true;
		} else if (flag.empty() || flag[0] != '-') {
			request.input = flag;
		} else {
			if (++i >= argc) return false;
			const std::string value = argv[i];
			if (flag == "-m") {
				options.maxAtoms = std::stol(value);
			} else if (flag == "-n") {
				options.fragmentCount = std::stol(value);
			} else if (flag == "-g") {
				options.groupAtoms = std::stol(value);
			} else if (flag == "-c") {
				options.totalCharge = std::stol(value);
			} else if (flag == "--fragment-charge") {
				if (!ParsePairs(value, options.fragmentCharges)) return false;
			} else if (flag == "--fragment-multiplicity") {
				if (!ParsePairs(value, options.fragmentMultiplicities)) return false;
			} else if (flag == "--bond-scale") {
				options.bondScale = std::stod(value);
			} else if (flag == "--contact-cutoff") {
				options.contactCutoff = std::stod(value);
			} else if (flag == "--method") {
				request.method = value;
				method = true;
			} else if (flag == "--basis") {
				request.basis = value;
				basis = true;
			} else if (flag == "--embedding") {
				request.embedding = value;
			} else if (flag == "--level") {
				request.level = std::stol(value);
			} else {
				return false;
			}
		}
	}
	// The Fortran program's defaults for a frozen-orbital deck.
	if (options.frozenOrbitals && !method) {
		request.method = "hf";
		if (!basis) request.basis = "sto-3g";
	}
	return !request.input.empty();
}

/// The atoms of an xyz file. An unknown element comes out as 0 and an
/// unreadable coordinate as not a number, for the core to refuse.
bool ReadXyz(const std::string & path, std::vector<int> & elements,
			 std::vector<std::array<double, 3>> & positions) {
	std::ifstream file(path);
	std::string line;
	if (!std::getline(file, line)) return false;
	const long atoms = std::strtol(line.c_str(), nullptr, 10);
	if (atoms < 1 || !std::getline(file, line)) return false;
	for (long i = 0; i < atoms; ++i) {
		if (!std::getline(file, line)) return false;
		std::replace(line.begin(), line.end(), ',', ' ');
		std::istringstream fields(line);
		std::string symbol, word;
		fields >> symbol;
		std::array<double, 3> position{};
		for (double & x : position) {
			if (!(fields >> word)) return false;
			char * end = nullptr;
			x = std::strtod(word.c_str(), &end);
			if (end == word.c_str() || *end != '\0') return false;
		}
		elements.push_back(mmp::fragmenter::AtomicNumber(symbol));
		positions.push_back(position);
	}
	return true;
}

const char * RefusalName(mmp::FragmenterRefusal refusal) {
	using R = mmp::FragmenterRefusal;
	switch (refusal) {
		case R::InvalidInput:
			return "InvalidInput";
		case R::InvalidOption:
			return "InvalidOption";
		case R::UnknownElement:
			return "UnknownElement";
		case R::BadCoordinate:
			return "BadCoordinate";
		case R::CoincidentAtoms:
			return "CoincidentAtoms";
		case R::FragmentCountWithSize:
			return "FragmentCountWithSize";
		case R::NoSuchAtom:
			return "NoSuchAtom";
		case R::ConflictingCharges:
			return "ConflictingCharges";
		case R::UnknownCharges:
			return "UnknownCharges";
		case R::ChargeNotGiven:
			return "ChargeNotGiven";
		case R::ChargeMismatch:
			return "ChargeMismatch";
		case R::SingleFragment:
			return "SingleFragment";
		case R::SharedCaps:
			return "SharedCaps";
		case R::ImpossibleMultiplicity:
			return "ImpossibleMultiplicity";
		case R::OddElectrons:
			return "OddElectrons";
	}
	return "?";
}

template <class Values> void WriteList(const char * key, const Values & values, const char * tail) {
	std::cout << key << '[';
	for (std::size_t k = 0; k < values.size(); ++k) {
		std::cout << (k ? ", " : "") << values[k];
	}
	std::cout << ']' << tail << '\n';
}

/// The deck in the layout of frg_output.f90.
void WriteDeck(const Request & request, const mmp::FragmenterResult & result) {
	const mmp::Fragmentation & found = result.fragmentation;
	const std::size_t cuts = found.listedBonds.size();
	std::vector<long> charges, multiplicities;
	long unpaired = 0;
	for (const mmp::Fragment & fragment : found.fragments) {
		charges.push_back(fragment.charge);
		multiplicities.push_back(fragment.multiplicity);
		unpaired += fragment.multiplicity - 1;
	}
	const std::string name = request.input.substr(request.input.find_last_of('/') + 1);

	std::cout << "{\n  \"schema\": {\"name\": \"mqc-frag\", \"version\": \"1.0\"},\n";
	std::cout << "  \"model\": {\"method\": \"" << request.method << '"';
	if (!request.basis.empty()) std::cout << ", \"basis\": \"" << request.basis << '"';
	std::cout << "},\n  \"driver\": \"Energy\",\n  \"molecules\": [{\n";
	std::cout << "    \"xyz\": \"" << name << "\",\n";
	std::cout << "    \"molecular_charge\": " << request.options.totalCharge.value_or(0) << ",\n";
	std::cout << "    \"molecular_multiplicity\": " << 1 + unpaired << ",\n";
	if (cuts > 0) {
		std::cout << "    \"connectivity\": [\n";
		for (std::size_t k = 0; k < cuts; ++k) {
			std::cout << "      [" << found.listedBonds[k].first << ", "
					  << found.listedBonds[k].second << ", 1]" << (k + 1 < cuts ? "," : " ")
					  << '\n';
		}
		std::cout << "    ],\n";
	}
	std::cout << "    \"fragments\": [\n";
	for (std::size_t f = 0; f < found.fragments.size(); ++f) {
		WriteList("      ", found.fragments[f].atoms, f + 1 < found.fragments.size() ? "," : " ");
	}
	std::cout << "    ],\n";
	WriteList("    \"fragment_charges\": ", charges, ",");
	WriteList("    \"fragment_multiplicities\": ", multiplicities, "");
	std::cout << "  }],\n  \"keywords\": {\n    \"fragmentation\": {\n";
	if (request.options.frozenOrbitals) {
		std::cout << "      \"method\": \"fmo\",\n";
		std::cout << "      \"embedding\": \"" << request.embedding << "\",\n";
		if (cuts > 0) {
			std::cout << "      \"bond_breaking\": \"afo\",\n";
			WriteList("      \"detached_atoms\": ", result.detachedAtoms, ",");
		}
	} else {
		std::cout << "      \"method\": \"MBE\",\n";
		if (cuts > 0) std::cout << "      \"bond_breaking\": \"caps\",\n";
	}
	std::cout << "      \"level\": " << request.level << "\n    }\n  }\n}\n";
}

std::string OneDecimal(double value) {
	char text[64];
	std::snprintf(text, sizeof text, "%.1f", value);
	const std::string number = text;
	// gfortran's f0.1 writes no leading zero.
	return number.rfind("0.", 0) == 0 ? number.substr(1) : number;
}

/// The lines of log_summary in frg_output.f90.
void WriteSummary(const mmp::FragmenterResult & result, std::size_t atoms) {
	const mmp::FragmenterReport & report = result.report;
	const mmp::Fragmentation & found = result.fragmentation;
	const long fragments = static_cast<long>(found.fragments.size());
	std::size_t smallest = atoms, largest = 0;
	long charged = 0, chargeSum = 0, notSinglets = 0;
	for (const mmp::Fragment & fragment : found.fragments) {
		smallest = std::min(smallest, fragment.atoms.size());
		largest = std::max(largest, fragment.atoms.size());
		if (fragment.charge != 0) ++charged;
		chargeSum += fragment.charge;
		if (fragment.multiplicity != 1) ++notSinglets;
	}
	std::cout << "atoms: " << atoms << ", bonds: " << report.bondCount
			  << ", molecules: " << report.moleculeCount << '\n';
	std::cout << "cuttable bonds: " << report.cuttableBondCount << '\n';
	std::cout << "fragments: " << fragments << ", atoms per fragment: " << smallest << " to "
			  << largest << ", mean "
			  << OneDecimal(static_cast<double>(atoms) / static_cast<double>(fragments)) << '\n';
	if (report.wantedFragments > 0) {
		std::cout << "size bound found for " << report.wantedFragments
				  << " fragments: " << report.maxAtomsUsed << " atoms\n";
	} else if (report.maxAtomsUsed > 0) {
		std::cout << "size bound: " << report.maxAtomsUsed << " atoms\n";
	}
	if (report.moleculesCut > 0) {
		std::cout << "molecules cut: " << report.moleculesCut << " (" << report.moleculesCutCheapest
				  << " at provably lowest cost)\n";
		std::cout << "bonds cut: " << found.listedBonds.size() << ", total cost "
				  << OneDecimal(static_cast<double>(report.cutCost) / 1000.0) << '\n';
		for (int c = 0; c < mmp::kCutClassCount; ++c) {
			if (report.cutsByClass[c] == 0) continue;
			std::cout << "  " << mmp::CutClassName(static_cast<mmp::CutClass>(c)) << ": "
					  << report.cutsByClass[c] << '\n';
		}
	}
	if (report.oversizedFragments > 0) {
		std::cout << report.oversizedFragments
				  << " fragments exceed the size bound: no allowed cut makes them smaller, or a "
					 "rule on where cuts may meet grew them\n";
	}
	if (report.wantedFragments > 0 && fragments > report.wantedFragments) {
		std::cout << report.wantedFragments << " fragments were asked for but " << fragments
				  << " remain: molecules are grouped only when they touch, and fragments cannot "
					 "outgrow the whole system\n";
	}
	if (report.assumedSinglets > 0) {
		std::cout << report.assumedSinglets
				  << " fragments hold a transition metal or are O2 and were written as singlets; "
					 "state otherwise with --fragment-multiplicity\n";
	}
	if (charged > 0) {
		std::cout << "charged fragments: " << charged << " (sum " << chargeSum << ")\n";
	}
	if (report.chargeByDifference) {
		const long f = *report.chargeByDifference;
		std::cout << "the charge of fragment " << f << " cannot be told from the geometry; "
				  << found.fragments[f].charge
				  << " is what the system charge leaves over when the others add up to "
				  << report.chargeOfTheRest << ", so an error in those lands here\n";
	}
	if (notSinglets > 0) std::cout << notSinglets << " fragments are not singlets\n";
}

} // namespace

int main(int argc, char ** argv) {
	Request request;
	std::vector<int> elements;
	std::vector<std::array<double, 3>> positions;
	try {
		if (!Parse(argc, argv, request)) {
			std::cerr << "usage: fragment_dump <input.xyz> [options]\n";
			return 2;
		}
		if (!ReadXyz(request.input, elements, positions)) {
			std::cout << "refusal: InvalidInput\ncannot read " << request.input << '\n';
			return 3;
		}
		const mmp::FragmenterResult result =
			mmp::FragmentStructure(elements, positions, request.options);
		WriteDeck(request, result);
		std::cout << "--- summary ---\n";
		WriteSummary(result, elements.size());
	} catch (const mmp::FragmenterError & error) {
		std::cout << "refusal: " << RefusalName(error.Refusal()) << '\n' << error.what() << '\n';
		return 3;
	} catch (const std::exception & error) {
		std::cerr << error.what() << '\n';
		return 2;
	}
	return 0;
}
