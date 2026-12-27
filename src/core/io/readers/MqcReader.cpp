/*
 * metalquicha files: the input deck, output_<deck>.json and
 * output_<deck>_optimization.json. The output holds no atoms, so they come
 * from the deck beside it; for a geometry optimization the output belongs to
 * the optimised geometry, which is in the optimization record.
 */

#include "JsonValues.h"
#include "Messages.h"
#include "Prefs.h"
#include "StructuredFormats.h"

#include <algorithm>

namespace mmp::program {

namespace {

/// Deck geometry and optimised geometry further apart in energy than this are
/// from different runs.
const double kSameEnergy = 1.0e-4;
/// A last trajectory frame this close to the final geometry is that geometry.
const double kSameCoordinate = 1.0e-5;

bool HasResult(const Json & object) {
	for (const char * key : {"total_energy", "gradient", "hessian", "vibrational_analysis",
							 "interaction_energy", "levels"})
		if (Member(object, key)) return true;
	return false;
}

bool IsOptimizationRecord(const Json & root) {
	const Json * record = Member(root, "optimization");
	const Json * geometry = record ? Member(*record, "final_geometry") : nullptr;
	return geometry && Member(*geometry, "coordinates");
}

struct Molecule {
	Geometry geometry;
	std::vector<ListedBond> bonds;
	Fragmentation fragments;
	long charge = 0;
	long multiplicity = 1;
};

struct Deck {
	std::vector<Molecule> molecules;
	std::string method; ///< lowercase
	bool optimizes = false;
};

long Integer(const Json & object, const char * key, long fallback) {
	const Json * value = Member(object, key);
	if (!value) return fallback;
	if (!value->is_number_integer()) throw Error(std::string(key) + " is not an integer.");
	return value->get<long>();
}

Geometry DeckGeometry(const Json & molecule, const std::string & directory, bool haveDirectory) {
	const Json * xyz = Member(molecule, "xyz");
	const Json * symbols = Member(molecule, "symbols");
	if (xyz && symbols) throw Error("A molecule gives both xyz and symbols.");
	if (xyz) {
		const std::string name = Text(xyz);
		if (name.empty()) throw Error("A molecule's xyz is not a file name.");
		if (!haveDirectory && !IsAbsolutePath(name))
			throw Error("The deck refers to " + name +
						", but the location of the deck is unknown.");
		const std::string path = ResolvePath(directory, name);
		std::string content;
		if (!ReadTextFile(path, content))
			throw Error("The geometry file the deck names was not found. Looked for: " + path);
		return ParseXyz(content, path).front().geometry;
	}
	const Json * flat = Member(molecule, "geometry");
	if (!symbols || !symbols->is_array() || symbols->empty() || !flat)
		throw Error("A molecule needs either xyz or symbols and geometry.");
	Geometry geometry;
	for (const Json & symbol : *symbols) {
		const int element = ElementNumber(Text(&symbol));
		if (!element) throw Error("Unknown element in symbols: " + symbol.dump());
		geometry.elements.push_back(element);
	}
	RequireSize(*flat, 3 * geometry.Atoms(),
				"geometry of " + std::to_string(geometry.Atoms()) + " atoms");
	const std::optional<std::vector<double>> values = Numbers(*flat);
	if (!values) throw Error("geometry holds something that is not a number.");
	geometry.coordinates = *values;
	return geometry;
}

std::vector<ListedBond> Connectivity(const Json & molecule, std::size_t atoms) {
	std::vector<ListedBond> bonds;
	const Json * list = Member(molecule, "connectivity");
	if (!list) return bonds;
	if (!list->is_array()) throw Error("connectivity is not a list.");
	for (const Json & entry : *list) {
		if (!entry.is_array() || entry.size() != 3 || !entry[0].is_number_integer() ||
			!entry[1].is_number_integer() || !entry[2].is_number_integer())
			throw Error("A connectivity entry is not [i, j, order]: " + entry.dump());
		const long i = entry[0].get<long>(), j = entry[1].get<long>(), order = entry[2].get<long>();
		const long count = static_cast<long>(atoms);
		if (i < 0 || j < 0 || i >= count || j >= count || i == j || order < 1)
			throw Error(Format("The connectivity entry [%ld, %ld, %ld] is not a bond of %ld atoms "
							   "(atoms are counted from 0).",
							   i, j, order, count));
		const BondOrder kind = order == 2   ? BondOrder::kDoubleBond
							   : order == 3 ? BondOrder::kTripleBond
											: BondOrder::kSingleBond;
		bonds.push_back({i, j, kind});
	}
	return bonds;
}

/// One value for each of the fragments from the deck's list `key`. As
/// metalquicha reads it, entry by entry: an entry that is missing or is not an
/// integer leaves the default, and entries beyond the fragments are ignored.
std::vector<long> PerFragment(const Json & molecule, const char * key, std::size_t fragments,
							  long fallback) {
	std::vector<long> values(fragments, fallback);
	const Json * list = Member(molecule, key);
	if (!list || list->is_null()) return values;
	bool complete = list->is_array() && list->size() == fragments;
	for (std::size_t i = 0; list->is_array() && i < std::min(fragments, list->size()); i++) {
		const Json & value = (*list)[i];
		if (value.is_number_integer())
			values[i] = value.get<long>();
		else
			complete = false;
	}
	if (!complete)
		LogMessage("%s does not give one integer for each of the %zu fragments; "
				   "%ld is used where there is none.",
				   key, fragments, fallback);
	return values;
}

/// Whether metalquicha closes the cut bonds of the deck's fragments with
/// hydrogens. The FMO family (fmo, ee-mbe, efmo) never does, and
/// bond_breaking "afo" closes them with a frozen orbital instead. Only these
/// keys are looked at; anything missing or odd leaves the caps on.
bool UsesHydrogenCaps(const Json & root) {
	const Json * keywords = Member(root, "keywords");
	const Json * fragmentation = keywords ? Member(*keywords, "fragmentation") : nullptr;
	if (!fragmentation) return true;
	std::string method = Lowercase(Text(Member(*fragmentation, "method")));
	std::replace(method.begin(), method.end(), '_', '-'); // as mqc reads it
	if (method == "fmo" || method == "efmo" || method == "ee-mbe" || method == "eembe")
		return false;
	return Lowercase(Text(Member(*fragmentation, "bond_breaking"))) != "afo";
}

/// The molecule's fragments as metalquicha reads them (mqc_json_config_reader.f90),
/// and, when it has any, the atom pairs of its connectivity.
Fragmentation Fragments(const Json & molecule, const std::vector<ListedBond> & bonds,
						std::size_t atoms) {
	Fragmentation result;
	const Json * list = Member(molecule, "fragments");
	// metalquicha takes a molecule with no entries here as not fragmented.
	if (!list || list->is_null() || (list->is_array() && list->empty())) return result;
	if (!list->is_array()) throw Error("fragments is not a list of atom lists.");
	const long count = static_cast<long>(atoms);
	const std::vector<long> charges = PerFragment(molecule, "fragment_charges", list->size(), 0);
	const std::vector<long> multiplicities =
		PerFragment(molecule, "fragment_multiplicities", list->size(), 1);
	for (std::size_t i = 0; i < list->size(); i++) {
		const Json & entry = (*list)[i];
		if (!entry.is_array() || entry.empty())
			throw Error(Format("Fragment %zu is not a list of atom indices, or is empty.", i + 1));
		Fragment fragment;
		for (const Json & index : entry) {
			const long atom = index.is_number_integer() ? index.get<long>() : -1;
			if (atom < 0 || atom >= count)
				throw Error(Format("Fragment %zu holds %s, which is not one of %ld atoms "
								   "(atoms are counted from 0).",
								   i + 1, index.dump().c_str(), count));
			fragment.atoms.push_back(atom);
		}
		std::sort(fragment.atoms.begin(), fragment.atoms.end());
		fragment.atoms.erase(std::unique(fragment.atoms.begin(), fragment.atoms.end()),
							 fragment.atoms.end());
		fragment.charge = charges[i];
		fragment.multiplicity = multiplicities[i];
		result.fragments.push_back(std::move(fragment));
	}
	for (const ListedBond & bond : bonds)
		result.listedBonds.emplace_back(std::min(bond.first, bond.second),
										std::max(bond.first, bond.second));
	std::sort(result.listedBonds.begin(), result.listedBonds.end());
	result.listedBonds.erase(std::unique(result.listedBonds.begin(), result.listedBonds.end()),
							 result.listedBonds.end());
	return result;
}

Deck ParseDeck(const Json & root, const std::string & directory, bool haveDirectory) {
	const Json * molecules = Member(root, "molecules");
	if (!molecules || !molecules->is_array() || molecules->empty())
		throw Error("The input deck has no molecules.");
	Deck deck;
	const bool hydrogenCaps = UsesHydrogenCaps(root);
	for (const Json & entry : *molecules) {
		Molecule molecule;
		molecule.geometry = DeckGeometry(entry, directory, haveDirectory);
		molecule.bonds = Connectivity(entry, molecule.geometry.Atoms());
		molecule.fragments = Fragments(entry, molecule.bonds, molecule.geometry.Atoms());
		if (!molecule.fragments.Empty()) molecule.fragments.hydrogenCaps = hydrogenCaps;
		molecule.charge = Integer(entry, "molecular_charge", 0);
		molecule.multiplicity = Integer(entry, "molecular_multiplicity", 1);
		deck.molecules.push_back(std::move(molecule));
	}
	const Json * model = Member(root, "model");
	if (model) deck.method = Lowercase(Text(Member(*model, "method")));
	const std::string driver = Lowercase(Text(Member(root, "driver")));
	deck.optimizes = driver == "optimize" || driver == "optimise";
	return deck;
}

/// One frame for the optimization record, or one per step of its trajectory.
std::vector<FrameRecord> ParseOptimization(const Json & root, const std::string & name) {
	const Json * record = Member(root, "optimization");
	const Json * final = record ? Member(*record, "final_geometry") : nullptr;
	const Json * coordinates = final ? Member(*final, "coordinates") : nullptr;
	if (!coordinates) throw Error(name + " has no optimization.final_geometry.coordinates.");
	const std::string units = Lowercase(Text(Member(*final, "units")));
	if (!units.empty() && units != "angstrom")
		throw Error(name + " gives its geometry in " + units + ".");

	Geometry geometry;
	const Json * numbers = Member(*final, "atomic_numbers");
	const Json * symbols = Member(*final, "symbols");
	if (numbers && numbers->is_array()) {
		for (const Json & number : *numbers) {
			const long element = number.is_number_integer() ? number.get<long>() : 0;
			if (element < 1 || !ElementNumber(std::to_string(element)))
				throw Error(name + " holds an unknown atomic number: " + number.dump());
			geometry.elements.push_back(static_cast<int>(element));
		}
		if (symbols) RequireSize(*symbols, geometry.Atoms(), name + ": symbols");
	} else if (symbols && symbols->is_array()) {
		for (const Json & symbol : *symbols) {
			const int element = ElementNumber(Text(&symbol));
			if (!element) throw Error(name + " holds an unknown element: " + symbol.dump());
			geometry.elements.push_back(element);
		}
	}
	if (geometry.elements.empty()) throw Error(name + " does not name the elements of its atoms.");
	const std::size_t size = 3 * geometry.Atoms();
	auto coordinatesOf = [&](const Json & list, const std::string & what) {
		RequireSize(list, size, name + ": " + what);
		const std::optional<std::vector<double>> values = Numbers(list);
		if (!values) throw Error(name + ": " + what + " holds something that is not a number.");
		return *values;
	};

	FrameRecord last;
	last.geometry = geometry;
	last.geometry.coordinates = coordinatesOf(*coordinates, "final_geometry.coordinates");
	last.energy = Number(Member(*record, "final_energy"));

	std::vector<FrameRecord> frames;
	const Json * trajectory = Member(*record, "trajectory");
	if (trajectory && trajectory->is_array()) {
		for (const Json & step : *trajectory) {
			const Json * positions = Member(step, "coordinates");
			if (!positions) throw Error(name + ": a trajectory step has no coordinates.");
			FrameRecord frame;
			frame.geometry = geometry;
			frame.geometry.coordinates = coordinatesOf(*positions, "trajectory coordinates");
			frame.energy = Number(Member(step, "energy"));
			frames.push_back(std::move(frame));
		}
	}
	const bool ends =
		!frames.empty() &&
		std::equal(last.geometry.coordinates.begin(), last.geometry.coordinates.end(),
				   frames.back().geometry.coordinates.begin(),
				   [](double a, double b) { return std::fabs(a - b) <= kSameCoordinate; });
	if (!ends)
		frames.push_back(std::move(last));
	else if (last.energy)
		frames.back().energy = last.energy;
	return frames;
}

void AddEnergies(const Json & body, const Molecule & molecule, const std::string & method,
				 FrameRecord & frame) {
	frame.energy = Number(Member(body, "total_energy"));
	if (!frame.energy) {
		LogMessage("The output gives no total energy.");
		return;
	}
	const std::optional<double> scf = Number(Member(body, "scf_energy"));
	const bool dft = method == "dft" || method == "ks" || method == "kohn-sham";
	const bool closed = method == "rhf" || (method != "uhf" && molecule.multiplicity == 1);
	const TypeOfEnergy reference = dft      ? TypeOfEnergy::DFTEnergy
								   : closed ? TypeOfEnergy::RHFEnergy
											: TypeOfEnergy::UHFEnergy;
	const bool hartreeFock =
		method == "hf" || method == "rhf" || method == "uhf" || method == "hartree-fock";

	std::optional<TypeOfEnergy> correlated;
	if (method == "mp2" || method == "ri-mp2" || method == "df-mp2")
		correlated = TypeOfEnergy::PT2Energy;
	else if (method == "ccsd" || method == "ri-ccsd" || method == "df-ccsd")
		correlated = TypeOfEnergy::CCSDEnergy;
	else if (method == "ccsd(t)" || method == "ri-ccsd(t)" || method == "df-ccsd(t)")
		correlated = TypeOfEnergy::CCSDPTPEnergy;

	if (correlated) {
		if (scf) frame.typedEnergies.emplace_back(reference, *scf);
		frame.typedEnergies.emplace_back(*correlated, *frame.energy);
	} else if (hartreeFock || dft) {
		frame.typedEnergies.emplace_back(reference, *frame.energy);
	}
}

/**
 * The entries of a section's per-atom list, after checking that they are the
 * atoms of the geometry in order: numbered from 1, with its elements. metalquicha
 * leaves "element" blank when its writer has no element table.
 */
const Json & AtomEntries(const Json & section, const Geometry & geometry, const char * name) {
	const std::string what = name;
	const Json * atoms = Member(section, "atoms");
	if (!atoms) throw Error(what + " has no atoms.");
	RequireSize(*atoms, geometry.Atoms(), what + ".atoms");
	for (std::size_t i = 0; i < geometry.Atoms(); i++) {
		const Json & entry = (*atoms)[i];
		const Json * element = Member(entry, "element");
		const bool blank = !element || (element->is_string() &&
										Text(element).find_first_not_of(' ') == std::string::npos);
		if (Number(Member(entry, "atom")) != static_cast<double>(i + 1) ||
			(!blank && ElementNumber(Text(element)) != geometry.elements[i]))
			throw Error(Format("Entry %zu of %s.atoms is not atom %zu of the molecule.", i + 1,
							   what.c_str(), i + 1));
	}
	return *atoms;
}

/// The isotropic shieldings and anisotropies; the tensors are not kept.
void AddShieldings(const Json & body, FrameRecord & frame) {
	const Json * section = Member(body, "nmr_shielding");
	if (!section) return;
	const std::string units = Text(Member(*section, "units"));
	if (!units.empty() && Lowercase(units) != "ppm")
		throw Error("nmr_shielding is in " + units + ", not ppm.");
	std::vector<NmrShielding> shieldings;
	for (const Json & entry : AtomEntries(*section, frame.geometry, "nmr_shielding")) {
		const std::optional<double> isotropic = Number(Member(entry, "isotropic"));
		const std::optional<double> anisotropy = Number(Member(entry, "anisotropy"));
		if (!isotropic || !anisotropy) {
			LogMessage("The NMR shieldings hold values that are not numbers and were skipped.");
			return;
		}
		shieldings.push_back({*isotropic, *anisotropy});
	}
	frame.spectra.shieldings = std::move(shieldings);
}

void AddCouplings(const Json & body, FrameRecord & frame) {
	const Json * section = Member(body, "spin_spin_coupling");
	if (!section) return;
	std::vector<std::string> isotopes;
	for (const Json & entry : AtomEntries(*section, frame.geometry, "spin_spin_coupling"))
		isotopes.push_back(Text(Member(entry, "isotope")));
	const Json * rows = Member(*section, "j_hz");
	if (!rows) throw Error("spin_spin_coupling has no j_hz.");
	const std::size_t atoms = frame.geometry.Atoms();
	auto couplings = Matrix(*rows, atoms, atoms, "j_hz (for " + std::to_string(atoms) + " atoms)");
	if (!couplings) {
		LogMessage("The spin-spin couplings hold values that are not numbers and were skipped.");
		return;
	}
	frame.spectra.couplings = std::move(*couplings);
	frame.spectra.isotopes = std::move(isotopes);
}

/// The spin_orbit levels of the section are not read.
void AddExcitedStates(const Json & body, FrameRecord & frame) {
	const Json * section = Member(body, "excited_states");
	const Json * states = section ? Member(*section, "states") : nullptr;
	if (!states) return;
	if (!states->is_array()) throw Error("excited_states.states is not a list.");
	if (const std::optional<double> stated = Number(Member(*section, "n_states")))
		if (*stated != static_cast<double>(states->size()))
			throw Error(Format("n_states is %.0f but excited_states has %zu states.", *stated,
							   states->size()));
	long number = 0;
	for (const Json & entry : *states) {
		number++;
		const std::optional<double> energy = Number(Member(entry, "excitation_energy_ev"));
		const std::optional<double> strength = Number(Member(entry, "oscillator_strength"));
		if (!energy || !strength) {
			LogMessage("Excited state %ld has no numeric energy and strength and was skipped.",
					   number);
			continue;
		}
		frame.spectra.states.push_back({number, *energy, *strength, Text(Member(entry, "spin"))});
	}
}

/// What the output says about one molecule, at the geometry already in frame.
void AddResults(const Json & body, const Molecule & molecule, const std::string & method,
				const WinPrefs & prefs, FrameRecord & frame) {
	AddEnergies(body, molecule, method, frame);
	AddGradient(body, frame);
	AddVibrations(Member(body, "hessian"), Member(body, "vibrational_analysis"), prefs, frame);
	AddShieldings(body, frame);
	AddCouplings(body, frame);
	AddExcitedStates(body, frame);
}

/**
 * An optimization record holds no fragments. When the deck it is named after
 * (output_<deck>[_molecule_<n>]_optimization.json) is beside it, has fragments
 * and describes the same elements, its frames get them. Anything wrong with
 * that deck is logged and the record is read without them.
 */
void AddDeckFragments(const std::string & sourcePath, std::vector<FrameRecord> & frames) {
	const std::string prefix = "output_", suffix = "_optimization.json";
	std::string name = FileNameOf(sourcePath);
	if (frames.empty() || name.size() <= prefix.size() + suffix.size() ||
		name.compare(0, prefix.size(), prefix) != 0 ||
		name.compare(name.size() - suffix.size(), suffix.size(), suffix) != 0)
		return;
	name = name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
	std::size_t index = 0;
	const std::size_t at = name.rfind("_molecule_");
	if (at != std::string::npos) {
		const std::string digits = name.substr(at + 10);
		if (!digits.empty() && digits.size() < 9 &&
			digits.find_first_not_of("0123456789") == std::string::npos && std::stol(digits) > 0) {
			index = static_cast<std::size_t>(std::stol(digits)) - 1;
			name.resize(at);
		}
	}
	const std::string directory = DirectoryOf(sourcePath);
	const std::string deckPath = directory + name + ".json";
	std::string content;
	if (!ReadTextFile(deckPath, content)) return;
	try {
		const Deck deck = ParseDeck(ParseJson(content, deckPath), directory, true);
		if (index >= deck.molecules.size()) return;
		const Molecule & molecule = deck.molecules[index];
		if (molecule.fragments.Empty() ||
			molecule.geometry.elements != frames.front().geometry.elements)
			return;
		for (FrameRecord & frame : frames) {
			frame.bonds = molecule.bonds;
			frame.fragments = molecule.fragments;
		}
	} catch (const std::exception & e) {
		LogMessage("The fragments of %s were not read: %s", deckPath.c_str(), e.what());
	}
}

/// The deck's basename, which is the output's one key, and the output's molecules.
Document ReadOutput(const Json & root, const std::string & sourcePath, const WinPrefs & prefs) {
	if (!root.is_object() || root.size() != 1 || !root.begin()->is_object())
		throw Error("This is not a metalquicha output.");
	const std::string name = root.begin().key();
	const Json & body = *root.begin();
	if (name.empty() || name.find_first_of("/\\") != std::string::npos)
		throw Error("The output is not named after an input deck: \"" + name + "\"");
	if (sourcePath.empty())
		throw Error("The atoms of this output are in " + name +
					".json, but the location of the output is unknown.");
	const std::string directory = DirectoryOf(sourcePath);
	const std::string deckPath = directory + name + ".json";
	std::string content;
	if (!ReadTextFile(deckPath, content))
		throw Error(
			"A metalquicha output holds no atoms; they are read from its input deck, which was "
			"not found. Looked for: " +
			deckPath);
	const Deck deck = ParseDeck(ParseJson(content, deckPath), directory, true);

	const std::size_t count = deck.molecules.size();
	std::size_t results = 0;
	for (const auto & item : body.items())
		if (item.key().rfind("molecule_", 0) == 0) results++;
	if (results != (count > 1 ? count : 0))
		throw Error(Format("The deck %s has %zu molecules but the output has results for %zu.",
						   deckPath.c_str(), count, results ? results : std::size_t(1)));

	Document document;
	for (std::size_t i = 0; i < count; i++) {
		const Molecule & molecule = deck.molecules[i];
		const std::string key = "molecule_" + std::to_string(i + 1);
		const Json * part = count > 1 ? Member(body, key.c_str()) : &body;
		if (!part) throw Error("The output has no results for " + key + ".");

		FrameRecord frame;
		frame.geometry = molecule.geometry;
		frame.bonds = molecule.bonds;
		frame.fragments = molecule.fragments;
		if (deck.optimizes) {
			const std::string record =
				directory + "output_" + name + (count > 1 ? "_" + key : "") + "_optimization.json";
			std::string optimization;
			if (!ReadTextFile(record, optimization))
				throw Error(
					"This output belongs to the optimised geometry, which the deck does not hold. "
					"The optimization record was not found. Looked for: " +
					record);
			FrameRecord last = ParseOptimization(ParseJson(optimization, record), record).back();
			if (last.geometry.elements != molecule.geometry.elements)
				throw Error(Format("%s has %zu atoms that do not match the %zu of the deck.",
								   record.c_str(), last.geometry.Atoms(),
								   molecule.geometry.Atoms()));
			const std::optional<double> total = Number(Member(*part, "total_energy"));
			if (total && last.energy && std::fabs(*total - *last.energy) > kSameEnergy)
				throw Error(Format("%s ends at %.8f hartree but the output has %.8f: they are from "
								   "different runs.",
								   record.c_str(), *last.energy, *total));
			frame.geometry = std::move(last.geometry);
		}
		AddResults(*part, molecule, deck.method, prefs, frame);
		document.frames.push_back(std::move(frame));
	}
	document.charge = deck.molecules.front().charge;
	document.multiplicity = deck.molecules.front().multiplicity;
	return document;
}

} // namespace

TextFileType ClassifyJson(const std::string & text) {
	const Json root = Json::parse(text, nullptr, false);
	if (root.is_discarded()) {
		// A damaged result is still one, so that the error can be shown.
		if (text.find('"' + std::string(kGamessResultsName) + '"') != std::string::npos)
			return kGamessResultsType;
		const bool terco = text.find("\"program\"") != std::string::npos &&
						   text.find("\"terco\"") != std::string::npos;
		return terco ? kTercoOutputType : kUnknown;
	}
	if (!root.is_object()) return kUnknown;
	if (IsGamessResults(root)) return kGamessResultsType;
	if (Text(Member(root, "program")) == "terco") return kTercoOutputType;
	const Json * molecules = Member(root, "molecules");
	if (molecules && molecules->is_array() && !molecules->empty() &&
		(Member(root, "model") || Member(root, "driver")))
		return kMqcInputType;
	if (IsOptimizationRecord(root)) return kMqcOptimizationType;
	if (root.size() == 1) {
		const Json & body = *root.begin();
		const Json * first = Member(body, "molecule_1");
		if (HasResult(body) || (first && HasResult(*first))) return kMqcOutputType;
	}
	return kUnknown;
}

Document ReadMqc(const std::string & text, TextFileType type, const std::string & sourcePath,
				 const WinPrefs & prefs) {
	const Json root = ParseJson(text, "The file");
	if (type == kMqcOutputType) return ReadOutput(root, sourcePath, prefs);
	Document document;
	if (type == kMqcOptimizationType) {
		document.frames = ParseOptimization(root, "The optimization record");
		AddDeckFragments(sourcePath, document.frames);
		return document;
	}
	const Deck deck = ParseDeck(root, DirectoryOf(sourcePath), !sourcePath.empty());
	for (const Molecule & molecule : deck.molecules) {
		FrameRecord frame;
		frame.geometry = molecule.geometry;
		frame.bonds = molecule.bonds;
		frame.fragments = molecule.fragments;
		document.frames.push_back(std::move(frame));
	}
	document.charge = deck.molecules.front().charge;
	document.multiplicity = deck.molecules.front().multiplicity;
	return document;
}

} // namespace mmp::program
