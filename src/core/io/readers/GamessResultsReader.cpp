/*
 * The results file GAMESS writes beside its log (JOB.results.json, format name
 * "gamess-results"). It holds everything in one file: the atoms, one entry per
 * geometry, and the basis set, orbitals and normal modes of the geometry each
 * names. Keys this reader does not know are ignored; a format version it does
 * not know is refused, because a new version changes what an existing key means.
 */

#include "Globals.h"
#include "JsonValues.h"
#include "Messages.h"
#include "Prefs.h"
#include "StructuredFormats.h"

#include <algorithm>
#include <array>
#include <numeric>
#include <string_view>

namespace mmp::program {

namespace {

constexpr long kKnownVersion = 1;
constexpr double kEvPerHartree = 27.211386245988; // CODATA 2018
/// What the atoms of the core use for a centre without an element, as the log reader does.
constexpr int kDummyAtom = 115;
/// Occupations this close to a whole number are whole.
constexpr double kWholeOccupation = 1.0e-6;

long RequiredInteger(const Json & object, const char * key, std::string_view where) {
	const Json * value = Member(object, key);
	if (!value || !value->is_number_integer())
		throw Error(std::string(where) + " has no integer \"" + key + "\".");
	return value->get<long>();
}

const Json & RequiredList(const Json & object, const char * key, std::string_view where) {
	const Json * value = Member(object, key);
	if (!value || !value->is_array())
		throw Error(std::string(where) + " has no list \"" + key + "\".");
	return *value;
}

/// The list under key, which must have size entries; empty if it is absent or
/// holds something that is not a number.
std::vector<double> OptionalNumbers(const Json & object, const char * key, std::size_t size) {
	const Json * list = Member(object, key);
	if (!list || list->is_null()) return {};
	RequireSize(*list, size, key);
	std::optional<std::vector<double>> values = Numbers(*list);
	if (!values) {
		LogMessage("%s holds values that are not numbers and was skipped.", key);
		return {};
	}
	return std::move(*values);
}

std::vector<std::string> OptionalTexts(const Json & object, const char * key, std::size_t size) {
	const Json * list = Member(object, key);
	if (!list || list->is_null()) return {};
	RequireSize(*list, size, key);
	std::vector<std::string> result;
	for (const Json & item : *list) result.push_back(Text(&item));
	return result;
}

void CheckUnit(const Json & root, const char * quantity, const char * expected) {
	const Json * units = Member(root, "units");
	const std::string unit = units ? Lowercase(Text(Member(*units, quantity))) : std::string();
	if (!unit.empty() && unit != expected)
		throw Error(std::string("The file gives its ") + quantity + " in " + unit + ", not " +
					expected + ".");
}

void CheckFormat(const Json & root) {
	const Json * format = Member(root, "format");
	const long version = RequiredInteger(format ? *format : root, "version", "The results format");
	if (version != kKnownVersion)
		throw Error(Format("The file has version %ld of the GAMESS results format; this program "
						   "reads version %ld.",
						   version, kKnownVersion));
	CheckUnit(root, "energy", "hartree");
	CheckUnit(root, "length", "bohr");
}

/// The atoms, whose elements every point shares.
struct Atoms {
	std::vector<int> elements;
	std::vector<long> nuclearCharges; ///< less than the atomic number under a core potential
};

Atoms ReadAtoms(const Json & molecule) {
	Atoms result;
	for (const Json & atom : RequiredList(molecule, "atoms", "molecule")) {
		const std::string where = Format("Atom %zu", result.elements.size() + 1);
		const long element = RequiredInteger(atom, "atomic_number", where);
		if (element < 0 || (element > 0 && !ElementNumber(std::to_string(element))))
			throw Error(Format("%s has the unknown atomic number %ld.", where.c_str(), element));
		result.elements.push_back(element == 0 ? kDummyAtom : static_cast<int>(element));
		const std::optional<double> charge = Number(Member(atom, "nuclear_charge"));
		result.nuclearCharges.push_back(charge ? std::lround(*charge) : element);
	}
	return result;
}

/// The effective fragments (EFP) of a run, whose atoms are not among those of the molecule.
struct EffectiveFragments {
	std::vector<std::string> names;
	std::vector<int> elements;   ///< of the atoms of all fragments in turn
	std::vector<long> fragments; ///< the fragment of each of these atoms, from 1
};

EffectiveFragments ReadEffectiveFragments(const Json & molecule) {
	EffectiveFragments result;
	const Json * list = Member(molecule, "effective_fragments");
	if (!list || list->is_null()) return result;
	if (!list->is_array()) throw Error("effective_fragments is not a list.");
	for (const Json & fragment : *list) {
		result.names.push_back(Text(Member(fragment, "name")));
		const long number = static_cast<long>(result.names.size());
		const std::string where = Format("Effective fragment %ld", number);
		for (const Json & atom : RequiredList(fragment, "atoms", where)) {
			const long charge = std::lround(Number(Member(atom, "nuclear_charge")).value_or(0.0));
			const bool known = charge > 0 && ElementNumber(std::to_string(charge)) > 0;
			result.elements.push_back(known ? static_cast<int>(charge) : kDummyAtom);
			result.fragments.push_back(number);
		}
	}
	return result;
}

/// The fragments of a fragment molecular orbital (FMO) run.
Fragmentation ReadFragments(const Json & molecule, std::size_t atoms) {
	Fragmentation result;
	const Json * list = Member(molecule, "fragments");
	if (!list || list->is_null()) return result;
	if (!list->is_array()) throw Error("fragments is not a list.");
	for (const Json & entry : *list) {
		const std::string where = Format("Fragment %zu", result.fragments.size() + 1);
		Fragment fragment;
		if (Member(entry, "charge")) fragment.charge = RequiredInteger(entry, "charge", where);
		if (Member(entry, "multiplicity"))
			fragment.multiplicity = RequiredInteger(entry, "multiplicity", where);
		for (const Json & atom : RequiredList(entry, "atoms", where)) {
			const long number = atom.is_number_integer() ? atom.get<long>() : 0;
			if (number < 1 || number > static_cast<long>(atoms))
				throw Error(where + " has an atom that is not in the molecule.");
			fragment.atoms.push_back(number - 1);
		}
		std::sort(fragment.atoms.begin(), fragment.atoms.end());
		fragment.atoms.erase(std::unique(fragment.atoms.begin(), fragment.atoms.end()),
							 fragment.atoms.end());
		if (fragment.atoms.empty()) throw Error(where + " has no atoms.");
		result.fragments.push_back(std::move(fragment));
	}
	return result;
}

/// The geometries of the run. GAMESS numbers them together with those it displaced for
/// numerical derivatives, which are not read, so the numbers can have gaps.
struct Points {
	std::vector<FrameRecord> frames;
	std::vector<long> numbers; ///< one per frame
	/// One per frame: bohr, 3 for each atom of an effective fragment; empty without them.
	std::vector<std::vector<double>> effectiveFragments;

	/// The frame a section belongs to: the last one unless the section says. NULL, with the
	/// reason logged, when that point is not one of the frames.
	FrameRecord * Of(const Json & section, const std::string & where) {
		if (!Member(section, "point")) return &frames.back();
		const long number = RequiredInteger(section, "point", where);
		const auto at = std::find(numbers.begin(), numbers.end(), number);
		if (at != numbers.end()) return &frames[static_cast<std::size_t>(at - numbers.begin())];
		LogMessage("%s belong to point %ld, which is not a step of the run, and were skipped.",
				   where.c_str(), number);
		return nullptr;
	}
};

std::optional<TypeOfEnergy> ReferenceEnergy(const std::string & scfType, bool dft) {
	if (dft) return TypeOfEnergy::DFTEnergy;
	if (scfType == "rhf") return TypeOfEnergy::RHFEnergy;
	if (scfType == "uhf") return TypeOfEnergy::UHFEnergy;
	if (scfType == "rohf") return TypeOfEnergy::ROHFEnergy;
	if (scfType == "gvb") return TypeOfEnergy::GVBEnergy;
	if (scfType == "mcscf") return TypeOfEnergy::MCSCFEnergy;
	return std::nullopt;
}

void AddEnergies(const Json & point, const RunOptions & run, FrameRecord & frame) {
	const Json * scf = Member(point, "scf");
	const std::optional<double> reference = scf ? Number(Member(*scf, "energy")) : std::nullopt;
	if (reference) {
		const auto type = ReferenceEnergy(Lowercase(run.scfType), !run.functional.empty());
		if (type) frame.typedEnergies.emplace_back(*type, *reference);
	}
	if (const Json * methods = Member(point, "method_energies")) {
		constexpr std::pair<const char *, TypeOfEnergy> kCorrelated[] = {
			{"mp2", TypeOfEnergy::PT2Energy},   {"mbpt(2)", TypeOfEnergy::PT2Energy},
			{"ccsd", TypeOfEnergy::CCSDEnergy}, {"ccsd(t)", TypeOfEnergy::CCSDPTPEnergy},
			{"ci", TypeOfEnergy::CIEnergy},
		};
		for (const auto & [key, type] : kCorrelated)
			if (const auto value = Number(Member(*methods, key)))
				frame.typedEnergies.emplace_back(type, *value);
	}
	frame.energy = Number(Member(point, "energy"));
	if (!frame.energy) frame.energy = reference;
}

std::string SpinName(const Json & state) {
	const std::optional<double> multiplicity = Number(Member(state, "multiplicity"));
	constexpr const char * kNames[] = {"singlet", "doublet", "triplet",
									   "quartet", "quintet", "sextet"};
	const long index = multiplicity ? std::lround(*multiplicity) - 1 : -1;
	return index >= 0 && index < static_cast<long>(std::size(kNames)) ? kNames[index] : "";
}

/// The states with an oscillator strength. The others (the roots of an MCSCF, say) are
/// no lines of a spectrum.
void AddExcitedStates(const Json & point, FrameRecord & frame) {
	const Json * states = Member(point, "states");
	if (!states || states->is_null()) return;
	if (!states->is_array()) throw Error("The states of a point are not a list.");
	long count = 0;
	for (const Json & state : *states) {
		count++;
		const std::optional<double> energy = Number(Member(state, "excitation_energy"));
		const std::optional<double> strength = Number(Member(state, "oscillator_strength"));
		if (!energy || !strength || *energy <= 0.0) continue;
		const std::optional<double> number = Number(Member(state, "number"));
		frame.spectra.states.push_back({number ? std::lround(*number) : count,
										*energy * kEvPerHartree, *strength, SpinName(state)});
	}
}

/// The size of the gradient along internal coordinates, which a search goes by, stands in
/// for that of a Cartesian one the file does not have.
void AddGradientOf(const Json & point, FrameRecord & frame) {
	for (const char * key : {"gradient", "internal_gradient"}) {
		const Json * gradient = Member(point, key);
		if (!gradient) continue;
		if (!frame.gradientMaximum) frame.gradientMaximum = Number(Member(*gradient, "maximum"));
		if (!frame.gradientRms) frame.gradientRms = Number(Member(*gradient, "rms"));
	}
	const Json * gradient = Member(point, "gradient");
	const Json * rows = gradient ? Member(*gradient, "values") : nullptr;
	if (!rows || rows->is_null()) return;
	const auto values = Matrix(*rows, frame.geometry.Atoms(), 3, "The gradient");
	if (values)
		frame.gradient = *values;
	else
		LogMessage("The gradient holds values that are not numbers and was skipped.");
}

/// The atoms at the coordinates given in object.
FrameRecord Placed(const Atoms & atoms, const Json & object, const std::string & where) {
	const Json * rows = Member(object, "coordinates");
	if (!rows) throw Error(where + " are missing.");
	auto coordinates = Matrix(*rows, atoms.elements.size(), 3, where);
	if (!coordinates) throw Error(where + " hold values that are not numbers.");
	for (double & value : *coordinates) value *= kBohr2AngConversion;
	FrameRecord frame;
	frame.geometry.elements = atoms.elements;
	frame.geometry.coordinates = std::move(*coordinates);
	return frame;
}

std::vector<double> EffectiveFragmentCoordinates(const Json & object, std::size_t atoms,
												 const std::string & where) {
	const Json * rows = Member(object, "effective_fragment_coordinates");
	if (atoms == 0 || !rows || rows->is_null()) return {};
	const auto coordinates = Matrix(*rows, atoms, 3, where);
	if (!coordinates) throw Error(where + " hold values that are not numbers.");
	return *coordinates;
}

/// Puts the atoms of the effective fragments behind the others. What the file gives per
/// atom covers only the others, so vectors are left out, as from a log.
void AddEffectiveFragments(const EffectiveFragments & from, Points & points) {
	for (std::size_t i = 0; i < points.frames.size(); i++) {
		const std::vector<double> & coordinates = points.effectiveFragments[i];
		if (coordinates.empty()) continue;
		FrameRecord & frame = points.frames[i];
		Geometry & geometry = frame.geometry;
		geometry.elements.insert(geometry.elements.end(), from.elements.begin(),
								 from.elements.end());
		for (double value : coordinates)
			geometry.coordinates.push_back(value * kBohr2AngConversion);
		frame.effectiveFragments = from.fragments;
		frame.gradient.clear();
		if (frame.vibrations) {
			LogMessage("Normal modes skipped: they do not cover the effective fragments.");
			frame.vibrations.reset();
		}
	}
}

Points ReadPoints(const Json & root, const Json & molecule, const Atoms & atoms,
				  std::size_t effectiveAtoms, const RunOptions & run) {
	Points result;
	const Json * points = Member(root, "points");
	if (points && !points->is_null()) {
		if (!points->is_array()) throw Error("points is not a list.");
		for (const Json & point : *points) {
			const std::string where = Format("Point %zu", result.frames.size() + 1);
			result.numbers.push_back(RequiredInteger(point, "number", where));
			FrameRecord frame = Placed(atoms, point, where + ": coordinates");
			AddEnergies(point, run, frame);
			AddGradientOf(point, frame);
			AddExcitedStates(point, frame);
			result.frames.push_back(std::move(frame));
			result.effectiveFragments.push_back(EffectiveFragmentCoordinates(
				point, effectiveAtoms, where + ": effective_fragment_coordinates"));
		}
	}
	// A run that computed no geometry of its own still has the one it started from.
	if (result.frames.empty()) {
		result.frames.push_back(Placed(atoms, molecule, "The starting coordinates"));
		result.numbers.push_back(0);
		result.effectiveFragments.push_back(EffectiveFragmentCoordinates(
			molecule, effectiveAtoms, "The starting effective_fragment_coordinates"));
	}
	return result;
}

/* The order the core keeps the Cartesian functions of a shell in (BasisShell::GetLabel),
 * as powers of x, y and z.
 */
using Powers = std::array<int, 3>;

std::vector<Powers> CorePowers(int l) {
	static const std::vector<const char *> kFunctions[] = {
		{""},
		{"x", "y", "z"},
		{"xx", "yy", "zz", "xy", "xz", "yz"},
		{"xxx", "yyy", "zzz", "xxy", "xxz", "xyy", "yyz", "xzz", "yzz", "xyz"},
		{"xxxx", "yyyy", "zzzz", "xxxy", "xxxz", "xyyy", "yyyz", "xzzz", "yzzz", "xxyy", "xxzz",
		 "yyzz", "xxyz", "xyyz", "xyzz"},
		{"xxxxx", "yyyyy", "zzzzz", "xxxxy", "xxxxz", "xyyyy", "yyyyz",
		 "xzzzz", "yzzzz", "xxxyy", "xxxzz", "xxyyy", "yyyzz", "xxzzz",
		 "yyzzz", "xxxyz", "xyyyz", "xyzzz", "xxyyz", "xxyzz", "xyyzz"},
		{"xxxxxx", "yyyyyy", "zzzzzz", "xxxxxy", "xxxxxz", "xyyyyy", "yyyyyz",
		 "xzzzzz", "yzzzzz", "xxxxyy", "xxxxzz", "xxyyyy", "yyyyzz", "xxzzzz",
		 "yyzzzz", "xxxxyz", "xyyyyz", "xyzzzz", "xxxyyy", "xxxzzz", "yyyzzz",
		 "xxxyyz", "xxxyzz", "xxyyyz", "xyyyzz", "xxyzzz", "xyyzzz", "xxyyzz"}};
	std::vector<Powers> result;
	for (const std::string function : kFunctions[l]) {
		Powers powers{};
		for (char axis : function) powers[static_cast<std::size_t>(axis - 'x')]++;
		result.push_back(powers);
	}
	return result;
}

/// For each function of the core's order, where the file has it. Throws unless the file's
/// function_order names every function of the shell once.
std::vector<std::size_t> FunctionOrder(const Json & basis, const std::string & letter, int l) {
	if (l == 0) return {0};
	const Json * orders = Member(basis, "function_order");
	const std::string where = "The function_order of the " + letter + " shells";
	const Json * names = orders ? Member(*orders, letter.c_str()) : nullptr;
	if (!names) throw Error(where + " is missing.");
	const std::vector<Powers> wanted = CorePowers(l);
	RequireSize(*names, wanted.size(), where);
	std::vector<Powers> given;
	for (const Json & name : *names) {
		const std::string function = Lowercase(Text(&name));
		Powers powers{};
		for (char axis : function) {
			if (axis < 'x' || axis > 'z')
				throw Error(where + " holds " + name.dump() + ", not a product of x, y and z.");
			powers[static_cast<std::size_t>(axis - 'x')]++;
		}
		given.push_back(powers);
	}
	std::vector<std::size_t> result;
	for (const Powers & powers : wanted) {
		const auto at = std::find(given.begin(), given.end(), powers);
		if (at == given.end()) throw Error(where + " does not name every function once.");
		result.push_back(static_cast<std::size_t>(at - given.begin()));
	}
	return result;
}

struct Basis {
	BasisRecord record;
	/// For each function of record, its place in the orbital coefficients of the file.
	std::vector<std::size_t> functions;
};

/// Nothing, with the reason logged, for a basis set the core has no functions for.
std::optional<Basis> ReadBasis(const Json & section, const Atoms & atoms) {
	const std::string kind = Lowercase(Text(Member(section, "function_type")));
	if (kind != "cartesian") {
		LogMessage("The basis set and orbitals were skipped: only Cartesian functions are read, "
				   "not \"%s\".",
				   kind.c_str());
		return std::nullopt;
	}
	const std::string letters = "spdfghi";
	std::array<std::vector<std::size_t>, 7> orders; // read when a shell needs it
	auto order = [&](int l) -> const std::vector<std::size_t> & {
		std::vector<std::size_t> & known = orders[static_cast<std::size_t>(l)];
		if (known.empty())
			known = FunctionOrder(section, letters.substr(static_cast<std::size_t>(l), 1), l);
		return known;
	};

	std::vector<ShellRecord> shells;
	std::vector<std::vector<std::size_t>> places; // the file's functions of each shell
	std::size_t offset = 0;
	for (const Json & entry : RequiredList(section, "shells", "basis")) {
		const std::string where = Format("Shell %zu", shells.size() + 1);
		ShellRecord shell;
		shell.atom = RequiredInteger(entry, "atom", where) - 1;
		if (shell.atom < 0 || shell.atom >= static_cast<long>(atoms.elements.size()))
			throw Error(where + " is on an atom the molecule does not have.");
		const std::string type = Lowercase(Text(Member(entry, "type")));
		const std::size_t letter = type.size() == 1 ? letters.find(type) : std::string::npos;
		shell.sp = type == "sp" || type == "l";
		if (!shell.sp && letter == std::string::npos) {
			LogMessage("The basis set and orbitals were skipped: shells of type \"%s\" are not "
					   "supported.",
					   type.c_str());
			return std::nullopt;
		}
		shell.l = shell.sp ? 1 : static_cast<int>(letter);
		const std::size_t primitives = RequiredList(entry, "exponents", where).size();
		shell.exponents = OptionalNumbers(entry, "exponents", primitives);
		shell.coefficients = OptionalNumbers(entry, "coefficients", primitives);
		if (shell.sp) shell.pCoefficients = OptionalNumbers(entry, "p_coefficients", primitives);
		if (shell.exponents.empty() || shell.coefficients.empty() ||
			(shell.sp && shell.pCoefficients.empty()))
			throw Error(where + " lacks its exponents or coefficients.");

		std::vector<std::size_t> functions;
		if (shell.sp) functions.push_back(offset++);
		const std::vector<std::size_t> & within = order(shell.l);
		for (std::size_t place : within) functions.push_back(offset + place);
		offset += within.size();
		places.push_back(std::move(functions));
		shells.push_back(std::move(shell));
	}
	if (shells.empty()) return std::nullopt;

	// The core keeps the shells of an atom together, the atoms in order.
	std::vector<std::size_t> sorted(shells.size());
	std::iota(sorted.begin(), sorted.end(), std::size_t(0));
	std::stable_sort(sorted.begin(), sorted.end(), [&shells](std::size_t a, std::size_t b) {
		return shells[a].atom < shells[b].atom;
	});
	Basis result;
	result.record.nuclearCharges = atoms.nuclearCharges;
	for (std::size_t shell : sorted) {
		result.record.shells.push_back(std::move(shells[shell]));
		result.functions.insert(result.functions.end(), places[shell].begin(), places[shell].end());
	}
	return result;
}

SpinOrbitals ReadSpin(const Json & section, const Basis & basis, const std::string & where) {
	const Json & rows = RequiredList(section, "coefficients", where);
	const std::size_t functions = basis.functions.size();
	const auto coefficients = Matrix(rows, rows.size(), functions, where + ": coefficients");
	if (!coefficients) throw Error(where + " hold coefficients that are not numbers.");
	SpinOrbitals result;
	result.count = rows.size();
	result.coefficients.reserve(coefficients->size());
	for (std::size_t orbital = 0; orbital < result.count; orbital++)
		for (std::size_t place : basis.functions)
			result.coefficients.push_back((*coefficients)[orbital * functions + place]);
	result.energies = OptionalNumbers(section, "energies", result.count);
	result.occupations = OptionalNumbers(section, "occupations", result.count);
	result.symmetries = OptionalTexts(section, "symmetries", result.count);
	return result;
}

/// How many leading orbitals hold value electrons or more, if all the others hold fewer
/// and every occupation is whole.
std::optional<long> LeadingOccupied(const std::vector<double> & occupations, double value) {
	long count = 0;
	bool ended = false;
	for (double occupation : occupations) {
		if (std::fabs(occupation - std::round(occupation)) > kWholeOccupation) return std::nullopt;
		if (occupation > value - 0.5) {
			if (ended) return std::nullopt;
			count++;
		} else {
			ended = true;
		}
	}
	return count;
}

/// The orbitals up to the last one that is not empty.
long UpToLastOccupied(const std::vector<double> & occupations) {
	const auto last = std::find_if(occupations.rbegin(), occupations.rend(), [](double value) {
		return std::fabs(value) > kWholeOccupation;
	});
	return static_cast<long>(occupations.rend() - last);
}

/// How many electrons of each spin the run had; 0 when the file does not say.
struct Electrons {
	std::size_t alpha = 0;
	std::size_t beta = 0;
};

/// Localized orbitals have no occupations of their own. When a set holds one for every
/// electron pair, or for every electron of each spin, all of them are full.
void FillLocalized(OrbitalSetRecord & set, const Electrons & electrons) {
	const bool pairs = set.wavefunction == TypeOfWavefunction::RHF && set.beta.count == 0 &&
					   electrons.alpha == electrons.beta;
	const bool spins =
		set.wavefunction == TypeOfWavefunction::UHF && set.beta.count == electrons.beta;
	if (set.alpha.count != electrons.alpha || !(pairs || spins)) return;
	set.alpha.occupied = static_cast<long>(set.alpha.count);
	set.beta.occupied = static_cast<long>(set.beta.count);
}

/**
 * The orbitals of a Hartree-Fock or Kohn-Sham wavefunction filled from the bottom keep only
 * how many are occupied, as the core does for a log. Any others keep the occupation of each.
 */
void CountOccupied(OrbitalSetRecord & set) {
	SpinOrbitals & alpha = set.alpha;
	SpinOrbitals & beta = set.beta;
	const bool lacksBeta = set.wavefunction == TypeOfWavefunction::UHF &&
						   set.type != TypeOfOrbital::NaturalOrbital && beta.count == 0;
	if (alpha.occupations.empty() || lacksBeta || (beta.count > 0 && beta.occupations.empty())) {
		// Without the occupations of both spins there is no density.
		alpha.occupations.clear();
		beta.occupations.clear();
		return;
	}
	std::optional<long> alphaCount, betaCount;
	if (set.wavefunction == TypeOfWavefunction::UHF && beta.count > 0) {
		alphaCount = LeadingOccupied(alpha.occupations, 1.0);
		betaCount = LeadingOccupied(beta.occupations, 1.0);
	} else if (set.wavefunction == TypeOfWavefunction::RHF) {
		alphaCount = LeadingOccupied(alpha.occupations, 2.0);
		if (alphaCount != LeadingOccupied(alpha.occupations, 1.0)) alphaCount.reset();
		betaCount = 0;
	} else if (set.wavefunction == TypeOfWavefunction::ROHF) {
		alphaCount = LeadingOccupied(alpha.occupations, 1.0);
		betaCount = LeadingOccupied(alpha.occupations, 2.0);
	}
	if (alphaCount && betaCount) {
		alpha.occupied = *alphaCount;
		beta.occupied = *betaCount;
		alpha.occupations.clear();
		beta.occupations.clear();
	} else {
		alpha.occupied = UpToLastOccupied(alpha.occupations);
		beta.occupied = UpToLastOccupied(beta.occupations);
	}
}

TypeOfOrbital OrbitalKind(const std::string & kind) {
	if (kind == "natural") return TypeOfOrbital::NaturalOrbital;
	if (kind == "localized") return TypeOfOrbital::LocalizedOrbital;
	if (kind == "guess") return TypeOfOrbital::GuessOrbital;
	return TypeOfOrbital::OptimizedOrbital;
}

TypeOfWavefunction Wavefunction(const RunOptions & run, TypeOfOrbital type) {
	if (type == TypeOfOrbital::NaturalOrbital && !run.ciType.empty()) return TypeOfWavefunction::CI;
	const std::string scf = Lowercase(run.scfType);
	if (scf == "rhf") return TypeOfWavefunction::RHF;
	if (scf == "uhf") return TypeOfWavefunction::UHF;
	if (scf == "rohf") return TypeOfWavefunction::ROHF;
	if (scf == "gvb") return TypeOfWavefunction::GVB;
	if (scf == "mcscf") return TypeOfWavefunction::MCSCF;
	return TypeOfWavefunction::unknownWavefunction;
}

Electrons ReadElectrons(const Json & molecule) {
	const auto count = [&](const char * key) {
		return static_cast<std::size_t>(std::max(0.0, Number(Member(molecule, key)).value_or(0.0)));
	};
	return {count("alpha_electrons"), count("beta_electrons")};
}

void AddOrbitals(const Json & sets, const Basis & basis, const RunOptions & run,
				 const Electrons & electrons, Points & points) {
	if (!sets.is_array()) throw Error("orbitals is not a list.");
	std::size_t index = 0;
	for (const Json & entry : sets) {
		const std::string where = Format("The orbitals of set %zu", ++index);
		const Json * alpha = Member(entry, "alpha");
		const Json * beta = Member(entry, "beta");
		if (!alpha) throw Error(where + " are missing.");
		OrbitalSetRecord set;
		set.type = OrbitalKind(Lowercase(Text(Member(entry, "kind"))));
		set.wavefunction = Wavefunction(run, set.type);
		set.alpha = ReadSpin(*alpha, basis, where);
		if (beta && !beta->is_null()) set.beta = ReadSpin(*beta, basis, where + " (beta)");
		if (set.alpha.count == 0) continue;
		CountOccupied(set);
		if (set.type == TypeOfOrbital::LocalizedOrbital && set.alpha.occupations.empty() &&
			set.alpha.occupied == 0)
			FillLocalized(set, electrons);
		if (FrameRecord * frame = points.Of(entry, where))
			frame->orbitals.push_back(std::move(set));
	}
}

/// The modes come as Cartesian displacements and are kept mass-weighted, as those of a log.
void AddNormalModes(const Json & section, const WinPrefs & prefs, Points & points) {
	FrameRecord * const frame = points.Of(section, "The vibrations");
	if (!frame) return;
	const std::vector<int> & elements = frame->geometry.elements;
	const Json & listed = RequiredList(section, "frequencies", "vibrations");
	const std::size_t modes = listed.size();
	const std::vector<double> frequencies = OptionalNumbers(section, "frequencies", modes);
	const Json * displacements = Member(section, "normal_modes");
	if (frequencies.empty() || !displacements || displacements->is_null()) {
		LogMessage("Normal modes skipped: they need numeric frequencies and normal_modes.");
		return;
	}
	Vibrations result;
	RequireSize(*displacements, modes, "normal_modes");
	for (std::size_t mode = 0; mode < modes; mode++) {
		const auto vectors =
			Matrix((*displacements)[mode], elements.size(), 3, Format("Normal mode %zu", mode + 1));
		if (!vectors) {
			LogMessage("Normal modes skipped: they hold values that are not numbers.");
			return;
		}
		for (std::size_t atom = 0; atom < elements.size(); atom++) {
			const double weight =
				elements[atom] == kDummyAtom
					? 0.0
					: static_cast<double>(prefs.GetSqrtAtomMass(elements[atom] - 1));
			for (std::size_t axis = 0; axis < 3; axis++)
				result.modes.push_back((*vectors)[3 * atom + axis] * weight);
		}
		result.frequencies.push_back(Format("%.2f", std::fabs(frequencies[mode])) +
									 (frequencies[mode] < 0.0 ? "i" : ""));
	}
	result.symmetries = OptionalTexts(section, "symmetries", modes);
	result.reducedMasses = OptionalNumbers(section, "reduced_masses", modes);
	result.irIntensities = OptionalNumbers(section, "ir_intensities", modes);
	result.ramanActivities = OptionalNumbers(section, "raman_activities", modes);
	result.depolarizations = OptionalNumbers(section, "depolarizations", modes);
	frame->vibrations = std::move(result);
}

RunOptions ReadRun(const Json & root) {
	RunOptions run;
	if (Lowercase(Text(Member(root, "status"))) == "failed")
		LogMessage("This GAMESS run failed; the file holds what it had computed.");
	const Json * section = Member(root, "run");
	if (!section) return run;
	// GAMESS says NONE where a run has no such step.
	auto option = [section](const char * key) {
		std::string text = Text(Member(*section, key));
		return Lowercase(text) == "none" ? std::string() : text;
	};
	run.title = Text(Member(*section, "title"));
	run.runType = option("type");
	run.scfType = option("scf_type");
	run.functional = option("dft_type");
	run.ciType = option("ci_type");
	run.ccType = option("cc_type");
	run.mpLevel = std::lround(Number(Member(*section, "mp_level")).value_or(0.0));
	return run;
}

} // namespace

bool IsGamessResults(const Json & root) {
	const Json * format = Member(root, "format");
	return format && Text(Member(*format, "name")) == kGamessResultsName;
}

Document ReadGamessResults(const std::string & text, const WinPrefs & prefs) {
	const Json root = ParseJson(text, "The GAMESS results file");
	if (!IsGamessResults(root)) throw Error("This is not a GAMESS results file.");
	CheckFormat(root);
	const Json * molecule = Member(root, "molecule");
	if (!molecule) throw Error("The file has no molecule.");

	Document document;
	document.charge = RequiredInteger(*molecule, "charge", "molecule");
	document.multiplicity = RequiredInteger(*molecule, "multiplicity", "molecule");
	document.run = ReadRun(root);
	const Atoms atoms = ReadAtoms(*molecule);
	const EffectiveFragments effective = ReadEffectiveFragments(*molecule);
	Points points = ReadPoints(root, *molecule, atoms, effective.elements.size(), *document.run);
	const Fragmentation fragments = ReadFragments(*molecule, atoms.elements.size());
	for (FrameRecord & frame : points.frames) frame.fragments = fragments;

	const Json * section = Member(root, "basis");
	std::optional<Basis> basis;
	if (section && !section->is_null()) basis = ReadBasis(*section, atoms);
	if (basis) {
		const Json * orbitals = Member(root, "orbitals");
		if (orbitals && !orbitals->is_null())
			AddOrbitals(*orbitals, *basis, *document.run, ReadElectrons(*molecule), points);
		document.basis = std::move(basis->record);
	}
	const Json * vibrations = Member(root, "vibrations");
	if (vibrations && !vibrations->is_null()) AddNormalModes(*vibrations, prefs, points);
	AddEffectiveFragments(effective, points);
	for (const FrameRecord & frame : points.frames)
		if (frame.geometry.Atoms() == 0) throw Error("The file holds no atoms.");
	document.effectiveFragmentNames = effective.names;
	document.frames = std::move(points.frames);
	return document;
}

} // namespace mmp::program
