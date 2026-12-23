/*
 * terco files: the TOML input and the --json result. Neither holds element
 * symbols, which come from the xyz file the run names.
 */

#include "JsonValues.h"
#include "Messages.h"
#include "StructuredFormats.h"

#include <toml.hpp>

#include <algorithm>

namespace mmp::program {

namespace {

/// A trajectory that ends this far (Angstrom) from the final geometry belongs
/// to another run.
const double kSameRun = 1.0e-3;
/// The image the gradient and Hessian belong to is written with 12 decimals.
const double kSameImage = 1.0e-6;

/// The first frame of the xyz file at one of the places.
Geometry FindGeometry(const std::vector<std::string> & names, const std::string & sourcePath) {
	const std::string directory = DirectoryOf(sourcePath);
	std::vector<std::string> places;
	for (const std::string & name : names) {
		if (name.empty()) continue;
		if (IsAbsolutePath(name)) places.push_back(name);
		if (sourcePath.empty()) continue;
		if (!IsAbsolutePath(name)) places.push_back(directory + name);
		places.push_back(directory + FileNameOf(name));
	}
	std::string looked;
	for (const std::string & place : places) {
		std::string content;
		if (ReadTextFile(place, content)) return ParseXyz(content, place).front().geometry;
		if (looked.find(place) == std::string::npos) looked += (looked.empty() ? "" : ", ") + place;
	}
	if (names.empty() || (names.front().empty() && names.back().empty()))
		throw Error("The file does not name its geometry file.");
	if (looked.empty())
		throw Error("The atoms are in " + names.front() +
					", but the location of the file is unknown.");
	throw Error(
		"The atoms are read from the geometry file of the run, which was not found. Looked for: " +
		looked);
}

/// An N x 3 list of positions for the atoms of geometry.
Geometry Placed(const Geometry & geometry, const Json & rows, const std::string & what) {
	const std::size_t atoms = geometry.Atoms();
	const auto values = Matrix(rows, atoms, 3, what + " (for " + std::to_string(atoms) + " atoms)");
	if (!values) throw Error(what + " holds values that are not numbers.");
	Geometry result;
	result.elements = geometry.elements;
	result.coordinates = *values;
	return result;
}

bool Close(const Geometry & a, const Geometry & b, double tolerance) {
	return a.elements == b.elements &&
		   std::equal(a.coordinates.begin(), a.coordinates.end(), b.coordinates.begin(),
					  [tolerance](double x, double y) { return std::fabs(x - y) <= tolerance; });
}

/// The roots of "tddft": parallel lists, in ascending energy.
void AddExcitedStates(const Json & root, FrameRecord & frame) {
	const Json * section = Member(root, "tddft");
	if (!section) return;
	const Json * energies = Member(*section, "excitation energies ev");
	const Json * strengths = Member(*section, "oscillator strengths");
	if (!energies && !strengths) return;
	if (!energies || !strengths || !energies->is_array())
		throw Error("tddft needs the lists of excitation energies ev and oscillator strengths.");
	RequireSize(*strengths, energies->size(), "oscillator strengths");
	if (const std::optional<double> roots = Number(Member(*section, "roots")))
		if (*roots != static_cast<double>(energies->size()))
			throw Error(Format("tddft has %.0f roots but %zu excitation energies.", *roots,
							   energies->size()));
	const std::string spin = Text(Member(*section, "spin"));
	for (std::size_t i = 0; i < energies->size(); i++) {
		const std::optional<double> energy = Number(&(*energies)[i]);
		const std::optional<double> strength = Number(&(*strengths)[i]);
		const long number = static_cast<long>(i) + 1;
		if (!energy || !strength) {
			LogMessage("Excited state %ld has no numeric energy and strength and was skipped.",
					   number);
			continue;
		}
		frame.spectra.states.push_back({number, *energy, *strength, spin});
	}
}

/// The energies, gradient, normal modes and excited states of the run, for the
/// geometry in frame.
void AddResults(const Json & root, const WinPrefs & prefs, FrameRecord & frame) {
	const std::string method = Text(Member(root, "method"));
	const TypeOfEnergy reference = method.rfind("RKS", 0) == 0 || method.rfind("UKS", 0) == 0
									   ? TypeOfEnergy::DFTEnergy
								   : method.rfind("UHF", 0) == 0 ? TypeOfEnergy::UHFEnergy
																 : TypeOfEnergy::RHFEnergy;
	std::optional<double> best;
	// Each level of theory replaces the one below it.
	auto take = [&](const char * key, std::optional<TypeOfEnergy> type) {
		const std::optional<double> value = Number(Member(root, key));
		if (!value) return;
		best = value;
		if (type) frame.typedEnergies.emplace_back(*type, *value);
	};
	take("scf energy", reference);
	take("total energy", std::nullopt);
	take("mp2 total energy", TypeOfEnergy::PT2Energy);
	take("ri-ccsd total energy", TypeOfEnergy::CCSDEnergy);
	take("ri-ccsd triples total energy", TypeOfEnergy::CCSDPTPEnergy);
	// A gradient or an optimization of a TDDFT run is that of the target root, so its
	// energy is the frame's. A plain TDDFT run is at the ground state, whose excitations
	// are listed with it.
	if (const Json * excited = Member(root, "tddft"))
		if (Member(root, "gradient") || Member(root, "optimization"))
			if (const auto target = Number(Member(*excited, "target root total energy")))
				best = target;
	if (best) frame.energy = best;

	AddGradient(root, frame);
	AddExcitedStates(root, frame);
	const Json * hessian = Member(root, "hessian");
	AddVibrations(hessian ? Member(*hessian, "matrix") : nullptr, Member(root, "frequencies"),
				  prefs, frame);
}

/// The steps terco wrote to <geometry>_traj.xyz, or none if that file is not
/// the trajectory of this run.
std::vector<FrameRecord> Trajectory(const Json & optimization, const std::string & geometryName,
									const std::string & sourcePath, const Geometry & final) {
	const Json * energies = Member(optimization, "trajectory_energies");
	if (!energies || !energies->is_array() || sourcePath.empty()) return {};
	std::string base = FileNameOf(geometryName);
	if (base.size() > 4 && Lowercase(base.substr(base.size() - 4)) == ".xyz")
		base.resize(base.size() - 4);
	const std::string path = DirectoryOf(sourcePath) + base + "_traj.xyz";
	std::string content;
	if (!ReadTextFile(path, content)) return {};
	std::vector<XyzFrame> steps;
	try {
		steps = ParseXyz(content, path);
	} catch (const Error & e) {
		LogMessage("Trajectory skipped: %s", e.what());
		return {};
	}
	const bool matches = steps.size() == energies->size() &&
						 std::all_of(steps.begin(), steps.end(),
									 [&final](const XyzFrame & step) {
										 return step.geometry.elements == final.elements;
									 }) &&
						 Close(steps.back().geometry, final, kSameRun);
	if (!matches) {
		LogMessage("Trajectory skipped: %s is not the one of this run.", path.c_str());
		return {};
	}
	std::vector<FrameRecord> frames;
	for (std::size_t i = 0; i < steps.size(); i++) {
		FrameRecord frame;
		frame.geometry = std::move(steps[i].geometry);
		frame.energy = Number(&(*energies)[i]);
		frames.push_back(std::move(frame));
	}
	return frames;
}

/// One frame per image of a nudged elastic band.
std::vector<FrameRecord> Path(const Json & band, const Geometry & atoms) {
	const Json * images = Member(band, "path_geometries_angstrom");
	const Json * energies = Member(band, "image_energies");
	if (!images || !images->is_array() || images->empty())
		throw Error("The NEB result has no path_geometries_angstrom.");
	if (energies) RequireSize(*energies, images->size(), "image_energies");
	std::vector<FrameRecord> frames;
	for (std::size_t i = 0; i < images->size(); i++) {
		FrameRecord frame;
		frame.geometry = Placed(atoms, (*images)[i], "A path image");
		if (energies) frame.energy = Number(&(*energies)[i]);
		frames.push_back(std::move(frame));
	}
	return frames;
}

Document ReadOutput(const std::string & text, const std::string & sourcePath,
					const WinPrefs & prefs) {
	const Json root = ParseJson(text, "The terco result");
	if (Text(Member(root, "status")) == "error" && !Member(root, "total energy")) {
		const Json * error = Member(root, "error");
		const std::string message = error ? Text(Member(*error, "message")) : std::string();
		throw Error("The terco run failed: " + (message.empty() ? "no reason is given." : message));
	}
	const Json * input = Member(root, "input");
	const Json * molecule = input ? Member(*input, "molecule") : nullptr;
	const std::string name = Text(Member(root, "geometry"));
	const std::string inputName = molecule ? Text(Member(*molecule, "geometry")) : std::string();
	Geometry geometry = FindGeometry({name, inputName}, sourcePath);

	Document document;
	const std::optional<double> charge = Number(Member(root, "charge"));
	const std::optional<double> unpaired = Number(Member(root, "unpaired electrons"));
	document.charge = static_cast<long>(charge.value_or(0.0));
	document.multiplicity = static_cast<long>(unpaired.value_or(0.0)) + 1;

	const Json * optimization = Member(root, "optimization");
	const Json * final = optimization ? Member(*optimization, "final_geometry_angstrom") : nullptr;
	const Json * symmetry = Member(root, "symmetry");
	const Json * standard = symmetry ? Member(*symmetry, "geometry") : nullptr;
	// The gradient and Hessian belong to the optimised geometry, else to the
	// symmetry frame the run moved the molecule to.
	FrameRecord result;
	if (final)
		result.geometry = Placed(geometry, *final, "final_geometry_angstrom");
	else if (standard)
		result.geometry = Placed(geometry, *standard, "symmetry.geometry");
	else
		result.geometry = geometry;

	const Json * band = optimization ? Member(*optimization, "neb") : nullptr;
	if (band) {
		document.frames = Path(*band, geometry);
		const auto image = std::find_if(
			document.frames.begin(), document.frames.end(), [&](const FrameRecord & frame) {
				return final && Close(frame.geometry, result.geometry, kSameImage);
			});
		if (image == document.frames.end()) {
			LogMessage("The gradient and normal modes are of a geometry that is not on the path.");
		} else {
			const std::optional<double> energy = image->energy;
			AddResults(root, prefs, *image);
			if (energy) image->energy = energy;
		}
		return document;
	}
	AddResults(root, prefs, result);
	if (optimization && final) {
		document.frames =
			Trajectory(*optimization, name.empty() ? inputName : name, sourcePath, result.geometry);
		if (!document.frames.empty()) document.frames.pop_back();
	}
	document.frames.push_back(std::move(result));
	return document;
}

long Integer(const toml::table & table, const char * key, long fallback) {
	const toml::node * node = table.get(key);
	if (!node) return fallback;
	const std::optional<int64_t> value = node->value_exact<int64_t>();
	if (!value) throw Error(std::string("[molecule] ") + key + " is not an integer.");
	return static_cast<long>(*value);
}

Document ReadInput(const std::string & text, const std::string & sourcePath) {
	toml::table root;
	try {
		root = toml::parse(text);
	} catch (const toml::parse_error & e) {
		throw Error(Format("The input is not valid TOML (line %u): %s",
						   static_cast<unsigned>(e.source().begin.line),
						   std::string(e.description()).c_str()));
	}
	const toml::table * molecule = root["molecule"].as_table();
	const std::optional<std::string> name =
		molecule ? (*molecule)["geometry"].value_exact<std::string>() : std::nullopt;
	if (!name) throw Error("The input has no [molecule] geometry.");
	if (sourcePath.empty() && !IsAbsolutePath(*name))
		throw Error("The input refers to " + *name + ", but the location of the input is unknown.");
	const std::string path = ResolvePath(DirectoryOf(sourcePath), *name);
	std::string content;
	if (!ReadTextFile(path, content))
		throw Error("The geometry file the input names was not found. Looked for: " + path);

	Document document;
	FrameRecord frame;
	frame.geometry = ParseXyz(content, path).front().geometry;
	document.charge = Integer(*molecule, "charge", 0);
	long electrons = -document.charge;
	for (int element : frame.geometry.elements) electrons += element;
	// terco's default: a singlet, or a doublet for an odd electron count.
	document.multiplicity = Integer(*molecule, "unpaired", std::labs(electrons % 2)) + 1;
	document.frames.push_back(std::move(frame));
	return document;
}

} // namespace

TextFileType ClassifyToml(const std::string & text) {
	try {
		const toml::table root = toml::parse(text);
		return root["molecule"]["geometry"].is_string() ? kTercoInputType : kUnknown;
	} catch (const toml::parse_error &) {
		// A damaged input is still one, so that the error can be shown.
		return text.find("[molecule]") != std::string::npos ? kTercoInputType : kUnknown;
	}
}

Document ReadTerco(const std::string & text, TextFileType type, const std::string & sourcePath,
				   const WinPrefs & prefs) {
	return type == kTercoInputType ? ReadInput(text, sourcePath)
								   : ReadOutput(text, sourcePath, prefs);
}

} // namespace mmp::program
